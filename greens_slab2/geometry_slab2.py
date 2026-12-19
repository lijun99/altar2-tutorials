"""The fault geometry of the Slab2 meshes, in mesh coordinates: the CRESCENT CFM triangles, as they are,
and depth contours of the Slab2 grid over the same depths and latitudes.

usage: python geometry_slab2.py CFM_MESH SLAB2_DEP_XYZ OUT_NPZ [--depths=15:55:5] [--dlat=0.1]

CFM_MESH is the npz of the SSE fault mesh (vertices: lon, lat, depth km down; faces; lat0, lon0, the
origin of the projection); SLAB2_DEP_XYZ Slab2's depth grid (lon 0-360, lat, depth km, negative down).
OUT_NPZ holds crs, the CFM nodes (m) and faces, and contours (depths, points per contour, 3).
"""

import sys

import numpy
import pyproj

args = [a for a in sys.argv[1:] if not a.startswith("--")]
opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
cfm, slab2, out = args
d0, d1, dd = (float(v) for v in opts.get("depths", "15:55:5").split(":"))
depths = numpy.arange(d0, d1 + dd / 2, dd)
dlat = float(opts.get("dlat", 0.1))

m = numpy.load(cfm)
v, faces = m["vertices"], m["faces"]
crs = f"+proj=tmerc +datum=WGS84 +lon_0={float(m['lon0'])} +lat_0={float(m['lat0'])} +k=0.9996"
fwd = pyproj.Transformer.from_crs("EPSG:4326", crs, always_xy=True)
x, y = fwd.transform(v[:, 0], v[:, 1])
nodes = numpy.c_[x, y, -v[:, 2] * 1e3]

# the Slab2 grid, rows of constant latitude, longitudes increasing east
g = numpy.loadtxt(slab2, delimiter=",")
lons, lats = numpy.unique(g[:, 0]), numpy.unique(g[:, 1])
z = numpy.full((len(lats), len(lons)), numpy.nan)
z[numpy.searchsorted(lats, g[:, 1]), numpy.searchsorted(lons, g[:, 0])] = g[:, 2]
lons = numpy.where(lons > 180, lons - 360, lons)

# the latitudes of the CFM mesh, on the grid's rows
top = min(v[:, 1].max(), lats[numpy.isfinite(z).any(axis=1)].max())  # within the grid's valid rows
lat_s = numpy.round(numpy.arange(v[:, 1].min(), top + 1e-6, dlat), 4)
if lat_s[-1] < top - 1e-3:
    lat_s = numpy.r_[lat_s, round(top, 4)]


def contour_row(lat):
    """Points of each depth contour on latitude lat, or None where the row is cut off (grid edge)."""
    row = -numpy.array([numpy.interp(lat, lats, z[:, k]) for k in range(len(lons))])  # depth, km down
    ok = numpy.isfinite(row)
    k0 = numpy.argmax(ok)
    k1 = k0 + (numpy.argmin(ok[k0:]) if not ok[k0:].all() else len(ok) - k0)  # first valid stretch
    seg = row[k0:k1]
    out = numpy.empty((len(depths), 3))
    for i, d in enumerate(depths):
        # the first crossing of depth d going east
        k = numpy.flatnonzero((seg[:-1] <= d) & (seg[1:] > d))
        if not len(k):
            # above the row's shallowest point (the grid is clipped near 40.2 N): extend its first step
            if len(seg) < 2 or seg[0] - d > 5 or d > seg[0]:
                return None
            k = [0]
        k = k0 + k[0]
        lon = lons[k] + (d - row[k]) / (row[k + 1] - row[k]) * (lons[k + 1] - lons[k])
        cx, cy = fwd.transform(lon, lat)
        out[i] = cx, cy, -d * 1e3
    return out


rows = [contour_row(lat) for lat in lat_s]
n = len(rows)
while n and rows[n - 1] is None:  # cut off at the grid's northern edge: stop at the last full row
    n -= 1
if any(r is None for r in rows[:n]):
    raise ValueError(f"no full set of contours at {lat_s[[r is None for r in rows[:n]]]} N")
lat_s = lat_s[:n]
contours = numpy.stack(rows[:n], axis=1)
# a row that jumps away from its neighbor is the grid's edge too
step = numpy.abs(numpy.diff(contours[:, :, 0], axis=1)).max(axis=0)
if (step > 30e3).any():
    j = numpy.flatnonzero(step > 30e3)[0] + 1
    print(f"dropping rows from {lat_s[j]:g} N: the contours jump {step[j - 1] / 1e3:.0f} km east-west")
    lat_s, contours = lat_s[:j], contours[:, :j]

numpy.savez(out, crs=crs, nodes=nodes, faces=faces, contours=contours, depths=depths, lats=lat_s)
print(f"{out}: CFM {len(nodes)} nodes, {len(faces)} triangles; contours {depths[0]:g}-{depths[-1]:g} km "
      f"every {dd:g} km, {len(lat_s)} points each, {lat_s[0]:g}-{lat_s[-1]:g} N; crs {crs}")
