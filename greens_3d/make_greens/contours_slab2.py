"""Slab2's depth contours in the format of the subduction-3d example's cas_contours_dep.in.txt.gz.

usage: python contours_slab2.py SLAB2_DEP_XYZ OUT_TXT_GZ [--depths=5:100:5] [--lats=40.5:49.95:0.1]
                                [--smooth=N]

SLAB2_DEP_XYZ is Slab2's depth grid (lon 0-360, lat, depth km, negative down). Each contour is the
first crossing of its depth going east along rows of constant latitude; above a row's shallowest
point, by at most 5 km, the row's first step is extended. Like the example's file, the 5 km contour
runs south to north (generate_gmsh.py reverses it) and the others north to south. With --smooth,
the longitudes are averaged over N neighboring rows (edges padded), as Gmsh fails to fill a surface
through the raw contours.
"""

import gzip
import sys

import numpy

args = [a for a in sys.argv[1:] if not a.startswith("--")]
opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
slab2, out = args
d0, d1, dd = (float(v) for v in opts.get("depths", "5:100:5").split(":"))
depths = numpy.arange(d0, d1 + dd / 2, dd)
l0, l1, dl = (float(v) for v in opts.get("lats", "40.5:49.95:0.1").split(":"))
lat_s = numpy.round(numpy.arange(l0, l1 + 1e-6, dl), 4)
if lat_s[-1] < l1 - 1e-6:
    lat_s = numpy.r_[lat_s, l1]

g = numpy.loadtxt(slab2, delimiter=",")
lons, lats = numpy.unique(g[:, 0]), numpy.unique(g[:, 1])
z = numpy.full((len(lats), len(lons)), numpy.nan)
z[numpy.searchsorted(lats, g[:, 1]), numpy.searchsorted(lons, g[:, 0])] = g[:, 2]
lons = numpy.where(lons > 180, lons - 360, lons)


def contour_row(lat):
    """The longitude of each depth contour on latitude lat."""
    row = -numpy.array([numpy.interp(lat, lats, z[:, k]) for k in range(len(lons))])  # depth, km down
    ok = numpy.isfinite(row)
    k0 = numpy.argmax(ok)
    k1 = k0 + (numpy.argmin(ok[k0:]) if not ok[k0:].all() else len(ok) - k0)  # first valid stretch
    seg = row[k0:k1]
    out = numpy.empty(len(depths))
    for i, d in enumerate(depths):
        k = numpy.flatnonzero((seg[:-1] <= d) & (seg[1:] > d))
        if not len(k):
            if len(seg) < 2 or d > seg[0] or seg[0] - d > 5:
                raise ValueError(f"no {d:g} km contour at {lat:g} N")
            k = [0]
        k = k0 + k[0]
        out[i] = lons[k] + (d - row[k]) / (row[k + 1] - row[k]) * (lons[k + 1] - lons[k])
    return out


lon_c = numpy.array([contour_row(lat) for lat in lat_s])  # (latitudes, depths)
raw = lon_c.copy()
n = int(opts.get("smooth", 1))
if n > 1:
    pad = numpy.pad(lon_c, ((n // 2, n - 1 - n // 2), (0, 0)), mode="edge")
    lon_c = numpy.stack([pad[j:j + len(lat_s)] for j in range(n)]).mean(0)
with gzip.open(out, "wt") as f:
    for i, d in enumerate(depths):
        order = range(len(lat_s)) if i == 0 else range(len(lat_s) - 1, -1, -1)
        f.write(f"{int(d)}\n")
        for j in order:
            f.write(f"{lon_c[j, i]:.6f}  {lat_s[j]:.4f}  {-d:g}\n")
        f.write("END\n")
step = numpy.abs(numpy.diff(lon_c, axis=0)).max()
print(f"{out}: {len(depths)} contours, {depths[0]:g}-{depths[-1]:g} km, {len(lat_s)} points each, "
      f"{lat_s[0]:g}-{lat_s[-1]:g} N; largest step between rows {step:.3f} deg; smoothed over {n} rows, "
      f"largest change {numpy.abs(lon_c - raw).max():.3f} deg")
