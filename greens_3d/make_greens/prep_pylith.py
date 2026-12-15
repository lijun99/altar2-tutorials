"""PyLith inputs for the Green's functions: the GNSS stations on the mesh's top surface, the slab-top
vertices that get slip impulses, and the 1-D layered material.

usage: python prep_pylith.py MESH_DUMP STATIONS OUT [--few=N]

MESH_DUMP is the npz from dump_mesh.py (vertices in mesh coordinates, m; top-surface and slab-top
triangles); STATIONS the list of name, longitude, latitude. With --few=N only N vertices, spread
over the band, get impulses, for a timing run.
"""

import os
import sys

import numpy
import pyproj

MESH_CRS = "+proj=tmerc +datum=WGS84 +lon_0=-122.6765 +lat_0=45.5231 +k=0.9996"
DEPTH_KM = (0.0, 50.0)  # slab-top depths with impulses
HALF_WIDTH_KM = 380.0  # stations inside the 800 x 800 km domain, away from its sides
BELOW_TOP_M = 10.0  # stations just under the top surface, inside the mesh
MOHO_KM = 30.0  # the 1-D model: crust over mantle, as the stock crust and mantle blocks
CRUST = (3000.0, 4.0, 7.0)  # density (kg/m^3), vs, vp (km/s)
MANTLE = (3300.0, 4.2, 7.5)

args = [a for a in sys.argv[1:] if not a.startswith("--")]
opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
dump, stations, out = args
os.makedirs(out, exist_ok=True)
d = numpy.load(dump)
xyz = d["xyz"]
fwd = pyproj.Transformer.from_crs("EPSG:4326", MESH_CRS, always_xy=True)

# stations: just under the top-surface triangle above each one
names = numpy.loadtxt(stations, usecols=0, dtype=str)
lon, lat = numpy.loadtxt(stations, usecols=(1, 2), unpack=True)
sx, sy = fwd.transform(lon, lat)
tri = d["top"]
a, b, c = xyz[tri[:, 0]], xyz[tri[:, 1]], xyz[tri[:, 2]]
det = (b[:, 1] - c[:, 1]) * (a[:, 0] - c[:, 0]) + (c[:, 0] - b[:, 0]) * (a[:, 1] - c[:, 1])
elev = numpy.full(len(names), numpy.nan)
for i, (x, y) in enumerate(zip(sx, sy)):
    l1 = ((b[:, 1] - c[:, 1]) * (x - c[:, 0]) + (c[:, 0] - b[:, 0]) * (y - c[:, 1])) / det
    l2 = ((c[:, 1] - a[:, 1]) * (x - c[:, 0]) + (a[:, 0] - c[:, 0]) * (y - c[:, 1])) / det
    l3 = 1.0 - l1 - l2
    k = numpy.flatnonzero((l1 >= -1e-9) & (l2 >= -1e-9) & (l3 >= -1e-9))
    if len(k):
        k = k[0]
        elev[i] = l1[k] * a[k, 2] + l2[k] * b[k, 2] + l3[k] * c[k, 2]
keep = numpy.isfinite(elev) & (abs(sx) < HALF_WIDTH_KM * 1e3) & (abs(sy) < HALF_WIDTH_KM * 1e3)
with open(os.path.join(out, "stations.txt"), "w") as f:
    f.write("# Site Latitude Longitude Elevation (m)\n")
    for i in numpy.flatnonzero(keep):
        f.write(f"{names[i]} {lat[i]:.6f} {lon[i]:.6f} {elev[i] - BELOW_TOP_M:.1f}\n")
print(f"stations: {keep.sum()} of {len(names)} inside the domain; top elevation "
      f"{numpy.nanmin(elev[keep]):.0f} to {numpy.nanmax(elev[keep]):.0f} m")

# impulses: slab-top vertices in the depth band, not on the slab top's boundary
tri = d["slabtop"]
edges = numpy.sort(numpy.vstack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
e, count = numpy.unique(edges, axis=0, return_counts=True)
boundary = numpy.unique(e[count == 1])
v = numpy.unique(tri)
depth = -xyz[v, 2] / 1e3
on = (depth >= DEPTH_KM[0]) & (depth <= DEPTH_KM[1]) & ~numpy.isin(v, boundary)
if "few" in opts:
    k = numpy.flatnonzero(on)
    on[:] = False
    on[k[numpy.linspace(0, len(k) - 1, int(opts["few"])).astype(int)]] = True
with open(os.path.join(out, "impulses.spatialdb"), "w") as f:
    f.write(f"""// slip impulse amplitudes on the slab top: 1 at the interior vertices between {DEPTH_KM[0]:g}
// and {DEPTH_KM[1]:g} km depth, 0 elsewhere; the slab-top vertices, in mesh coordinates (m)
#SPATIAL.ascii 1
SimpleDB {{
  num-values = 3
  value-names = slip_left_lateral slip_reverse slip_opening
  value-units = m m m
  num-locs = {len(v)}
  data-dim = 2
  space-dim = 3
  cs-data = geographic {{
    crs-string = {MESH_CRS}
  }}
}}
""")
    for k, amp in zip(v, on.astype(float)):
        f.write(f"{xyz[k, 0]:.3f} {xyz[k, 1]:.3f} {xyz[k, 2]:.3f} {amp:g} {amp:g} 0\n")
print(f"slab-top vertices {len(v)}, boundary {len(boundary)}, impulse vertices {on.sum()}, "
      f"impulses {2 * on.sum()}")

# the 1-D layered material: crust above MOHO_KM below sea level, mantle below, on a grid wide enough
# for the domain, in m (+units=km would scale only x and y); linear interpolation over 2 m at the Moho
zk = [-1.0e6, -MOHO_KM * 1e3 - 1.0, -MOHO_KM * 1e3 + 1.0, 1.0e4]
xk = [-1.0e6, 1.0e6]
with open(os.path.join(out, "mat_layered.spatialdb"), "w") as f:
    f.write(f"""// 1-D layered material: crust above {MOHO_KM:g} km below sea level, mantle below
#SPATIAL_GRID.ascii 1
SimpleGridDB {{
  num-x = 2
  num-y = 2
  num-z = {len(zk)}
  num-values = 3
  value-names = density vs vp
  value-units = kg/m**3 km/s km/s
  space-dim = 3
  cs-data = geographic {{
    crs-string = {MESH_CRS}
  }}
}}
// x
{' '.join(f'{x:g}' for x in xk)}
// y
{' '.join(f'{x:g}' for x in xk)}
// z
{' '.join(f'{z:g}' for z in zk)}
""")
    for x in xk:
        for y in xk:
            for z in zk:
                p = CRUST if z > -MOHO_KM * 1e3 else MANTLE
                f.write(f"{x:g} {y:g} {z:g} {p[0]:g} {p[1]:g} {p[2]:g}\n")
