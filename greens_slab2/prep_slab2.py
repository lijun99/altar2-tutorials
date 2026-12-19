"""PyLith inputs of a Slab2 mesh: the GNSS stations under the flat top, and the slip impulses at the fault
vertices off its buried edges, whose slip PyLith holds at zero.

usage: python prep_slab2.py MESH_DUMP GF_H5 OUT_DIR

MESH_DUMP is the npz of mesh_slab2.py; GF_H5 the SSE Green's functions file, for its stations (stations,
lon, lat). Writes OUT_DIR/stations.txt and OUT_DIR/impulses.spatialdb.
"""

import os
import sys

import h5py
import numpy

BELOW_TOP_M = 10.0  # inside the mesh, under the flat top at z = 0

dump, gf, out = sys.argv[1:]
os.makedirs(out, exist_ok=True)
d = numpy.load(dump)
xyz, crs = d["xyz"], str(d["crs"])

with h5py.File(gf, "r") as h:
    names = h["stations"][:].astype(str)
    lon, lat = h["lon"][:], h["lat"][:]
with open(os.path.join(out, "stations.txt"), "w") as f:
    f.write("# Site Latitude Longitude Elevation (m)\n")
    for n, la, lo in zip(names, lat, lon):
        f.write(f"{n} {la:.6f} {lo:.6f} {-BELOW_TOP_M:.1f}\n")

tri = d["slabtop"]
edges = numpy.sort(numpy.vstack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
e, count = numpy.unique(edges, axis=0, return_counts=True)
boundary = numpy.unique(e[count == 1])
v = numpy.unique(tri)
on = ~numpy.isin(v, boundary)
with open(os.path.join(out, "impulses.spatialdb"), "w") as f:
    f.write(f"""// slip impulse amplitudes on the fault: 1 at the vertices off its buried edges, 0 on them;
// the fault vertices, in mesh coordinates (m)
#SPATIAL.ascii 1
SimpleDB {{
  num-values = 3
  value-names = slip_left_lateral slip_reverse slip_opening
  value-units = m m m
  num-locs = {len(v)}
  data-dim = 2
  space-dim = 3
  cs-data = geographic {{
    crs-string = {crs}
  }}
}}
""")
    for k, amp in zip(v, on.astype(float)):
        f.write(f"{xyz[k, 0]:.3f} {xyz[k, 1]:.3f} {xyz[k, 2]:.3f} {amp:g} {amp:g} 0\n")
print(f"{out}: {len(names)} stations; fault vertices {len(v)}, on its edges {len(boundary)}, "
      f"impulses {2 * on.sum()}")
