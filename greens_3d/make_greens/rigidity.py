"""The shear modulus on either side of the fault at each impulse vertex, from PyLith's material output,
added to the tutorial's data file.

usage: python rigidity.py MESH_DUMP FAULT_INFO_H5 PREFIX MODEL OUT_H5

PREFIX is the output prefix of a run with the material observers on (e.g. output/matcheck_3D), with
{PREFIX}-{slab,wedge,crust,mantle}_info.h5. Writes fault/mu/{MODEL} (impulse vertices, 2): the mean
shear modulus (Pa) of the tetrahedra at the vertex on the hanging-wall side, then the footwall side.
"""

import sys

import h5py
import numpy
from scipy.spatial import cKDTree

from fault import Fault

BLOCKS = ("slab", "wedge", "crust", "mantle")

dump, info, prefix, model, out = sys.argv[1:]
fault = Fault(dump, info)
v = fault.vertices
normal = fault.dirs["normal_dir"][fault.imp]
tree = cKDTree(v)
total = numpy.zeros((len(v), 2))
count = numpy.zeros((len(v), 2))
for block in BLOCKS:
    with h5py.File(f"{prefix}-{block}_info.h5", "r") as h:
        xyz = h["geometry/vertices"][:]
        cells = h["viz/topology/cells"][:]
        mu = h["cell_fields/shear_modulus"][0, :, 0]
    d, k = tree.query(xyz, distance_upper_bound=1.0)
    on = numpy.isfinite(d)  # block vertices on an impulse vertex
    for corner in range(4):
        c = numpy.flatnonzero(on[cells[:, corner]])
        f = k[cells[c, corner]]
        side = ((xyz[cells[c]].mean(1) - v[f]) * normal[f]).sum(1) < 0  # 0 hanging wall, 1 footwall
        numpy.add.at(total, (f, side.astype(int)), mu[c])
        numpy.add.at(count, (f, side.astype(int)), 1)
if (count == 0).any():
    raise ValueError(f"{(count == 0).any(1).sum()} vertices without tetrahedra on a side")
mu = total / count
with h5py.File(out, "a") as h:
    if f"fault/mu/{model}" in h:
        del h[f"fault/mu/{model}"]
    h[f"fault/mu/{model}"] = mu
for side, j in (("hanging wall", 0), ("footwall", 1)):
    vals, n = numpy.unique(numpy.round(mu[:, j] / 1e9, 1), return_counts=True)
    print(f"{model} {side}: " + ", ".join(f"{a:g} GPa x {b}" for a, b in zip(vals, n) if b > 20))
