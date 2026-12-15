"""Shear modulus of the cells of each material block against depth, from PyLith's material info files.

usage: python check_material.py OUTPUT_PREFIX [MOHO_KM]
"""

import sys

import h5py
import numpy

prefix = sys.argv[1]
moho = float(sys.argv[2]) if len(sys.argv) > 2 else 30.0
for block in ("crust", "mantle", "slab", "wedge"):
    with h5py.File(f"{prefix}-{block}_info.h5", "r") as h:
        xyz = h["geometry/vertices"][:]
        cells = h["viz/topology/cells"][:]
        mu = h["cell_fields/shear_modulus"][0].ravel() / 1e9
    z = xyz[cells, 2].mean(axis=1) / 1e3
    above = z > -moho
    out = [f"{block:6s} {len(cells):6d} cells, z {z.min():7.1f} to {z.max():6.1f} km"]
    for name, k in (("above", above), ("below", ~above)):
        if k.any():
            out.append(f"{name} Moho mu {mu[k].min():.2f}-{mu[k].max():.2f} GPa ({k.sum()})")
    print(", ".join(out))
