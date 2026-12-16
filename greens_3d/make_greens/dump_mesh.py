"""Dump a PyLith Gmsh mesh: node coordinates, tet count, and the triangles of some physical groups."""

import sys

import gmsh
import numpy

mesh, out = sys.argv[1], sys.argv[2]
groups = {"slabtop": 30, "slabtop_patch": 32, "top": 15}

gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
gmsh.open(mesh)
tags, xyz, _ = gmsh.model.mesh.getNodes()
xyz = xyz.reshape(-1, 3)
index = numpy.zeros(int(tags.max()) + 1, dtype=int)
index[tags.astype(int)] = numpy.arange(len(tags))
ntet = sum(len(t) for t in gmsh.model.mesh.getElements(3)[1])
data = {"xyz": xyz, "ntet": ntet}
for name, tag in groups.items():
    tris = []
    for entity in gmsh.model.getEntitiesForPhysicalGroup(2, tag):
        types, _, nodes = gmsh.model.mesh.getElements(2, entity)
        for t, n in zip(types, nodes):
            if t == 2:  # 3-node triangles
                tris.append(index[n.astype(int)].reshape(-1, 3))
    data[name] = numpy.vstack(tris)
gmsh.finalize()
numpy.savez(out, **data)
print(f"nodes {len(xyz)}, tets {ntet}, " +
      ", ".join(f"{k} triangles {len(data[k])}" for k in groups))
