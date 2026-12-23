"""The Green's functions of another mesh's slab, e.g. Slab2's, on the nodes of the tutorial's basis.

usage: python other_mesh.py MESH_DUMP FAULT_INFO_H5 GDIR GREENS_H5 TAG [--names=pylith_3D,pylith_3D_true]

The basis's hat functions of y and depth, on GREENS_H5's nodes, at the other slab's impulse vertices
give its W; GDIR/{name}.h5, the vertex-level G of extract_pylith.py on that mesh, goes to the nodes
as GREENS_H5's G/{name}_{TAG}. Also added: mesh_{TAG}/W, (impulse vertices, nodes), mesh_{TAG}/area,
the integral of each impulse vertex's hat function (m^2), and mesh_{TAG}/xyz, the impulse vertices.
"""

import os
import sys

import h5py
import numpy

from fault import Fault, load


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    dump, info, gdir, greens, tag = args
    names = opts.get("names", "pylith_3D,pylith_3D_true").split(",")
    fault = Fault(dump, info)
    v = fault.vertices
    with h5py.File(greens, "r") as h:
        nodes = h["basis/nodes"][:]
        W0 = h["basis/W"][:]
        st = h["stations/names"][:].astype(str)
    dy, dz = (numpy.diff(numpy.unique(nodes[:, k])).min() for k in (0, 1))
    W = (numpy.clip(1 - numpy.abs(v[:, 1, None] - nodes[None, :, 0]) / dy, 0, None)
         * numpy.clip(1 - numpy.abs(-v[:, 2, None] - nodes[None, :, 1]) / dz, 0, None))
    a, b, c = (fault.xyz[fault.tri[:, k]] for k in range(3))
    tarea = numpy.linalg.norm(numpy.cross(b - a, c - a), axis=1) / 2
    area = numpy.zeros(len(fault.xyz))
    numpy.add.at(area, fault.tri.ravel(), numpy.repeat(tarea / 3, 3))
    area = area[fault.imp]
    print(f"{tag}: {len(v)} impulse vertices; the nodes' hat functions sum to "
          f"{numpy.median(W.sum(0)):.1f} (median; {numpy.median(W0.sum(0)):.1f} on the tutorial's mesh)")
    with h5py.File(greens, "a") as h:
        for key, val in (("W", W), ("area", area), ("xyz", v)):
            if f"mesh_{tag}/{key}" in h:
                del h[f"mesh_{tag}/{key}"]
            h[f"mesh_{tag}/{key}"] = val
        for name in names:
            g = load(os.path.join(gdir, f"{name}.h5"))
            if not numpy.array_equal(g["stations"].astype(str), st) or not numpy.allclose(g["vertices"], v):
                raise ValueError(f"{name}.h5: other stations or vertices")
            gp = numpy.einsum("sevc,vp->escp", g["G"], W).reshape(3 * len(st), -1)
            out = f"G/{name}_{tag}"
            if out in h:
                del h[out]
            h.create_dataset(out, data=gp.astype("f4"), compression="gzip", shuffle=True)
            if name in h["G"]:
                g0 = h[f"G/{name}"][:]
                print(f"{out}: |G - G/{name}| / |G/{name}| {numpy.linalg.norm(gp - g0) / numpy.linalg.norm(g0):.3f}")


if __name__ == "__main__":
    main()
