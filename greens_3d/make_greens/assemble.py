"""The tutorial's data file: the fault, the stations, the slip basis, the Green's functions of each
code and model in the basis, and vertex-level comparisons of the codes.

usage: python assemble.py MESH_DUMP FAULT_INFO_H5 STATIONS GDIR OUT_H5 [--dy=50] [--dz=10] [--ymax=250]

GDIR holds the vertex-level G files {code}_{model}.h5 of tde.py, pscmp.py and extract_pylith.py.

The basis: bilinear hat functions of y (mesh north, roughly along strike) and depth, on nodes every
dy km and dz km, with |y| <= ymax km, away from the sides of PyLith's box; the slip at the impulse
vertices is W m. A node whose hat functions sum to less than 1 over the vertices is dropped.

OUT_H5:
  fault/xyz, fault/triangles   slab-top vertices (mesh coordinates, m) and triangles
  fault/impulse                the impulse vertices, indices into fault/xyz
  fault/area                   the integral of each impulse vertex's hat function (m^2)
  stations/names, lonlat, xy   the stations; xy in mesh coordinates (m)
  basis/nodes                  (nodes, 2) y (m) and depth (m) of the nodes
  basis/W                      (impulse vertices, nodes)
  G/{code}_{model}             (3 stations, 2 nodes): rows east, north, up, each over the stations;
                               columns left lateral at the nodes, then reverse
  compare/{a}__{b}             (impulse vertices, 2, 2): |Ga - Gb| / |Gb| and the least-squares scale
                               Ga.Gb / Gb.Gb over the stations' E, N, U, per vertex and component
"""

import glob
import os
import sys

import h5py
import numpy

from fault import Fault, Stations, load

PAIRS = [("pylith_H", "tde_H"), ("pscmp_H", "tde_H"), ("pylith_L", "pscmp_L"), ("pscmp_L", "tde_H"),
         ("pylith_L", "pylith_H"), ("pylith_3D", "pylith_L"), ("pylith_3D", "pylith_H")]


def hat(x, nodes):
    """Linear hat functions (len(x), len(nodes)) on equally spaced nodes."""
    h = nodes[1] - nodes[0]
    return numpy.clip(1 - numpy.abs(x[:, None] - nodes[None, :]) / h, 0, None)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    dump, info, stations, gdir, out = args
    dy, dz = float(opts.get("dy", 50)) * 1e3, float(opts.get("dz", 10)) * 1e3
    ymax = float(opts.get("ymax", 250)) * 1e3
    fault = Fault(dump, info)
    st = Stations(stations)
    v = fault.vertices
    # the basis
    yk = numpy.arange(numpy.floor(v[:, 1].min() / dy), numpy.ceil(v[:, 1].max() / dy) + 1) * dy
    zk = numpy.arange(0, numpy.ceil(-v[:, 2].min() / dz) + 1) * dz
    W = (hat(v[:, 1], yk)[:, :, None] * hat(-v[:, 2], zk)[:, None, :]).reshape(len(v), -1)
    nodes = numpy.stack(numpy.meshgrid(yk, zk, indexing="ij"), -1).reshape(-1, 2)
    keep = (W.sum(0) >= 1) & (numpy.abs(nodes[:, 0]) <= ymax + 1)
    W, nodes = W[:, keep], nodes[keep]
    # the hat-function integrals: a third of the area of the triangles at each vertex
    a, b, c = (fault.xyz[fault.tri[:, k]] for k in range(3))
    tarea = numpy.linalg.norm(numpy.cross(b - a, c - a), axis=1) / 2
    area = numpy.zeros(len(fault.xyz))
    numpy.add.at(area, fault.tri.ravel(), numpy.repeat(tarea / 3, 3))
    print(f"basis: {len(yk)} x {len(zk)} nodes, {keep.sum()} kept, {2 * keep.sum()} parameters, "
          f"{len(v)} vertices")

    G = {}
    for path in sorted(glob.glob(os.path.join(gdir, "*_*.h5"))):
        g = load(path)
        name = os.path.basename(path)[:-3]
        if not numpy.array_equal(g["stations"].astype(str), st.names) or not numpy.allclose(g["vertices"], v):
            raise ValueError(f"{path}: other stations or vertices")
        G[name] = g["G"]
    with h5py.File(out, "w") as h:
        h["fault/xyz"] = fault.xyz
        h["fault/triangles"] = fault.tri
        h["fault/impulse"] = fault.imp
        h["fault/area"] = area[fault.imp]
        h["stations/names"] = st.names.astype("S")
        h["stations/lonlat"] = st.lonlat
        h["stations/xy"] = st.xy
        h["basis/nodes"] = nodes
        h["basis/W"] = W
        for name, g in G.items():
            gp = numpy.einsum("sevc,vp->escp", g, W).reshape(3 * len(st.names), -1)
            h.create_dataset(f"G/{name}", data=gp.astype("f4"), compression="gzip", shuffle=True)
            h[f"G/{name}"].attrs["vertex_norm"] = numpy.linalg.norm(g)
        for a_, b_ in PAIRS:
            if a_ in G and b_ in G:
                ga, gb = G[a_], G[b_]
                rel = numpy.linalg.norm(ga - gb, axis=(0, 1)) / numpy.linalg.norm(gb, axis=(0, 1))
                scale = (ga * gb).sum((0, 1)) / (gb * gb).sum((0, 1))
                h[f"compare/{a_}__{b_}"] = numpy.stack([rel, scale], -1)
                print(f"{a_:10s} vs {b_:10s}: |a - b| / |b| median {numpy.median(rel):.3f} "
                      f"(left lateral {numpy.median(rel[:, 0]):.3f}, reverse {numpy.median(rel[:, 1]):.3f}), "
                      f"all vertices {numpy.linalg.norm(ga - gb) / numpy.linalg.norm(gb):.3f}, "
                      f"scale median {numpy.median(scale):.3f}")
    print(f"{out}: {', '.join(G)}; {os.path.getsize(out) / 1e6:.1f} MB")


if __name__ == "__main__":
    main()
