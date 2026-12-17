"""PyLith-H against TDE-H with and without the topography: what of their difference is the mesh, and
what the topography and bathymetry.

usage: python compare_flat.py TOPO_DUMP TOPO_INFO TOPO_STATIONS TOPO_GDIR FLAT_DUMP FLAT_INFO FLAT_STATIONS
                              FLAT_GDIR [--dy=50] [--dz=10] [--ymax=250]

Each GDIR holds pylith_H.h5 and tde_H.h5, vertex-level, of its mesh. The G's go to the nodes of
assemble.py's basis, built on the topography mesh and used on both: PyLith's top, with the
topography, and the flat one at sea level, have the same slab below 5 km; the flat fault reaches up to
sea level. Printed, per depth row of nodes with |y| <= ymax, the median and range over the nodes of
|Ga - Gb| / |Gb| for reverse and left-lateral slip.
"""

import os
import sys

import numpy

from assemble import hat
from fault import Fault, Stations, load


def node_G(dump, info, stations, gdir, yk, zk, keep):
    fault = Fault(dump, info)
    st = Stations(stations)
    v = fault.vertices
    W = (hat(v[:, 1], yk)[:, :, None] * hat(-v[:, 2], zk)[:, None, :]).reshape(len(v), -1)[:, keep]
    G = {}
    for name in ("pylith_H", "tde_H"):
        g = load(os.path.join(gdir, f"{name}.h5"))
        if not numpy.array_equal(g["stations"].astype(str), st.names) or not numpy.allclose(g["vertices"], v):
            raise ValueError(f"{gdir}/{name}.h5: other stations or vertices")
        G[name] = numpy.einsum("sevc,vp->secp", g["G"], W)  # stations, ENU, component, node
    return G, st.names


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    dy, dz = float(opts.get("dy", 50)) * 1e3, float(opts.get("dz", 10)) * 1e3
    ymax = float(opts.get("ymax", 250)) * 1e3
    v = Fault(args[0], args[1]).vertices
    yk = numpy.arange(numpy.floor(v[:, 1].min() / dy), numpy.ceil(v[:, 1].max() / dy) + 1) * dy
    zk = numpy.arange(0, numpy.ceil(-v[:, 2].min() / dz) + 1) * dz
    W = (hat(v[:, 1], yk)[:, :, None] * hat(-v[:, 2], zk)[:, None, :]).reshape(len(v), -1)
    nodes = numpy.stack(numpy.meshgrid(yk, zk, indexing="ij"), -1).reshape(-1, 2)
    keep = (W.sum(0) >= 1) & (numpy.abs(nodes[:, 0]) <= ymax + 1)
    nodes = nodes[keep]
    topo, names_t = node_G(*args[:4], yk, zk, keep)
    flat, names_f = node_G(*args[4:8], yk, zk, keep)
    if not numpy.array_equal(names_t, names_f):
        raise ValueError("other stations")
    pairs = [("mesh: PyLith-H flat vs TDE-H flat", flat["pylith_H"], flat["tde_H"]),
             ("both: PyLith-H topo vs TDE-H topo (step 1)", topo["pylith_H"], topo["tde_H"]),
             ("topography, by PyLith: H topo vs H flat", topo["pylith_H"], flat["pylith_H"]),
             ("fault top, by TDE: topo vs flat fault", topo["tde_H"], flat["tde_H"])]
    print(f"{len(nodes)} nodes, {len(names_t)} stations; per depth row: median [min - max] over the nodes")
    for title, ga, gb in pairs:
        rel = numpy.linalg.norm(ga - gb, axis=(0, 1)) / numpy.linalg.norm(gb, axis=(0, 1))  # component, node
        print(title)
        for z in numpy.unique(nodes[:, 1]):
            row = nodes[:, 1] == z
            r, l = rel[1, row], rel[0, row]
            print(f"  {z / 1e3:4.0f} km: reverse {numpy.median(r):6.3f} [{r.min():.3f} - {r.max():.3f}]"
                  f"   left lateral {numpy.median(l):6.3f} [{l.min():.3f} - {l.max():.3f}]")
        deep = nodes[:, 1] >= 10e3
        print(f"  10-50 km: reverse median {numpy.median(rel[1, deep]):.3f}, "
              f"left lateral {numpy.median(rel[0, deep]):.3f}")


if __name__ == "__main__":
    main()
