"""Vertex-level Green's functions of the homogeneous half space (model H) from triangular dislocations
(cuokada), with the same slip basis as PyLith's impulses: P1 hat functions on the slab-top triangles,
constant on k*k sub-triangles, along PyLith's strike_dir and up_dip_dir; stations on z = 0.

usage: python tde.py MESH_DUMP FAULT_INFO_H5 STATIONS OUT_H5 [--nsub=4] [--check=8]

FAULT_INFO_H5 is a PyLith fault_slabtop_info.h5 (the slip directions), STATIONS PyLith's
stations.txt. --check=K also computes a few impulses with K*K sub-triangles and prints the change.
"""

import sys
import time

import cuokada
import numpy

from fault import Fault, Stations, save

CRUST = (3000.0, 4.0, 7.0)  # density (kg/m^3), vs, vp (km/s): model H


def poisson(vs, vp):
    return (vp**2 - 2 * vs**2) / (2 * (vp**2 - vs**2))


def impulse(fault, obs, sub, w, v, comp):
    """Mesh x, y, z displacements (stations, 3) of a unit slip along component comp at vertex v."""
    t, corner = numpy.nonzero(fault.tri == v)
    tris = sub[t].reshape(-1, 3, 3)
    b = w[:, corner].T.reshape(-1, 1) * fault.slip_vectors()[v, comp]
    # cuokada's frame: n (right hand, up), s = z x n, d = n x s
    nn = numpy.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
    nn /= numpy.linalg.norm(nn, axis=1)[:, None]
    ss = numpy.cross([0.0, 0.0, 1.0], nn)
    ss /= numpy.linalg.norm(ss, axis=1)[:, None]
    dd = numpy.cross(nn, ss)
    s3 = numpy.c_[(b * ss).sum(1), (b * dd).sum(1), (b * nn).sum(1)]
    return cuokada.tri_disp_sum(obs, numpy.ascontiguousarray(tris), s3, NU)


NU = poisson(*CRUST[1:])

if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    dump, info, stations, out = args
    nsub = int(opts.get("nsub", 4))
    fault = Fault(dump, info)
    st = Stations(stations)
    obs = numpy.c_[st.xy, numpy.zeros(len(st.xy))]
    sub, w = fault.subtriangles(nsub)
    t0 = time.perf_counter()
    G = numpy.empty((len(obs), 3, len(fault.imp), 2))
    for i, v in enumerate(fault.imp):
        for c in range(2):
            G[:, :, i, c] = impulse(fault, obs, sub, w, v, c)
    G = st.to_enu(G)
    print(f"tde: {len(fault.imp)} vertices, {len(obs)} stations, nu {NU:.4f}, {nsub}x{nsub} sub-triangles, "
          f"{time.perf_counter() - t0:.1f} s")
    save(out, G, st, fault, code="tde", model="H", nsub=nsub, nu=NU)
    if "check" in opts:
        k = int(opts["check"])
        subk, wk = fault.subtriangles(k)
        rel = []
        for i in numpy.linspace(0, len(fault.imp) - 1, 20).astype(int):
            for c in range(2):
                u = st.to_enu(impulse(fault, obs, subk, wk, fault.imp[i], c)[:, :, None])[:, :, 0]
                rel.append(numpy.linalg.norm(G[:, :, i, c] - u) / numpy.linalg.norm(u))
        print(f"{nsub}x{nsub} vs {k}x{k} sub-triangles, 40 impulses: change median {numpy.median(rel):.2e}, "
              f"max {numpy.max(rel):.2e}")
