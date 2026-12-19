"""Compare the two Slab2 meshes: PyLith-H against TDE-H on each, vertex by vertex; the contour surface's
depth against the CFM triangles'; and the displacements of the same smooth slips on both.

usage: python compare_slab2.py GEOMETRY_NPZ DIR [--width=80:15]  (the test slips' widths along strike and in depth, km)

DIR holds, per kind (contours, discrete), mesh/{kind}.npz and G/{kind}/{pylith_H,tde_H}.h5.
"""

import os
import sys

import h5py
import numpy

BANDS = [(15, 25), (25, 35), (35, 45), (45, 55)]
# smooth test slips: reverse slip, gaussian in along-strike y and depth, at three latitudes and two depths
PATCHES = [(y, d) for y in (-300e3, 0.0, 300e3) for d in (25e3, 40e3)]


def load(path):
    with h5py.File(path, "r") as h:
        return {k: h[k][:] for k in ("G", "stations", "vertices")}


def rel(a, b):
    # |a - b| / |b| over the stations' three components, per vertex and component
    return numpy.linalg.norm(a - b, axis=(0, 1)) / numpy.linalg.norm(b, axis=(0, 1))


def depth_of(xy, nodes, tri):
    """The depth (m, down) of the triangulated surface under each point of xy, nan outside."""
    a, b, c = (nodes[tri[:, k]] for k in range(3))
    det = (b[:, 1] - c[:, 1]) * (a[:, 0] - c[:, 0]) + (c[:, 0] - b[:, 0]) * (a[:, 1] - c[:, 1])
    out = numpy.full(len(xy), numpy.nan)
    for i, (x, y) in enumerate(xy):
        l1 = ((b[:, 1] - c[:, 1]) * (x - c[:, 0]) + (c[:, 0] - b[:, 0]) * (y - c[:, 1])) / det
        l2 = ((c[:, 1] - a[:, 1]) * (x - c[:, 0]) + (a[:, 0] - c[:, 0]) * (y - c[:, 1])) / det
        l3 = 1 - l1 - l2
        k = numpy.flatnonzero((l1 >= -1e-9) & (l2 >= -1e-9) & (l3 >= -1e-9))
        if len(k):
            k = k[0]
            out[i] = -(l1[k] * a[k, 2] + l2[k] * b[k, 2] + l3[k] * c[k, 2])
    return out


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    geometry, root = args
    width = tuple(float(w) * 1e3 for w in opts.get("width", "80:15").split(":"))
    geo = numpy.load(geometry)
    G, shift = {}, {}
    for kind in ("contours", "discrete"):
        p, t = (load(os.path.join(root, "G", kind, f"{c}_H.h5")) for c in ("pylith", "tde"))
        if not (numpy.array_equal(p["stations"], t["stations"]) and numpy.allclose(p["vertices"], t["vertices"])):
            raise ValueError(f"{kind}: PyLith and TDE differ in stations or vertices")
        G[kind] = (p["G"], t["G"], p["vertices"])
        r = rel(p["G"], t["G"])  # vertices, (left lateral, reverse)
        depth = -p["vertices"][:, 2] / 1e3
        print(f"{kind}: {len(depth)} impulse vertices; PyLith-H vs TDE-H, median [90th percentile] per depth band")
        for d0, d1 in BANDS:
            k = (depth >= d0) & (depth < d1 + (d1 == 55))
            print(f"  {d0}-{d1} km ({k.sum():3d}): left lateral {numpy.median(r[k, 0]):.3f} "
                  f"[{numpy.percentile(r[k, 0], 90):.3f}], reverse {numpy.median(r[k, 1]):.3f} "
                  f"[{numpy.percentile(r[k, 1], 90):.3f}]")

    # option 2's vertices are the CFM nodes; option 1's surface against the CFM triangles
    v2 = G["discrete"][2]
    gap = numpy.sqrt(((v2[:, None, :] - geo["nodes"][None, :, :]) ** 2).sum(-1).min(axis=1))
    print(f"discrete: {len(v2)} impulse vertices, at most {gap.max():.3g} m from a CFM node")
    m1 = numpy.load(os.path.join(root, "mesh", "contours.npz"))
    dz = (depth_of(geo["nodes"][:, :2], m1["xyz"], m1["slabtop"]) + geo["nodes"][:, 2]) / 1e3
    ok = numpy.isfinite(dz)
    print(f"contours surface - CFM, depth at the {ok.sum()} CFM nodes over it (km): median {numpy.median(dz[ok]):+.2f}, "
          f"|.| 90th percentile {numpy.percentile(abs(dz[ok]), 90):.2f}, largest {abs(dz[ok]).max():.2f}")

    # the same smooth reverse slips on both meshes
    def slip(v, y, d):
        return numpy.exp(-0.5 * ((v[:, 1] - y) / width[0]) ** 2 - 0.5 * ((-v[:, 2] - d) / width[1]) ** 2)

    print(f"smooth reverse slips (y, depth km), widths {width[0] / 1e3:g} and {width[1] / 1e3:g} km: |u_a - u_b| / |u_b|")
    print(f"  {'patch':>12s} {'PyLith vs TDE, 1':>17s} {'PyLith vs TDE, 2':>17s} {'PyLith 1 vs 2':>14s} {'TDE 1 vs 2':>11s}")
    for y, d in PATCHES:
        u = {}
        for kind, (gp, gt, v) in G.items():
            s = slip(v, y, d)
            u[kind] = (gp[:, :, :, 1] @ s, gt[:, :, :, 1] @ s)
        f = lambda a, b: numpy.linalg.norm(a - b) / numpy.linalg.norm(b)
        print(f"  {y / 1e3:+5.0f}, {d / 1e3:2.0f} {f(*u['contours']):17.3f} {f(*u['discrete']):17.3f} "
              f"{f(u['contours'][0], u['discrete'][0]):14.3f} {f(u['contours'][1], u['discrete'][1]):11.3f}")


if __name__ == "__main__":
    main()
