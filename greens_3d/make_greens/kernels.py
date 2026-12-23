"""The sensitivity kernels of the node Green's functions to the rigidity of each block, for C_p.

usage: python kernels.py GDIR GREENS_H5 [--ref=pylith_L] [--step=0.1] [--blocks=crust,mantle,slab,wedge]
                         [--group=kernels] [--add=NAME,...]

GDIR holds the vertex-level REF.h5 and, per block, REF_{block}.h5, the run with that block's rigidity
times 1 + step (prep_kernels.py). They go to the nodes with GREENS_H5's basis, as assemble.py's G, and
K_block = (G_block - G_ref) / step, the change of G per relative change of the block's rigidity, is
added to GREENS_H5 as GROUP/{block}, (observations, parameters): kernels about L, kernels3D about 3D.
With --add, GDIR/NAME.h5 also goes to the nodes, as GREENS_H5's G/NAME.
"""

import os
import sys

import h5py
import numpy

from fault import load


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    gdir, greens = args
    ref, step = opts.get("ref", "pylith_L"), float(opts.get("step", 0.1))
    blocks = opts.get("blocks", "crust,mantle,slab,wedge").split(",")
    group = opts.get("group", "kernels")
    add = [n for n in opts.get("add", "").split(",") if n]
    with h5py.File(greens, "r") as h:
        W = h["basis/W"][:]
        names = h["stations/names"][:].astype(str)
        Gref_file = h[f"G/{ref}"][:] if f"G/{ref}" in h else None

    def node_G(name):
        g = load(os.path.join(gdir, f"{name}.h5"))
        if not numpy.array_equal(g["stations"].astype(str), names) or len(g["vertices"]) != len(W):
            raise ValueError(f"{name}.h5: other stations or vertices")
        return numpy.einsum("sevc,vp->escp", g["G"], W).reshape(3 * len(names), -1)

    G0 = node_G(ref)
    if Gref_file is not None:
        print(f"{ref}: against {greens}'s, {numpy.abs(G0 - Gref_file).max() / numpy.abs(G0).max():.1e} of the largest")
    with h5py.File(greens, "a") as h:
        for block in blocks:
            K = (node_G(f"{ref}_{block}") - G0) / step
            rel = numpy.linalg.norm(K * step, axis=0) / numpy.linalg.norm(G0, axis=0)
            print(f"{block:7s}: |dG| / |G| for a {step:g} change, median {numpy.median(rel):.4f}, "
                  f"largest {rel.max():.4f}")
            if f"{group}/{block}" in h:
                del h[f"{group}/{block}"]
            h.create_dataset(f"{group}/{block}", data=K.astype("f4"), compression="gzip", shuffle=True)
        h[group].attrs["ref"] = ref
        h[group].attrs["step"] = step
        h[group].attrs["blocks"] = ",".join(blocks)
        for name in add:
            g = node_G(name)
            if f"G/{name}" in h:
                del h[f"G/{name}"]
            h.create_dataset(f"G/{name}", data=g.astype("f4"), compression="gzip", shuffle=True)
            print(f"G/{name}: |G - G_ref| / |G_ref| {numpy.linalg.norm(g - G0) / numpy.linalg.norm(G0):.4f}")


if __name__ == "__main__":
    main()
