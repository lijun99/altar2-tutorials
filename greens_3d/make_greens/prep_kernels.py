"""The inputs of the sensitivity-kernel runs: a model with the rigidity of one block raised.

usage: python prep_kernels.py GF3D_DIR [--model=L|3D] [--step=0.1] [--truth=crust:0.85,...]

The density times 1 + step scales the shear and bulk moduli by 1 + step and keeps Poisson's ratio.

L: writes GF3D_DIR/mat_layered_up.spatialdb, the layered material with the density raised, and
GF3D_DIR/mat_L_{block}.cfg, mat_L.cfg with that material in one block.

3D: writes GF3D_DIR/mat_{block}_elastic_up.spatialdb, the block's stock material with the density
raised, and GF3D_DIR/mat_3D_{block}.cfg, mat_3D.cfg with it in that block. With --truth, also
GF3D_DIR/mat_{block}_elastic_true.spatialdb and mat_3D_true.cfg, the 3D model with each listed block's
density, and so its rigidity, times the factor given: the perturbed earth of step 4.
"""

import os
import sys

BLOCKS = ("crust", "mantle", "slab", "wedge")


def scale_density(lines, factor, ncols):
    """The spatial database's lines with the density, the 4th column of its data lines, times factor."""
    out = []
    for line in lines:
        f = line.split()
        if len(f) == ncols and not line.startswith(("//", " ")) and _number(f[0]):
            f[3] = f"{float(f[3]) * factor:g}"
            line = " ".join(f)
        out.append(line)
    return out


def _number(s):
    try:
        float(s)
        return True
    except ValueError:
        return False


def block_cfg(cfg, block, old, new, note):
    """cfg with the filename old of block's section replaced by new, and note added to its comment."""
    i = cfg.index(f"[pylithapp.problem.materials.{block}]")
    j = cfg.index(old, i)
    return note + cfg[:j] + new + cfg[j + len(old):]


def layered(gdir, step):
    lines = open(os.path.join(gdir, "mat_layered.spatialdb")).read().splitlines()
    out = scale_density(lines, 1 + step, 6)
    out[0] += f", the density times {1 + step:g}"
    with open(os.path.join(gdir, "mat_layered_up.spatialdb"), "w") as fh:
        fh.write("\n".join(out) + "\n")
    cfg = open(os.path.join(gdir, "mat_L.cfg")).read()
    for block in BLOCKS:
        text = cfg
        for b in BLOCKS:
            if b == block:
                text = block_cfg(text, b, "mat_layered.spatialdb", "mat_layered_up.spatialdb", "")
        text = text.replace("# L:", f"# L with the {block}'s rigidity times {1 + step:g}; L:", 1)
        with open(os.path.join(gdir, f"mat_L_{block}.cfg"), "w") as fh:
            fh.write(text)
    print(f"{gdir}: mat_layered_up.spatialdb, mat_L_{{{','.join(BLOCKS)}}}.cfg, step {step:g}")


def three_d(gdir, step, truth):
    """The stock databases are read from the working directory, examples/subduction-3d."""
    cfg = open(os.path.join(gdir, "mat_3D.cfg")).read()

    def write_db(block, factor, tag):
        lines = open(f"mat_{block}_elastic.spatialdb").read().splitlines()
        out = scale_density(lines, factor, 6)
        out.insert(1, f"// mat_{block}_elastic.spatialdb with the density times {factor:g}")
        with open(os.path.join(gdir, f"mat_{block}_elastic_{tag}.spatialdb"), "w") as fh:
            fh.write("\n".join(out) + "\n")
        return f"{os.path.basename(gdir)}/mat_{block}_elastic_{tag}.spatialdb"

    for block in BLOCKS:
        db = write_db(block, 1 + step, "up")
        text = block_cfg(cfg, block, f"mat_{block}_elastic.spatialdb", db,
                         f"# 3D with the {block}'s rigidity times {1 + step:g}\n")
        with open(os.path.join(gdir, f"mat_3D_{block}.cfg"), "w") as fh:
            fh.write(text)
    print(f"{gdir}: mat_{{{','.join(BLOCKS)}}}_elastic_up.spatialdb, mat_3D_{{...}}.cfg, step {step:g}")
    if truth:
        text = cfg
        for block, factor in truth.items():
            db = write_db(block, factor, "true")
            text = block_cfg(text, block, f"mat_{block}_elastic.spatialdb", db, "")
        note = ", ".join(f"{b} x{f:g}" for b, f in truth.items())
        with open(os.path.join(gdir, "mat_3D_true.cfg"), "w") as fh:
            fh.write(f"# the perturbed 3D earth of step 4, rigidities {note}\n" + text)
        print(f"{gdir}: mat_3D_true.cfg, {note}")


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    gdir, step = args[0], float(opts.get("step", 0.1))
    model = opts.get("model", "L")
    truth = {}
    if "truth" in opts:
        for item in opts["truth"].split(","):
            b, f = item.split(":")
            if b not in BLOCKS:
                raise ValueError(f"unknown block {b}")
            truth[b] = float(f)
    if model == "L":
        layered(gdir, step)
    elif model == "3D":
        three_d(gdir, step, truth)
    else:
        raise ValueError(f"model {model}: L or 3D")


if __name__ == "__main__":
    main()
