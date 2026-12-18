"""The inputs of the sensitivity-kernel runs: model L with the rigidity of one block raised.

usage: python prep_kernels.py GF3D_DIR [--step=0.1]

Writes GF3D_DIR/mat_layered_up.spatialdb, the layered material with the density times 1 + step, which
scales the shear and bulk moduli by 1 + step and keeps Poisson's ratio, and GF3D_DIR/mat_L_{block}.cfg,
mat_L.cfg with that material in one block, for each of crust, mantle, slab and wedge.
"""

import os
import sys

BLOCKS = ("crust", "mantle", "slab", "wedge")

args = [a for a in sys.argv[1:] if not a.startswith("--")]
opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
gdir, step = args[0], float(opts.get("step", 0.1))

# the data lines of the grid: x y z density vs vp
lines = open(os.path.join(gdir, "mat_layered.spatialdb")).read().splitlines()
out = []
for line in lines:
    f = line.split()
    if len(f) == 6 and not line.startswith(("//", " ")):
        f[3] = f"{float(f[3]) * (1 + step):g}"
        line = " ".join(f)
    out.append(line)
out[0] += f", the density times {1 + step:g}"
with open(os.path.join(gdir, "mat_layered_up.spatialdb"), "w") as fh:
    fh.write("\n".join(out) + "\n")

cfg = open(os.path.join(gdir, "mat_L.cfg")).read()
for block in BLOCKS:
    head = f"[pylithapp.problem.materials.{block}]"
    i = cfg.index(head)
    j = cfg.index("mat_layered.spatialdb", i)
    text = cfg[:j] + "mat_layered_up.spatialdb" + cfg[j + len("mat_layered.spatialdb"):]
    text = text.replace("# L:", f"# L with the {block}'s rigidity times {1 + step:g}; L:", 1)
    with open(os.path.join(gdir, f"mat_L_{block}.cfg"), "w") as fh:
        fh.write(text)
print(f"{gdir}: mat_layered_up.spatialdb, mat_L_{{{','.join(BLOCKS)}}}.cfg, step {step:g}")
