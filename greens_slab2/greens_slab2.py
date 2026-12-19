"""Run greens_3d's tde.py or extract_pylith.py on a Slab2 mesh: its projection, and impulses at every
fault vertex off the buried edges.

usage: python greens_slab2.py {tde,extract} MESH_DUMP ...   (then the script's own arguments)

MAKE_GREENS, in the environment, is greens_3d/make_greens (default: this repository's).
"""

import os
import pathlib
import runpy
import sys

import numpy

here = pathlib.Path(__file__).resolve().parent
make_greens = pathlib.Path(os.environ.get("MAKE_GREENS", here.parent / "greens_3d" / "make_greens"))
sys.path.insert(0, str(make_greens))
import fault  # noqa: E402

tool, dump = sys.argv[1], sys.argv[2]
fault.MESH_CRS = str(numpy.load(dump)["crs"])
fault.DEPTH_KM = (-1e9, 1e9)
script = {"tde": "tde.py", "extract": "extract_pylith.py"}[tool]
sys.argv = [str(make_greens / script)] + sys.argv[2:]
runpy.run_path(str(make_greens / script), run_name="__main__")
