"""The subduction-3d Gmsh mesh with another minimum cell size: mesh_dx.py DX_KM [generate_gmsh options]."""

import os
import sys

sys.path.insert(0, os.getcwd())  # generate_gmsh.py, in examples/subduction-3d
import generate_gmsh  # noqa: E402

generate_gmsh.App.DX_MIN = float(sys.argv.pop(1)) * generate_gmsh.App.KM
generate_gmsh.App().main()
