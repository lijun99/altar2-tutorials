"""The subduction-3d Gmsh mesh with another minimum cell size: mesh_dx.py DX_KM [generate_gmsh options]."""

import sys

import generate_gmsh

generate_gmsh.App.DX_MIN = float(sys.argv.pop(1)) * generate_gmsh.App.KM
generate_gmsh.App().main()
