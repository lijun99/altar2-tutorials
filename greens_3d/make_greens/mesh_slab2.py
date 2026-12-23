"""The subduction-3d Gmsh mesh with the slab of other contours, e.g. Slab2's from contours_slab2.py.

usage: python gf3d/mesh_slab2.py DX_KM CONTOURS_TXT_GZ [generate_gmsh options], from PyLith's
examples/subduction-3d. The slab, its up-dip extension and the splay fault are built from the contours
as generate_gmsh.py builds them from the example's; the surfaces are found by geometry (mesh_flat.py),
since other contours change Gmsh's tags. The topography is kept.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mesh_flat  # noqa: E402

mesh_flat.App.SLAB_CONTOURS_FILENAME = sys.argv.pop(2)
mesh_flat.App.DX_MIN = float(sys.argv.pop(1)) * mesh_flat.App.KM
mesh_flat.App().main()
