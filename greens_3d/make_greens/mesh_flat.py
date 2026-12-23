"""The subduction-3d Gmsh mesh with a flat top at sea level, its surfaces found by geometry, not by tag.

usage: python gf3d/mesh_flat.py DX_KM [--topo] [generate_gmsh options], from PyLith's
examples/subduction-3d; --topo keeps the DEM, to check the classification against generate_gmsh's own
tags. Writes the flat DEM etopo_flat_local.nc.
"""

import os
import sys

import gmsh
import netCDF4
import numpy

sys.path.insert(0, os.getcwd())  # generate_gmsh.py, in examples/subduction-3d
import generate_gmsh  # noqa: E402

TOL = 1.0  # m


class App(generate_gmsh.App):

    def create_geometry(self):
        super().create_geometry()
        given = {k: sorted(getattr(self, k)) for k in NAMES}
        self._classify()
        for k in NAMES:
            found = sorted(getattr(self, k))
            print(f"surfaces {k:28s} {'same' if found == given[k] else 'DIFF'} found {found} given {given[k]}")

    def _classify(self):
        X, Y, Z = self.DOMAIN_X / 2, self.DOMAIN_Y / 2, self.DOMAIN_Z
        slab, wedge = set(self.slab_volume), set(self.wedge_volume)
        patch = min(self.slab_volume, key=lambda v: gmsh.model.occ.get_mass(3, v))
        # outward normal z of each slab boundary surface
        outward = {}
        for v in self.slab_volume:
            for d, s in gmsh.model.get_boundary([(3, v)], oriented=True, recursive=False):
                com = gmsh.model.occ.get_center_of_mass(2, abs(s))
                _, uv = gmsh.model.get_closest_point(2, abs(s), com)
                n = gmsh.model.get_normal(abs(s), uv)
                outward[(v, abs(s))] = numpy.sign(s) * n[2]
        lists = {k: [] for k in NAMES}
        for _, s in gmsh.model.get_entities(2):
            cx, cy, cz = gmsh.model.occ.get_center_of_mass(2, s)
            vols = set(gmsh.model.get_adjacencies(2, s)[0])
            if len(vols) == 1:
                side = None
                if abs(cx + X) < TOL: side = "west"
                elif abs(cx - X) < TOL: side = "east"
                elif abs(cy + Y) < TOL: side = "south"
                elif abs(cy - Y) < TOL: side = "north"
                elif abs(cz + Z) < TOL: lists["surface_bottom"].append(s); continue
                else: lists["surface_top"].append(s); continue
                lists[f"surface_{side}"].append(s)
                if side in ("west", "north", "south") and not vols & slab:
                    lists[f"surface_{side}_no_slab"].append(s)
                    if side != "west" and not vols & wedge:
                        lists[f"surface_{side}_no_slab_splay"].append(s)
            elif len(vols & slab) == 1:
                v = (vols & slab).pop()
                if outward[(v, s)] > 0:
                    lists["slab_top"].append(s)
                    if v == patch: lists["slab_top_patch"].append(s)
                elif outward[(v, s)] < -0.5:  # not the steep down-dip end of the slab
                    lists["slab_bottom"].append(s)
            elif vols & wedge and not vols & slab:
                lists["surface_splay"].append(s)
        for k, v in lists.items():
            setattr(self, k, v)


NAMES = ["surface_east", "surface_west", "surface_west_no_slab", "surface_north", "surface_north_no_slab",
         "surface_north_no_slab_splay", "surface_south", "surface_south_no_slab", "surface_south_no_slab_splay",
         "surface_top", "surface_bottom", "slab_top", "slab_bottom", "slab_top_patch", "surface_splay"]


def main():
    if "--topo" in sys.argv:
        sys.argv.remove("--topo")
    else:
        flat = "etopo_flat_local.nc"
        with netCDF4.Dataset(App.FILENAME_LOCALDEM) as src, netCDF4.Dataset(flat, "w") as dst:
            for name, dim in src.dimensions.items():
                dst.createDimension(name, len(dim))
            for name, var in src.variables.items():
                out = dst.createVariable(name, var.datatype, var.dimensions)
                out.setncatts({k: var.getncattr(k) for k in var.ncattrs()})
                out[...] = numpy.zeros(var.shape) if name == "data" else var[...]
        App.FILENAME_LOCALDEM = flat
    App.DX_MIN = float(sys.argv.pop(1)) * App.KM
    App().main()


if __name__ == "__main__":
    main()
