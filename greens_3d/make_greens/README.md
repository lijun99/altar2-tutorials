# Making the Green's functions

How [data/greens.h5](../data/greens.h5) was made. Not needed to run the notebooks; the PyLith runs take
about an hour each on 16 cores.

The vertex-level Green's functions, for unit slips at the 1911 slab-top vertices between 0 and 50 km
depth, in two directions, at 324 GNSS stations:

| file | code | model |
|---|---|---|
| `tde_H.h5` | [tde.py](tde.py): triangular dislocations, [cuokada](https://github.com/earthdef/cuOkada) | H |
| `pscmp_H.h5`, `pscmp_L.h5` | [pscmp.py](pscmp.py): PSGRN/PSCMP through pyrocko's fomosto | H, L |
| `pylith_H.h5`, `pylith_L.h5`, `pylith_3D.h5` | PyLith 4 `GreensFns`, [extract_pylith.py](extract_pylith.py) | H, L, 3D |

All share [fault.py](fault.py): the slab top, its impulse vertices, PyLith's slip directions, and the
file layout.

## Steps

In a copy of PyLith's `examples/subduction-3d`, with the files here in `gf3d/`:

```bash
# the mesh, 10 km cells, and its slab-top and top-surface triangles
python gf3d/mesh_dx.py 10 --geometry --mark --generate --write --filename=input/mesh_tet_dx10.msh
python gf3d/dump_mesh.py input/mesh_tet_dx10.msh mesh_dump_dx10.npz
cp gf3d/mat_base_nodb.cfg gf3d/lean_output.cfg .

# PyLith's inputs: stations on the top surface, the impulse vertices, the layered material
python gf3d/prep_pylith.py mesh_dump_dx10.npz gf3d/gnss_stations.txt gf3d

# PyLith, one model at a time (each uses all 16 processes)
for m in H L 3D; do bash gf3d/run_pylith.sh $m 16; done
for m in H L 3D; do
    python gf3d/extract_pylith.py mesh_dump_dx10.npz output/gf3d_$m gf3d/stations.txt $m gf3d/G/pylith_$m.h5
done

# the half-space codes, with PyLith's slip directions
info=output/gf3d_H-fault_slabtop_info.h5
python gf3d/tde.py mesh_dump_dx10.npz $info gf3d/stations.txt gf3d/G/tde_H.h5
for m in H L; do
    python gf3d/pscmp.py mesh_dump_dx10.npz $info gf3d/stations.txt $m gf3d/G/pscmp_$m.h5 --stores=gf3d/stores
done

# the tutorial's file: the basis, G in it, the comparisons; and the rigidity at the fault, from short
# runs (a few impulses) with the materials' observers on, output/matcheck_{H,L,3D}
python gf3d/assemble.py mesh_dump_dx10.npz $info gf3d/stations.txt gf3d/G greens.h5
for m in H L 3D; do python gf3d/rigidity.py mesh_dump_dx10.npz $info output/matcheck_$m $m greens.h5; done
```

`gnss_stations.txt` is [../data/gnss_stations.txt](../data/gnss_stations.txt). PyLith in parallel needs two
fixes for the slab's buried edges: PETSc's `DMLabelGetValueIS` copying its values
([petsc#2023](https://gitlab.com/petsc/petsc/-/work_items/2023)), and `DMPlexLabelComplete` on the
buried-edge label in PyLith's `FaultCohesive::createConstraints`.
