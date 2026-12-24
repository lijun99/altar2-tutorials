# Making the Green's functions

How [data/greens.h5](../data/greens.h5) was made. Not needed to run the notebooks; the PyLith runs take
about an hour each on 16 cores.

The vertex-level Green's functions, for unit slips at the 1911 slab-top vertices between 0 and 50 km
depth, in two directions, at 324 GNSS stations:

| file | code | model |
|---|---|---|
| `tde_H.h5` | [tde.py](tde.py): triangular dislocations, [cuokada](https://github.com/earthdef/cuOkada) | H |
| `pscmp_H.h5`, `pscmp_L.h5` | [pscmp.py](pscmp.py): PSGRN/PSCMP through pyrocko's fomosto | H, L |
| `pylith_H.h5`, `pylith_L.h5`, `pylith_3D.h5` | PyLith 5 `GreensFns`, [extract_pylith.py](extract_pylith.py) | H, L, 3D |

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

## The flat-top check

PyLith's mesh has the topography and bathymetry at its top, the half-space codes a flat surface at sea
level. To tell what of PyLith's difference from them is its mesh, [mesh_flat.py](mesh_flat.py) makes the
same mesh with a flat top at sea level: the same slab below 5 km depth, extended up to sea level instead
of the seafloor. `generate_gmsh.py` names the surfaces by their Gmsh tags, which a flat top changes, so
`mesh_flat.py` finds them by their geometry (with `--topo`, it checks that against the original tags).

```bash
python gf3d/mesh_flat.py 10 --geometry --mark --generate --write --filename=input/mesh_tet_dx10_flat.msh
python gf3d/dump_mesh.py input/mesh_tet_dx10_flat.msh mesh_dump_dx10_flat.npz
python gf3d/prep_pylith.py mesh_dump_dx10_flat.npz gf3d/gnss_stations.txt gf3d_flat

bash gf3d/run_pylith.sh H 15 gf3dflat gf3d/flat.cfg
python gf3d/extract_pylith.py mesh_dump_dx10_flat.npz output/gf3dflat_H gf3d_flat/stations.txt H gf3d/G_flat/pylith_H.h5
python gf3d/tde.py mesh_dump_dx10_flat.npz output/gf3dflat_H-fault_slabtop_info.h5 gf3d_flat/stations.txt \
    gf3d/G_flat/tde_H.h5

# G_topo holds the topography mesh's pylith_H.h5 and tde_H.h5
cd gf3d && python compare_flat.py ../mesh_dump_dx10.npz ../output/gf3d_H-fault_slabtop_info.h5 stations.txt G_topo \
    ../mesh_dump_dx10_flat.npz ../output/gf3dflat_H-fault_slabtop_info.h5 ../gf3d_flat/stations.txt G_flat
```

On this mesh PyLith crashed at 16 processes, inserting the cohesive cells, and ran at 15. The
difference of the node Green's functions, |G_a − G_b| / |G_b|, median over the nodes of each depth row,
reverse / left lateral:

| | 0 km | 10 to 50 km |
|---|---|---|
| PyLith vs TDE, flat top: the mesh | 11 / 17 % | 8.2 / 8.5 % |
| PyLith vs TDE, with topography (step 1) | 18 / 19 % | 8.2 / 8.3 % |
| PyLith, with topography vs flat top | 27 / 26 % | 3.4 / 3.3 % |
| TDE, fault to the seafloor vs to sea level | 33 / 32 % | 0.6 / 0.5 % |

The difference is mostly PyLith's mesh. The last two rows differ so much at 0 km because the flat
mesh's fault reaches up to sea level, past the seafloor; that cancels between PyLith and TDE on the same
mesh. The 3 % at depth between PyLith's two runs is the topography and the remeshing together.

## The sensitivity kernels

The kernels of [step 3](../step3_cp.ipynb), $\partial G / \partial \ln \mu_i$ for the rigidity of each
block of the mesh, crust, mantle, slab and wedge, by finite differences about model **L**: four more
PyLith runs, each with one block's density, and so its shear and bulk moduli, times 1.1.

```bash
python gf3d/prep_kernels.py gf3d            # gf3d/mat_layered_up.spatialdb, gf3d/mat_L_{block}.cfg
for b in crust mantle slab wedge; do
    bash gf3d/run_pylith.sh L_$b 14
    python gf3d/extract_pylith.py mesh_dump_dx10.npz output/gf3d_L_$b gf3d/stations.txt L_$b gf3d/G_kernels/pylith_L_$b.h5
done
ln -s ../G/pylith_L.h5 gf3d/G_kernels/pylith_L.h5
cd gf3d && python kernels.py G_kernels greens.h5     # adds kernels/{block} to greens.h5
```

For [step 4](../step4_cp3d.ipynb), the kernels about model **3D**, from the same changes of the stock
blocks' materials, and the perturbed earth, the **3D** model with other rigidities; the **3D** run
again too, with the PyLith and PETSc of the kernel runs (it matches the first to 1e-7):

```bash
python gf3d/prep_kernels.py gf3d --model=3D --truth=crust:0.85,mantle:1.1,slab:1.2,wedge:0.75
for m in 3D 3D_crust 3D_mantle 3D_slab 3D_wedge 3D_true; do
    bash gf3d/run_pylith.sh $m 14 gf3dk
    python gf3d/extract_pylith.py mesh_dump_dx10.npz output/gf3dk_$m gf3d/stations.txt $m gf3d/G_kernels3D/pylith_$m.h5
done
cd gf3d && python kernels.py G_kernels3D greens.h5 --ref=pylith_3D --group=kernels3D --add=pylith_3D_true
```

## The Slab2 earth

For [step 5](../step5_slab2.ipynb), the mesh with Slab2's slab instead of the example's.
[contours_slab2.py](contours_slab2.py) writes Slab2's depth contours, rows every 0.1° from 40.5 to
49.95° N, in the format of the example's `cas_contours_dep.in.txt.gz`, and
[mesh_slab2.py](mesh_slab2.py) builds the mesh from them as `generate_gmsh.py` builds it from the
example's: the slab top, its up-dip extension, the 50 km thick slab and the splay fault. Its surfaces
are found by geometry, as [mesh_flat.py](mesh_flat.py) finds them. Two limits of `generate_gmsh.py`:
Gmsh fails to fill a surface through Slab2's contours below 80 km, so they stop there, against the
example's 100 km; and its smoothing of the strike needs a third of the top contour's points to be even
(96 points here). [other_mesh.py](other_mesh.py) puts the Green's functions of the other slab on the
tutorial's nodes, with the same hat functions of y and depth.

```bash
python gf3d/contours_slab2.py cas_slab2_dep_02.24.18.xyz gf3d/cas_contours_slab2.txt.gz --depths=5:80:5
python gf3d/mesh_slab2.py 10 gf3d/cas_contours_slab2.txt.gz --geometry --mark --generate --write \
    --filename=input/mesh_tet_dx10_slab2.msh
python gf3d/dump_mesh.py input/mesh_tet_dx10_slab2.msh mesh_dump_dx10_slab2.npz
python gf3d/prep_pylith.py mesh_dump_dx10_slab2.npz gf3d/gnss_stations.txt gf3d_slab2

# gf3d/slab2.cfg: the mesh, stations and impulses of gf3d_slab2/, after the material
for m in 3D 3D_true; do
    bash gf3d/run_pylith.sh $m 14 gf3dslab2 gf3d/slab2.cfg
    python gf3d/extract_pylith.py mesh_dump_dx10_slab2.npz output/gf3dslab2_$m gf3d_slab2/stations.txt $m \
        gf3d/G_slab2/pylith_$m.h5
done
cd gf3d && python other_mesh.py ../mesh_dump_dx10_slab2.npz ../output/gf3dslab2_3D-fault_slabtop_info.h5 G_slab2 \
    greens.h5 slab2
```

`cas_slab2_dep_02.24.18.xyz` is Slab2's Cascadia depth grid (Hayes et al., 2018), from the USGS.
