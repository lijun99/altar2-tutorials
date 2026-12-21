# PyLith Green's functions on the Slab2 interface

Two ways to put the Cascadia slab of Slab2 into a PyLith mesh, compared on the Green's functions of
a homogeneous half space (**H**), where triangular dislocations (TDE) give the exact answer:

1. **contours**: depth contours of the Slab2 grid, 15-55 km every 5 km and every 0.1° of latitude, as
   the control points of one B-spline surface, which Gmsh meshes (cells of about 20 km).
2. **discrete**: the triangles of the CRESCENT Cascadia fault model's SSE mesh (652 vertices, edges of
   about 20 km), kept as they are, so PyLith's fault vertices are the SSE mesh's.

Both faults are buried, 15-55 km deep, in a box 1000 × 1650 km and 400 km deep with a flat top; the
cells grow from 20 km on the fault to 100 km. PyLith holds the slip on the fault's edges at zero and
puts impulses at the 503 (option 1) or 516 (option 2) interior vertices; the stations are the SSE
study's 466 GNSS sites. The scripts read the CFM mesh, the Slab2 grid and the stations by path; they
are not in this repository.

## The scripts

| script | environment | |
|---|---|---|
| `geometry_slab2.py` | pyproj | the CFM nodes and the Slab2 contours, in mesh coordinates |
| `mesh_slab2.py` | Gmsh (PyLith's) | the mesh of either option |
| `prep_slab2.py` | h5py | PyLith's stations and impulses |
| `gf_slab2.cfg`, `run_slab2.sh` | PyLith | the Green's functions |
| `greens_slab2.py` | [make_greens](../greens_3d/make_greens/README.md) | extraction, and TDE on the same triangles |
| `compare_slab2.py` | | the comparison below |
| `run_all.sh` | | PyLith, extraction, TDE and the comparison |

## Results

The contour surface lies within 0.5 km of the CFM triangles at 90 % of the CFM nodes (median +0.09 km,
largest 1.8 km). The station displacements of smooth reverse slips, Gaussian 80 km along strike and
15 km in depth:

| slip at (y km, depth km) | PyLith vs TDE, 1 | PyLith vs TDE, 2 | PyLith, 1 vs 2 | TDE, 1 vs 2 |
|---|---|---|---|---|
| -300, 25 | 0.18 | 0.17 | 0.10 | 0.11 |
| -300, 40 | 0.16 | 0.20 | 0.07 | 0.12 |
| 0, 25 | 0.08 | 0.07 | 0.03 | 0.08 |
| 0, 40 | 0.09 | 0.10 | 0.06 | 0.11 |
| +300, 25 | 0.07 | 0.06 | 0.02 | 0.04 |
| +300, 40 | 0.09 | 0.08 | 0.04 | 0.05 |

(|u_a − u_b| / |u_b| over all stations.) The two options are equally close to TDE: 6-10 % in the
middle and north, 16-20 % in the south. Single-vertex impulses differ from TDE by 50-75 % (median) on
both: 20 km cells resolve smooth slip, not slip at one vertex.

## Known problems

- Slab2's last row, 50.05° N, is cut off at depth; `geometry_slab2.py` stops at 50.0° N.
- PyLith's development version fails to insert a buried fault ("Invalid cohesive label") at some
  process counts and not at others, for both options; releases 5.0.0-5.0.2 have the same code. The
  causes are in PETSc's `DMPlexLabelCohesiveComplete` and in PyLith's
  `TopologyOps::updateCohesiveLabel`. The fixes are on the branches
  [`fix-buried-edges`](https://github.com/lijun99/pylith/tree/fix-buried-edges) of PyLith and
  [`plex-buried-edges`](https://github.com/lijun99/petsc/tree/plex-buried-edges) of PETSc. With both
  fixes, both options insert the fault at 1, 2, 4, 8 and 12 processes, and the Green's functions at
  8 and 12 processes agree to 6e-8.
- The direction of the fault normal depends on the mesh and the process count; `make_greens`
  refuses a normal pointing down.
