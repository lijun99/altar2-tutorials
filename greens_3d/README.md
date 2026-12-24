# Green's functions in a 3-D earth

How much the Green's functions of a subduction zone depend on the earth model, and how much that
changes a slip inversion. The fault is the slab top of PyLith's Cascadia example
(`examples/subduction-3d`), the data are GNSS displacements at 324 stations, and the earth models
are:

| model | material |
|---|---|
| **H** | a homogeneous half space, μ = 48 GPa |
| **L** | layered: a crust of 48 GPa above 30 km depth, a mantle of 58 GPa below |
| **3D** | **L** with a stiff slab, 69 GPa, and a soft accretionary wedge at the trench, 29.4 GPa |

The Green's functions come from three codes: triangular dislocations (TDE) for **H**, PSCMP for
**H** and **L**, and PyLith's finite elements for all three. The slab is the example's, from smoothed
Slab 1.0 contours. PyLith's mesh, with cells of about 10 km, has the topography and bathymetry at its
top, while the half-space codes have a flat surface at sea level. PyLith's difference from them comes
mostly from its mesh: on a flat-top version of the mesh it is the same, 8 % at depth
([make_greens](make_greens/README.md#the-flat-top-check)). The materials are round values: this is a benchmark,
not a model of Cascadia.

## The notebooks

1. [step1_greens.ipynb](step1_greens.ipynb): the codes checked against each other, and the Green's
   functions of the earth models compared, on the slab's vertices and on a coarse basis of 66 nodes.
2. [step2_altar.ipynb](step2_altar.ipynb): a synthetic megathrust earthquake, its data made with
   PyLith's **3D** model, inverted by AlTar with the Green's functions of each model and code; the
   slip, potency, moment, centroid, fit and log evidence of each, against the truth.
3. [step3_cp.ipynb](step3_cp.ipynb): the uncertainty of the Green's functions: PyLith's mesh error,
   measured in the half space and subtracted, and the earth model's, as a prediction covariance
   $C_p$ from PyLith's sensitivity kernels to the rigidity of each block; the inversions of step 2
   with PyLith's corrected layered Green's functions and the half-space codes, without and with
   $C_p$.
4. [step4_cp3d.ipynb](step4_cp3d.ipynb): the 3-D model itself wrong: data from a 3-D earth with
   other rigidities in its blocks, inverted with the nominal **3D** model, without $C_p$ and with
   $C_p$ from the kernels about **3D** or about **L**.
5. [step5_slab2.ipynb](step5_slab2.ipynb): the slab wrong: data from the **3D** model with Slab2's
   slab instead of the example's, with the nominal rigidities and with step 4's, inverted with the
   nominal **3D** model, without and with $C_p$ from the rigidity kernels.

They are stored with their outputs.

## The files

- `data/greens.h5`: everything the notebooks read, 10 MB: the slab-top mesh (`fault/`), with the
  rigidity on each side of the fault in each model (`fault/mu/`); the stations (`stations/`); the
  basis, bilinear in along-strike distance (50 km) and depth (10 km), |y| ≤ 250 km
  (`basis/nodes`, `basis/W`); the Green's functions on the basis, east, north and up at each
  station for left-lateral and reverse slip at each node (`G/{code}_{model}`, 972 x 132); and the
  vertex-level differences between pairs of them (`compare/`); and the sensitivity kernels of
  PyLith's layered and 3-D Green's functions to the rigidity of each block (`kernels/{block}`,
  `kernels3D/{block}`, 972 x 132), and the Green's functions of step 4's perturbed earth
  (`G/pylith_3D_true`); and those of step 5's slab, Slab2's, on the same nodes
  (`G/pylith_3D_slab2`, `G/pylith_3D_true_slab2`), with its impulse vertices, their areas and its
  basis (`mesh_slab2/`);
- `static.pfg`: the static inversion of steps 2 to 5, by AlTar's perturbation controller, with Gaussian
  priors; the runs choose the Green's functions on the command line;
- `make_greens/`: the scripts and the [recipe](make_greens/README.md) that made `data/greens.h5`.

`results/` is made by steps 2 to 5, and is not in the repository.

## Running them

- Step 1 needs numpy, h5py and matplotlib, and takes seconds.
- Step 2 needs AlTar 2 with the perturbation controller (`altar.bayesian.perturbation`, in the
  develop branch). It runs on a CPU, in seconds.
- Steps 3 to 5 also need the adaptive $C_p$'s `damping` (`altar.models.cp.adaptive`, in the develop
  branch). They run on a CPU, in seconds.
- Remaking the Green's functions needs PyLith 5 (5.0.2 here), pyrocko with PSGRN/PSCMP, and
  [cuokada](https://github.com/earthdef/cuOkada); the PyLith runs take about an hour each on 16
  cores. See [make_greens/README.md](make_greens/README.md).
