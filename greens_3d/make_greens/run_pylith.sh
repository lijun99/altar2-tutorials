#!/bin/bash
# PyLith Green's functions of one material model: run_pylith.sh MODEL NP [TAG] [EXTRA PYLITH ARGS]
# MODEL is H, L or 3D; run from PyLith's examples/subduction-3d with this directory copied to gf3d/.
# Needs a PyLith with the fixes for parallel buried fault edges (PETSc work item 2023) above 12 processes.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
# MPICH's ROMIO on NFS reports non-immediate visibility; HDF5 then refuses independent writes
export HDF5_DO_MPI_FILE_SYNC=0
model=$1 np=$2 tag=${3:-gf3d}
shift $(($# < 3 ? $# : 3))
name=${tag}_$model
/usr/bin/time -f "$name np=$np wall %e s, maxrss %M kB" pylith gf3d/gf3d.cfg mat_base_nodb.cfg \
    gf3d/mat_$model.cfg lean_output.cfg --nodes=$np --problem.defaults.name=$name "$@" > gf3d/$name.log 2>&1
echo "$name exit $?: $(tail -1 gf3d/$name.log)"
