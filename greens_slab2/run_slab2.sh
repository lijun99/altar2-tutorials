#!/bin/bash
# PyLith Green's functions of one Slab2 mesh, model H: run_slab2.sh KIND NP [EXTRA PYLITH ARGS]
# KIND is contours or discrete; run from the directory with mesh/KIND.msh and prep/KIND/.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
# MPICH's ROMIO on NFS reports non-immediate visibility; HDF5 then refuses independent writes
export HDF5_DO_MPI_FILE_SYNC=0
kind=$1 np=$2
shift 2
name=slab2_${kind}_H
/usr/bin/time -f "$name np=$np wall %e s, maxrss %M kB" pylith gf_slab2.cfg --nodes=$np \
    --problem.defaults.name=$name \
    --problem.mesh_initializer.phases.read_mesh.reader.filename=mesh/$kind.msh \
    --problem.solution_observers.gnss_stations.reader.filename=prep/$kind/stations.txt \
    --problem.interfaces.fault_slabtop.db_auxiliary_field.iohandler.filename=prep/$kind/impulses.spatialdb \
    "$@" > $name.log 2>&1 < /dev/null
echo "$name exit $?: $(tail -1 $name.log)"
