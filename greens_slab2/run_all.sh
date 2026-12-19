#!/bin/bash
# both Slab2 meshes, model H: PyLith (option 1; option 2 if missing), extraction, TDE, the comparison
# run_all.sh NP GPU (NP 8: the buried-edge split fails at some process counts), from the work directory; MAKE_GREENS points at greens_3d/make_greens
np=${1:-8} gpu=${2:-3}
here=$(pwd)
for k in contours discrete; do
    if [ ! -f output/slab2_${k}_H-gnss_stations.h5 ]; then
        (source ~/tools/src/pylith-build/build/setup.sh > /dev/null; bash run_slab2.sh $k $np)
    fi
done
source ~/tools/conda/etc/profile.d/conda.sh; conda activate ~/tools/conda/envs/altar-seas
export OPENBLAS_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=$gpu PYTHONPATH=/baghdad-nobak/ljzhu/cuokada/src/build
for k in contours discrete; do
    mkdir -p G/$k
    python greens_slab2.py extract mesh/$k.npz output/slab2_${k}_H prep/$k/stations.txt H G/$k/pylith_H.h5
    python greens_slab2.py tde mesh/$k.npz output/slab2_${k}_H-fault_slabtop_info.h5 prep/$k/stations.txt G/$k/tde_H.h5
done
python compare_slab2.py input/geometry.npz .
echo done $(date)
