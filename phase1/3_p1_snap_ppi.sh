#!/usr/bin/env bash
#DSUB -n pansnap_p1_3
#DSUB -q arm
#DSUB -aa
#DSUB -R 'cpu=32'
#DSUB -o /share/home/xhhuang24/orca/workspaces/SNAP-HiC-Diff/snap-pan3d-algo/phase1/3_p1_snap_ppi_%J.out
#DSUB -e /share/home/xhhuang24/orca/workspaces/SNAP-HiC-Diff/snap-pan3d-algo/phase1/3_p1_snap_ppi_%J.err
# Memory budget 160 GB. Queue supplies memory per core. Reserve 60 s for KILL and 30 s for startup.
set -euo pipefail
cd /share/home/xhhuang24/orca/workspaces/SNAP-HiC-Diff/snap-pan3d-algo/phase1
export CUDA_VISIBLE_DEVICES="" TORCH_DEVICE_BACKEND_AUTOLOAD=0
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 BLIS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export OMP_THREAD_LIMIT=1 OMP_DYNAMIC=FALSE MKL_DYNAMIC=FALSE
export P1_DONAU=1 P1_CORES=32 PYTHONHASHSEED=71031
unset PYTHONPATH
SN_PY=/share/home/xhhuang24/biosoft/miniconda3/envs/snaphic/bin/python
PT_PY=/share/home/xhhuang24/biosoft/miniconda3/bin/python3
export SN_PY PT_PY
exec timeout --signal=TERM --kill-after=60 12510 bash -euc '
sha256sum -c SHA256SUMS
exec "$SN_PY" p1_run.py config_phase1.json step3 "$@"
' p1 "$@"
