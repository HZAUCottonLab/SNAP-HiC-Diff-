#!/usr/bin/env bash
#DSUB -n pansnap_p1_1
#DSUB -q arm
#DSUB -aa
#DSUB -R 'cpu=16'
#DSUB -o /share/home/xhhuang24/orca/workspaces/SNAP-HiC-Diff/snap-pan3d-algo/phase1/1_p1_test_pack_%J.out
#DSUB -e /share/home/xhhuang24/orca/workspaces/SNAP-HiC-Diff/snap-pan3d-algo/phase1/1_p1_test_pack_%J.err
# Memory budget 80 GB. Queue supplies memory per core. Reserve 60 s for KILL and 30 s for startup.
set -euo pipefail
cd /share/home/xhhuang24/orca/workspaces/SNAP-HiC-Diff/snap-pan3d-algo/phase1
export CUDA_VISIBLE_DEVICES="" TORCH_DEVICE_BACKEND_AUTOLOAD=0
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export NUMBA_NUM_THREADS=1 BLIS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export P1_DONAU=1 P1_CORES=16 PYTHONHASHSEED=71031
unset PYTHONPATH
SN_PY=/share/home/xhhuang24/biosoft/miniconda3/envs/snaphic/bin/python
PT_PY=/share/home/xhhuang24/biosoft/miniconda3/bin/python3
export SN_PY PT_PY
exec timeout --signal=TERM --kill-after=60 14310 bash -euc '
sha256sum -c SHA256SUMS
exec "$SN_PY" p1_run.py config_phase1.json step1 --resume "$@"
' p1 "$@"
