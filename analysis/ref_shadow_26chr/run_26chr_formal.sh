#!/usr/bin/env bash
# ===== scheduler header: one ARM node, 16 cores (5 GB per core = 80 GB). The wall limit is the timeout below. =====
#DSUB -n rs26_formal
#DSUB -aa
#DSUB -q arm
#DSUB -R 'cpu=16'
#DSUB -o /share/home/xhhuang24/orca/workspaces/SNAP-HiC-Diff/ref-shadow-26chr/outputs/ref_shadow_26chr/logs/rs26_formal_%J.out
#DSUB -e /share/home/xhhuang24/orca/workspaces/SNAP-HiC-Diff/ref-shadow-26chr/outputs/ref_shadow_26chr/logs/rs26_formal_%J.err
# ===== end of scheduler header =====
# Reference Shadow 26chr: 26-chromosome formal run; writes outputs/ref_shadow_26chr/formal_v1/
# Submit only after independent review:  dsub -s /share/home/xhhuang24/orca/workspaces/SNAP-HiC-Diff/ref-shadow-26chr/analysis/ref_shadow_26chr/run_26chr_formal.sh
# (never 'dsub ls': it submits a job).  No git on the compute node: provenance comes from PROVENANCE.json.
set -euo pipefail
HERE=/share/home/xhhuang24/orca/workspaces/SNAP-HiC-Diff/ref-shadow-26chr/analysis/ref_shadow_26chr
OUT=/share/home/xhhuang24/orca/workspaces/SNAP-HiC-Diff/ref-shadow-26chr/outputs/ref_shadow_26chr
PY=/share/home/xhhuang24/biosoft/miniconda3/envs/snaphic/bin/python
cd "$HERE"
sha256sum -c SHA256SUMS
mkdir -p "$OUT/tmp" "$OUT/logs"
TAG="${DSUB_JOBID:-${JOB_ID:-$$}}_$(date +%s)"
MPLDIR="$OUT/tmp/mpl_$TAG"
mkdir -p "$MPLDIR"
if [ ! -s "$OUT/selftest/PASSED.json" ]; then
  echo "STOPPED: run_selftest.sh has not passed (no $OUT/selftest/PASSED.json)" >&2
  exit 4
fi
rc=0
env -i HOME="$HOME" PATH=/usr/bin:/bin LANG=C.UTF-8 LC_ALL=C.UTF-8 \
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  PYTHONDONTWRITEBYTECODE=1 PYTHONHASHSEED=0 MPLBACKEND=Agg MPLCONFIGDIR="$MPLDIR" \
  RS_OUT_ROOT="$OUT" RS_MINIMAP2=/share/software/app/arm/minimap2/2.28/bin/minimap2 \
  RS_ZSTD=/share/home/xhhuang24/biosoft/miniconda3/envs/snaphic/bin/zstd \
  timeout --signal=TERM --kill-after=60 5340 "$PY" -s rs_pipeline.py --threads 16 --out formal_v1 || rc=$?
rm -rf "$MPLDIR"
if [ "$rc" -eq 124 ]; then
  echo "STOPPED: the limit of 5340 s was reached (hard kill at 5400 s = 24.00 core-hours on 16 cores)" >&2
elif [ "$rc" -eq 137 ]; then
  echo "STOPPED: killed (exit code 137): out of memory, or still running 60 s after the limit" >&2
fi
exit "$rc"
