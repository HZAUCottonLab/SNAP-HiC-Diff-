#!/bin/bash
#DSUB -n akita_sim300
#DSUB -R cpu=4,mem=32G
#DSUB -T 21600
#DSUB -o %J.sim300.out
#DSUB -e %J.sim300.err
set -euo pipefail
cd /share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.claude/worktrees/gracious-shamir-1ebeaf

export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 TF_NUM_INTRAOP_THREADS=1 TF_NUM_INTEROP_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

akita_perturb/.venv/bin/python akita_perturb/scripts/batch_simulate.py \
  --n-loci 300 \
  --classes identity,ctcf_insert,ctcf_delete,random_delete,random_insert \
  --out-dir akita_perturb/results/bench300 \
  --index-out akita_perturb/results/bench300/index.tsv \
  --resume
