#!/bin/bash
#DSUB -n akita_pipe300
#DSUB -R cpu=32,mem=64G
#DSUB -T 86400
#DSUB -o %J.pipe300.out
#DSUB -e %J.pipe300.err
#
# Run the user's pipeline over the 300-locus benchmark at all five window
# scales. This is the stage that produces the *_window_pair_metrics.tsv the
# evaluation ranks, and (once knn + meltron exist at every scale) the
# candidate_union.bed the evaluation scores.
#
# Why it is a scheduler job and not a shell call: measured serial cost is
# 55.3 h (see the ledger's R34), ~14 h at -j 16. The login node kills at
# ~40 min.
#
# Why it goes through run_bench.py rather than calling snakemake directly:
# run_bench rebuilds manifest+pairs+config FROM THE 300-LOCUS INDEX (so the
# sample set is whatever the simulation actually produced, including the
# ~26 ctcf_delete loci rather than a hardcoded 300), always injects
# --config chroms="['chr1']" (omitting it silently plans 16 cotton
# chromosomes and exits 0), refuses to pass --force, clears stale locks, and
# floors the job count at 2 because hictk's --threads minimum is 2.
set -euo pipefail
cd /share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.claude/worktrees/gracious-shamir-1ebeaf

# The pipeline's own rule shells have killed wide BLAS/loky imports on a
# shared node; keep every pool inside the declared thread count.
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

INDEX=akita_perturb/results/bench300/index.tsv
if [[ ! -s "$INDEX" ]]; then
    echo "[fail] $INDEX is missing or empty -- the simulation has not finished" >&2
    exit 1
fi

# -j 16: the config's threads_per_job is 4 and hictk floors at 2, so 16 cores
# is 4 concurrent 4-thread jobs. --expect is derived from the pairs file at
# run time, never a literal.
akita_perturb/.venv/bin/python akita_perturb/scripts/run_bench.py \
    --index "$INDEX" \
    --scales w25,w50,w75,w100,w125 \
    --jobs 16 \
    --throughput akita_perturb/results/bench_throughput_300.tsv
