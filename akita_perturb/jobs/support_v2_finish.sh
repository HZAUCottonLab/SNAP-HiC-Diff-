#!/bin/bash
#DSUB -n akita_support_v2_finish
#DSUB -q arm
#DSUB -aa
#DSUB -R cpu=32,mem=64G
#DSUB -T 172800
#DSUB -o akita_perturb/results/continuation_20261029/%J.support_v2_finish.log
# Submit only after upstream is terminal and its full300 audit has passed.
# Run on a compute node; --preflight checks receipts without running any rule.
set -euo pipefail
AKITA_REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
cd "$AKITA_REPO"
source /share/home/xhhuang24/biosoft/miniconda3/etc/profile.d/conda.sh
conda activate /share/home/xhhuang24/biosoft/miniconda3/envs/snaphic
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 TMPDIR=/tmp AKITA_BENCH_PATH_PREFIX="" MPLBACKEND=Agg
AKITA_CONDA_CACHE=${AKITA_CONDA_CACHE:-/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.snakemake/conda}
AKITA_CORES=${AKITA_CORES:-32}
AKITA_VERSION=akita_perturb/results/support_v2
AKITA_WORK="$AKITA_REPO/tmp/akita_support_v2_work"
AKITA_PYTHON="$AKITA_REPO/akita_perturb/.venv/bin/python"
AKITA_AUDIT="$AKITA_REPO/akita_perturb/jobs/support_v2_audit.py"
"$AKITA_PYTHON" "$AKITA_AUDIT" preflight
if [[ "${1:-}" == --preflight ]]; then exit 0; fi
[[ $# == 0 ]] || { echo 'Usage: support_v2_finish.sh [--preflight]' >&2; exit 2; }
# No unlock/remove-lock path: an active upstream lock must stop this job.
[[ -d "$AKITA_WORK/data" && ! -L "$AKITA_WORK/data" ]]
for name in config scripts rules env akita_perturb; do
    [[ -L "$AKITA_WORK/$name" && "$(readlink -f "$AKITA_WORK/$name")" == "$AKITA_REPO/$name" ]]
done
snakemake downstream_all --snakefile "$AKITA_REPO/akita_perturb/Snakefile.downstream" \
    --directory "$AKITA_WORK" --config downstream_config="$AKITA_VERSION/config/bench.yaml" \
    downstream_index="$AKITA_VERSION/index.tsv" --cores "$AKITA_CORES" --scheduler greedy \
    --rerun-incomplete --latency-wait 60 --use-conda \
    --conda-prefix "$AKITA_CONDA_CACHE" --conda-frontend conda
"$AKITA_PYTHON" "$AKITA_AUDIT" downstream
"$AKITA_PYTHON" akita_perturb/scripts/evaluate.py \
    --run "$AKITA_VERSION/runs" --truth "$AKITA_VERSION/truth" \
    --index "$AKITA_VERSION/index.tsv" --knn-dir "$AKITA_VERSION/runs/window_scales/r4096" \
    --scales w25 w50 w75 w100 w125 --detector all \
    --candidate-dir "$AKITA_VERSION/runs/multiscale/r4096" --out "$AKITA_VERSION/scores"
"$AKITA_PYTHON" "$AKITA_AUDIT" scores
python akita_perturb/scripts/plot_benchmark.py --scores "$AKITA_VERSION/scores"
"$AKITA_PYTHON" "$AKITA_AUDIT" final
