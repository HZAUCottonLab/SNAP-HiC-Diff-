#!/bin/bash
#DSUB -n akita_finish_pilot
#DSUB -q arm
#DSUB -aa
#DSUB -R cpu=8,mem=32G
#DSUB -T 7200
#DSUB -o akita_perturb/results/continuation_20261029/%J.pilot.log
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
source /share/home/xhhuang24/biosoft/miniconda3/etc/profile.d/conda.sh
conda activate /share/home/xhhuang24/biosoft/miniconda3/envs/snaphic
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TF_NUM_INTRAOP_THREADS=2 TF_NUM_INTEROP_THREADS=1 PYTHONDONTWRITEBYTECODE=1

AKITA_CONDA_CACHE=${AKITA_CONDA_CACHE:-/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.snakemake/conda}
MELTRON_PREFIX=$(awk -F '\t' '$1 == "env/meltron.yaml" {print $3}' "$AKITA_CONDA_CACHE/offline.ready.tsv")
CWORLD_PREFIX=$(awk -F '\t' '$1 == "env/cworld.yaml" {print $3}' "$AKITA_CONDA_CACHE/offline.ready.tsv")
printf 'Launcher environment: %s\n' "$CONDA_PREFIX"
conda run --no-capture-output -p "$MELTRON_PREFIX" bash -c 'command -v Rscript; printf "R_HOME=%s\n" "${R_HOME-}"'
conda run --no-capture-output -p "$MELTRON_PREFIX" Rscript \
    -e 'print(R.home()); print(.libPaths()); packages <- c("DescTools", "data.table", "dplyr", "argparser"); ok <- vapply(packages, function(pkg) tryCatch({loadNamespace(pkg); TRUE}, error=function(e) {message(pkg, ": ", conditionMessage(e)); FALSE}), logical(1)); print(ok); stopifnot(all(ok))'
conda run --no-capture-output -p "$CWORLD_PREFIX" \
    perl -I env/cworld-dekker/lib -Mcworld::dekker -e 'print "CWorld module available\n"'

snakemake downstream_all --snakefile akita_perturb/Snakefile.downstream \
    --cores 8 --rerun-incomplete \
    --use-conda --conda-prefix "$AKITA_CONDA_CACHE" --conda-frontend conda \
    --config downstream_loci="['L00000']" \
    --dry-run \
    > akita_perturb/results/continuation_20261029/pilot_plan.log 2>&1
snakemake downstream_all --snakefile akita_perturb/Snakefile.downstream \
    --cores 8 --rerun-incomplete \
    --use-conda --conda-prefix "$AKITA_CONDA_CACHE" --conda-frontend conda \
    --config downstream_loci="['L00000']"
