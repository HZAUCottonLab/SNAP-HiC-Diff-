#!/bin/bash
#DSUB -n akita_finish_verify
#DSUB -q arm
#DSUB -aa
#DSUB -R cpu=4,mem=16G
#DSUB -T 7200
#DSUB -o akita_perturb/results/continuation_20261029/%J.verify.log
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
source /share/home/xhhuang24/biosoft/miniconda3/etc/profile.d/conda.sh
conda activate /share/home/xhhuang24/biosoft/miniconda3/envs/snaphic
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TF_NUM_INTRAOP_THREADS=2 TF_NUM_INTEROP_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export TMPDIR=/tmp
AKITA_TEST_TMP=$(mktemp -d /tmp/akita-verify.XXXXXX)
akita_perturb/.venv/bin/python -m pytest akita_perturb/tests -q -p no:cacheprovider \
    --basetemp "$AKITA_TEST_TMP" \
    --junitxml akita_perturb/results/continuation_20261029/pytest_green.xml

if snakemake --snakefile akita_perturb/Snakefile.downstream --cores 2 \
    --config tmpdir=unsupported_override --dry-run downstream_knn \
    > akita_perturb/results/continuation_20261029/config_override_check.log 2>&1; then
    echo '[fail] unsupported configuration override was accepted' >&2
    exit 1
fi
rg 'override|Override' akita_perturb/results/continuation_20261029/config_override_check.log
echo '[ok] regression tests and configuration guard'
