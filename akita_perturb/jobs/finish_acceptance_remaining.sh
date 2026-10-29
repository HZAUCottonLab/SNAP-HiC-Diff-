#!/bin/bash
#DSUB -n akita_acceptance_remaining
#DSUB -q arm
#DSUB -aa
#DSUB -R cpu=4,mem=16G
#DSUB -T 7200
#DSUB -o akita_perturb/results/continuation_20261029/%J.acceptance_remaining.log
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
source /share/home/xhhuang24/biosoft/miniconda3/etc/profile.d/conda.sh
conda activate /share/home/xhhuang24/biosoft/miniconda3/envs/snaphic
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 TMPDIR=/tmp

AKITA_TEST_TMP=$(mktemp -d /tmp/akita-geometry.XXXXXX)
akita_perturb/.venv/bin/python -m pytest akita_perturb/tests/test_reconstruct_counts.py \
    -q -p no:cacheprovider --basetemp "$AKITA_TEST_TMP" \
    --junitxml akita_perturb/results/continuation_20261029/geometry_tests.xml

python akita_perturb/scripts/plot_benchmark.py \
    --scores akita_perturb/results/scores300_window_only

akita_perturb/.venv/bin/python -u - <<'PY'
import json
from pathlib import Path
import sys
sys.path.insert(0, "akita_perturb/scripts")
from check_roundtrip import check, check_pair
ctrl = "akita_perturb/results/pilot/ctcf_insert.ctrl.cool"
pert = "akita_perturb/results/pilot/ctcf_insert.pert.cool"
absolute = check(ctrl, min_pearson=0.85)
pair = check_pair(ctrl, pert, min_delta=0.85)
result = {"absolute": absolute, "pair": pair,
          "original_raw_pearson_gate_pass": absolute["pearson"] >= 0.85}
Path("akita_perturb/results/continuation_20261029/roundtrip_acceptance.json").write_text(
    json.dumps(result, indent=2) + "\n")
print(json.dumps(result, indent=2))
assert result["original_raw_pearson_gate_pass"], "original raw Pearson gate failed"
assert absolute["pass"] and pair["pass"], "detrended or delta fidelity gate failed"
print("[ok] original round-trip gate and additional fidelity diagnostics")
PY
