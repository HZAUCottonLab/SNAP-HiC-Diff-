#!/bin/bash
#DSUB -n akita_acceptance
#DSUB -q arm
#DSUB -aa
#DSUB -R cpu=4,mem=16G
#DSUB -T 14400
#DSUB -o akita_perturb/results/continuation_20261029/%J.acceptance.log
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
source /share/home/xhhuang24/biosoft/miniconda3/etc/profile.d/conda.sh
conda activate /share/home/xhhuang24/biosoft/miniconda3/envs/snaphic
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
export TMPDIR=/tmp

# These tables depend only on the completed window stage. Keep them separate
# from final scores: table 3 deliberately remains awaiting_knn_stage here.
akita_perturb/.venv/bin/python akita_perturb/scripts/evaluate.py \
    --run akita_perturb/runs --truth akita_perturb/results/truth \
    --index akita_perturb/results/bench300/index.tsv \
    --scales w25 w50 w75 w100 w125 --detector all \
    --out akita_perturb/results/scores300_window_only

akita_perturb/.venv/bin/python -u - <<'PY'
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import cooler
import numpy as np
import pandas as pd

report = Path("akita_perturb/results/continuation_20261029")
index = pd.read_csv("akita_perturb/results/bench300/index.tsv", sep="\t")
assert len(index) == 2452 and not index.sample_id.duplicated().any()
expected_starts = np.arange(256) * 4096

def inspect(row):
    record = {"sample_id": row.sample_id}
    try:
        validation = subprocess.run(["hictk", "validate", row.cool_uri],
                                    capture_output=True, text=True, timeout=120)
        record["hictk_exit_code"] = validation.returncode
        if validation.returncode:
            raise ValueError(validation.stderr[-2000:] or validation.stdout[-2000:])
        cool = cooler.Cooler(row.cool_uri)
        bins = cool.bins()[:]
        assert cool.binsize == 4096 and len(bins) == 256, "wrong resolution or bin count"
        assert bins.chrom.astype(str).eq("chr1").all(), "unexpected chromosome"
        assert np.array_equal(bins.start, expected_starts), "nonlocal or inconsistent bin starts"
        assert np.array_equal(bins.end, expected_starts + 4096), "inconsistent bin ends"
        matrix = cool.matrix(balance=False)[:]
        assert matrix.dtype.kind in "iu", f"noninteger counts: {matrix.dtype}"
        assert (matrix >= 0).all(), "negative counts"
        assert (matrix.sum(axis=1) > 0).all(), "empty bin"
        assert np.array_equal(matrix, matrix.T), "asymmetric counts"
        record["matrix_sha256"] = hashlib.sha256(matrix.astype("<i8").tobytes()).hexdigest()
        record["valid"] = True
    except Exception as error:
        record.update(valid=False, error=str(error))
    return record

records = []
with ThreadPoolExecutor(max_workers=4) as executor:
    for record in executor.map(inspect, index.itertuples(index=False)):
        records.append(record)
        if len(records) % 200 == 0:
            print(f"[counts] {len(records)}/{len(index)}", flush=True)
by_sample = {row["sample_id"]: row for row in records}
identity_failures = []
for locus in sorted(index.locus_id.unique()):
    a = by_sample[f"{locus}__identity__ctrl"]
    b = by_sample[f"{locus}__identity__pert"]
    if not a["valid"] or not b["valid"] or a["matrix_sha256"] != b["matrix_sha256"]:
        identity_failures.append(locus)
audit = {"timestamp": datetime.now(timezone.utc).isoformat(),
         "n_files": len(records), "n_valid": sum(row["valid"] for row in records),
         "coordinate_contract": "chr1:0-1048576, 256 identical bins of 4096 bp",
         "identity_pairs": 300, "identity_failures": identity_failures,
         "files": records}
(report / "counts_geometry_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
print(f"[counts] {audit['n_valid']}/{len(records)} valid; identity failures={identity_failures}")
assert audit["n_valid"] == len(records) and not identity_failures

# Inspect both the original plan's raw correlation gate and the later
# distance-detrended/delta diagnostics; do not substitute one for another.
sys.path.insert(0, "akita_perturb/scripts")
from check_roundtrip import check, check_pair
ctrl = "akita_perturb/results/pilot/ctcf_insert.ctrl.cool"
pert = "akita_perturb/results/pilot/ctcf_insert.pert.cool"
absolute = check(ctrl, min_pearson=0.85)
pair = check_pair(ctrl, pert, min_delta=0.85)
roundtrip = {"absolute": absolute, "pair": pair,
             "original_raw_pearson_gate_pass": absolute["pearson"] >= 0.85}
(report / "roundtrip_acceptance.json").write_text(json.dumps(roundtrip, indent=2) + "\n")
print(json.dumps(roundtrip, indent=2))
assert roundtrip["original_raw_pearson_gate_pass"], "original raw Pearson gate failed"
assert absolute["pass"] and pair["pass"], "detrended or delta fidelity gate failed"
print("[ok] full input/count/geometry and original round-trip acceptance")
PY
