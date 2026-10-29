#!/bin/bash
#DSUB -n akita_final_report
#DSUB -q arm
#DSUB -aa
#DSUB -R cpu=4,mem=16G
#DSUB -T 7200
#DSUB -o akita_perturb/results/continuation_20261029/%J.report.log
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
source /share/home/xhhuang24/biosoft/miniconda3/etc/profile.d/conda.sh
conda activate /share/home/xhhuang24/biosoft/miniconda3/envs/snaphic
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 TMPDIR=/tmp

python -u - <<'PY'
from datetime import datetime, timezone
from itertools import product
import json
from pathlib import Path

import numpy as np
import pandas as pd

root = Path("akita_perturb/results")
reports = root / "continuation_20261029"
scores = root / "scores300"
index = pd.read_csv(root / "bench300/index.tsv", sep="\t")
classes = ("ctcf_insert", "ctcf_delete", "random_delete")
scales = ("w25", "w50", "w75", "w100", "w125")
metrics = ("MSE", "d_SSIM", "d_Spearman", "tw_score", "d_NCC")
detectors = ("tw@0.05", "topk_MSE_k1", "topk_MSE_k3", "topk_MSE_k5", "topk_MSE_k10")
expected = index[index.arm.eq("ctrl")].groupby("perturbation").size().to_dict()
upstream = json.loads((reports / "metrics_audit.json").read_text())
windows_per_locus = {scale: upstream["scales"][scale]["identity_rows"] // expected["identity"]
                     for scale in scales}
names = ("table1_class_scale.csv", "table2_effect_auroc.csv", "table3_calibration.csv",
         "table4_null_fpr.csv", "candidate_union_scores.csv", "candidate_union_null_fpr.csv")
t1, t2, t3, t4, union, null = tables = [pd.read_csv(scores / name) for name in names]

def unique_cells(frame, columns, expected_cells):
    assert not frame.duplicated(columns).any(), f"duplicate cells: {columns}"
    assert set(frame[columns].itertuples(index=False, name=None)) == set(expected_cells), columns

unique_cells(t1, ["perturbation", "scale", "detector"], product(classes, scales, detectors))
assert t1.status.eq("complete").all()
assert t1.n_loci.eq(t1.perturbation.map(expected)).all()
assert t1.n_loci_expected.eq(t1.n_loci).all()
for column in ("precision", "recall", "f1"):
    assert t1[column].dropna().between(0, 1).all(), column
assert len(t2) and t2.auroc.dropna().between(0, 1).all()
assert t2.n_unbinned.eq(0).all(), "truth effects were excluded from the bins"
assert t3.status.eq("scored").all(), "missing KNN scoring"
assert not t3.duplicated(["scale", "perturbation", "metric", "bin_lo", "bin_hi"]).any()
assert t3.n_windows.gt(0).all() and t3.n_hits.between(0, t3.n_windows).all()
assert np.allclose(t3.observed_hit_rate, t3.n_hits / t3.n_windows)
knn_totals = t3.groupby(["scale", "perturbation", "metric"]).n_windows.sum()
assert set(knn_totals.index) == set(product(scales, classes, metrics))
for (scale, cls, metric), count in knn_totals.items():
    assert count == expected[cls] * windows_per_locus[scale], (scale, cls, metric, count)

unique_cells(t4, ["scale", "detector"], product(scales, detectors))
assert t4.perturbation.eq("identity").all()
assert t4.n_windows.eq(t4.scale.map(windows_per_locus) * expected["identity"]).all()
assert t4.n_flagged.between(0, t4.n_windows).all()
assert np.allclose(t4.fpr, t4.n_flagged / t4.n_windows)
assert t4.loc[t4.detector.eq("tw@0.05"), "n_flagged"].eq(0).all(), "identity TW false positives"
unique_cells(union, ["perturbation"], [(cls,) for cls in classes])
assert union.status.eq("complete").all()
assert union.n_loci.eq(union.perturbation.map(expected)).all()
assert union.n_loci_expected.eq(union.n_loci).all()
assert len(null) == 1 and null.iloc[0].perturbation == "identity"
assert null.iloc[0].n_loci == expected["identity"] and null.iloc[0].status == "complete"
assert null.iloc[0].fpr_unit == "locus"
assert np.isclose(null.iloc[0].fpr, null.iloc[0].n_loci_flagged / expected["identity"])

counts = json.loads((reports / "counts_geometry_audit.json").read_text())
assert counts["n_files"] == counts["n_valid"] == len(index)
assert not counts["identity_failures"]
fidelity = json.loads((reports / "roundtrip_acceptance.json").read_text())
assert fidelity["original_raw_pearson_gate_pass"]
assert fidelity["absolute"]["pass"] and fidelity["pair"]["pass"]
audit = {"timestamp": datetime.now(timezone.utc).isoformat(), "status": "passed",
         "table_rows": dict(zip(names, map(len, tables))),
         "expected_loci": {key: int(value) for key, value in expected.items()},
         "windows_per_locus": windows_per_locus,
         "all_five_knn_metrics_cover_all_scored_windows": True,
         "identity_tw_fpr_zero_at_all_scales": True,
         "candidate_union": json.loads(union.to_json(orient="records")),
         "candidate_union_identity": json.loads(null.to_json(orient="records")),
         "input_counts_and_original_roundtrip_gates_passed": True}
(reports / "final_score_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
print(json.dumps(audit, indent=2))
PY

python akita_perturb/scripts/plot_benchmark.py --scores akita_perturb/results/scores300
python - <<'PY'
import json
from pathlib import Path
root = Path("akita_perturb/results/scores300/figures")
manifest = json.loads((root / "plot_manifest.json").read_text())
for key in ("effect_auroc", "knn_enrichment"):
    assert manifest[key]["status"] == "rendered", key
    for path in manifest[key]["figures"]:
        assert Path(path).is_file() and Path(path).stat().st_size > 0, path
print("[ok] six full-cohort score tables verified; both curves exported as PNG and PDF")
PY
