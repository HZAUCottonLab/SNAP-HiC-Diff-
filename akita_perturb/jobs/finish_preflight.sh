#!/bin/bash
#DSUB -n akita_finish_preflight
#DSUB -q arm
#DSUB -aa
#DSUB -R cpu=4,mem=16G
#DSUB -T 7200
#DSUB -o akita_perturb/results/continuation_20261029/%J.preflight.log
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
source /share/home/xhhuang24/biosoft/miniconda3/etc/profile.d/conda.sh
conda activate /share/home/xhhuang24/biosoft/miniconda3/envs/snaphic
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TF_NUM_INTRAOP_THREADS=2 TF_NUM_INTEROP_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export TMPDIR=/tmp

akita_perturb/.venv/bin/python -u - <<'PY'
from pathlib import Path
import json
import shutil
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, "akita_perturb/scripts")
from make_bench_configs import write_bench_artifacts

root = Path("akita_perturb")
report = root / "results/continuation_20261029"
report.mkdir(parents=True, exist_ok=True)
backup = report / "prior_generated"
for name in ("config/bench.yaml", "config/bench_pairs.yaml", "manifest_bench.tsv"):
    src, dst = root / name, backup / name
    if src.exists() and not dst.exists():
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, dst)

index = pd.read_csv(root / "results/bench300/index.tsv", sep="\t")
assert index.locus_id.nunique() == 300
assert len(index) == 2452
assert not index.sample_id.duplicated().any()
assert all(Path(path).is_file() for path in index.cool_uri)
artifacts = write_bench_artifacts(index, str(root))
pairs = yaml.safe_load(Path(artifacts["pairs"]).read_text())["comparisons"]
assert len(pairs) == 1226
summary = {"timestamp": datetime.now(timezone.utc).isoformat(), "loci": 300,
           "samples": len(index), "comparisons": len(pairs), "scales": {},
           "n_frac": {"min": float(index.n_frac.min()), "max": float(index.n_frac.max()),
                      "loci_nonzero": int(index.loc[index.n_frac > 0, "locus_id"].nunique())}}
for scale, bins in (("w25", 25), ("w50", 50), ("w75", 75), ("w100", 100), ("w125", 125)):
    rows = identity_rows = identity_nan = 0
    for pair in pairs:
        name = pair["name"]
        path = root / "runs/window_scales/r4096" / scale / "window_compare" / name / (name + "_window_pair_metrics.tsv")
        frame = pd.read_csv(path, sep="\t")
        assert len(frame), f"empty metrics: {path}"
        assert set(frame.chrom) == {"chr1"}, str(path)
        assert set(frame.comparison) == {name}, str(path)
        assert not frame.duplicated(["chrom", "window_start", "window_end"]).any(), str(path)
        # Production windows clip their right edge at the chromosome end.
        assert (frame.window_end == np.minimum(frame.window_start + bins * 4096, 1048576)).all(), str(path)
        rows += len(frame)
        if "__identity__" in name:
            values = pd.to_numeric(frame.MSE, errors="coerce")
            identity_nan += int(values.isna().sum())
            assert (values.dropna() == 0).all(), f"identity MSE changed: {path}"
            identity_rows += len(frame)
    summary["scales"][scale] = {"files": len(pairs), "rows": rows,
                                  "identity_rows": identity_rows, "identity_nonfinite": identity_nan}
    print(scale, summary["scales"][scale], flush=True)
(report / "metrics_audit.json").write_text(json.dumps(summary, indent=2) + "\n")
print("[ok] full metric inventory and identity audit", flush=True)
PY

akita_perturb/.venv/bin/python -u akita_perturb/scripts/build_bench_background.py \
    --index akita_perturb/results/bench300/index.tsv \
    --pairs akita_perturb/config/bench_pairs.yaml \
    --config akita_perturb/config/bench.yaml \
    --scales w25 w50 w75 w100 w125

for bins in 25 50 75 100 125; do
    python scripts/validate_knn_background.py \
        --background "akita_perturb/results/background/background_w${bins}.tsv" \
        --resolution-bp 4096 --window-bins "$bins" --step-bins "$((bins / 5))" \
        --knn-k 2000 \
        --out "akita_perturb/results/continuation_20261029/background_w${bins}_audit.json"
done

AKITA_TEST_TMP=$(mktemp -d /tmp/akita-preflight.XXXXXX)
akita_perturb/.venv/bin/python -m pytest akita_perturb/tests -q -p no:cacheprovider \
    --basetemp "$AKITA_TEST_TMP" \
    --junitxml akita_perturb/results/continuation_20261029/pytest.xml
