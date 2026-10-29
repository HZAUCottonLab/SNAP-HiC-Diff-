#!/bin/bash
#DSUB -n akita_finish_all
#DSUB -q arm
#DSUB -aa
#DSUB -R cpu=64,mem=128G
#DSUB -T 86400
#DSUB -o akita_perturb/results/continuation_20261029/%J.full.log
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
source /share/home/xhhuang24/biosoft/miniconda3/etc/profile.d/conda.sh
conda activate /share/home/xhhuang24/biosoft/miniconda3/envs/snaphic
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export TF_NUM_INTRAOP_THREADS=2 TF_NUM_INTEROP_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export TMPDIR=/tmp
AKITA_CONDA_CACHE=${AKITA_CONDA_CACHE:-/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.snakemake/conda}

snakemake downstream_all --snakefile akita_perturb/Snakefile.downstream \
    --cores 64 --scheduler greedy --rerun-incomplete --latency-wait 60 \
    --use-conda --conda-prefix "$AKITA_CONDA_CACHE" --conda-frontend conda

akita_perturb/.venv/bin/python - <<'PY'
import csv
from pathlib import Path
import pandas as pd

root = Path("akita_perturb/runs")
with open("akita_perturb/results/bench300/index.tsv") as stream:
    rows = list(csv.DictReader(stream, delimiter="\t"))
eligible = [row for row in rows if row["arm"] == "ctrl" and row["perturbation"] != "random_insert"]
assert len(eligible) == 926, len(eligible)
for row in eligible:
    comparison = f"{row['locus_id']}__{row['perturbation']}__ctrl_vs_pert"
    for scale in ("w25", "w50", "w75", "w100", "w125"):
        directory = root / "window_scales/r4096" / scale
        for stage, suffix in (("knn_empirical_pvalue", "knn_enriched"), ("meltron", "meltron_merged")):
            path = directory / stage / comparison / f"{comparison}_{suffix}.tsv"
            frame = pd.read_csv(path, sep="\t")
            assert "chrom" in frame, path
            if stage == "knn_empirical_pvalue":
                assert len(frame), path
                assert not frame.duplicated(["chrom", "window_start", "window_end"]).any(), path
    union = root / "multiscale/r4096" / comparison / "candidate_union.tsv"
    assert "chrom" in pd.read_csv(union, sep="\t"), union
print("[ok] 4630 KNN files, 4630 Meltron files and 926 candidate unions are readable")
PY

akita_perturb/.venv/bin/python akita_perturb/scripts/evaluate.py \
    --run akita_perturb/runs --truth akita_perturb/results/truth \
    --index akita_perturb/results/bench300/index.tsv \
    --knn-dir akita_perturb/runs/window_scales/r4096 \
    --scales w25 w50 w75 w100 w125 --detector all \
    --candidate-dir akita_perturb/runs/multiscale/r4096 \
    --out akita_perturb/results/scores300
