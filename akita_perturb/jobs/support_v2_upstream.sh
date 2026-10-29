#!/bin/bash
#DSUB -n akita_support_v2_upstream
#DSUB -q arm
#DSUB -aa
#DSUB -R cpu=32,mem=64G
#DSUB -T 172800
#DSUB -o akita_perturb/results/continuation_20261029/%J.support_v2_upstream.log
# Reuse the production workflow unchanged, with private generated manifests.
# AKITA_BATCH_START/END select 20-locus batches, END exclusive (0..15).
# AKITA_PREFLIGHT=1 validates the first extraction DAG without running rules.
set -euo pipefail
AKITA_REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
cd "$AKITA_REPO"
source /share/home/xhhuang24/biosoft/miniconda3/etc/profile.d/conda.sh
conda activate /share/home/xhhuang24/biosoft/miniconda3/envs/snaphic
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 TMPDIR=/tmp AKITA_BENCH_PATH_PREFIX=""
AKITA_CONDA_CACHE=${AKITA_CONDA_CACHE:-/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.snakemake/conda}
AKITA_CORES=${AKITA_CORES:-32}
AKITA_BATCH_START=${AKITA_BATCH_START:-0}
AKITA_BATCH_END=${AKITA_BATCH_END:-15}
AKITA_VERSION=akita_perturb/results/support_v2
AKITA_WORK="$AKITA_REPO/tmp/akita_support_v2_work"
AKITA_TARGETS="$AKITA_REPO/$AKITA_VERSION/targets"
AKITA_FULL_CONFIG="$AKITA_REPO/$AKITA_VERSION/config/bench.yaml"
AKITA_PHASE_CONFIG=$AKITA_FULL_CONFIG

# Prepare only targets here; recovered inputs/configs must already exist.
akita_perturb/.venv/bin/python - "$AKITA_VERSION" "$AKITA_BATCH_START" "$AKITA_BATCH_END" <<'PY'
import json
from pathlib import Path
import sys
import pandas as pd

root = Path(sys.argv[1])
start, end = map(int, sys.argv[2:])
if not 0 <= start < end <= 15:
    raise ValueError("batch range must be within 0..15, with exclusive END")
receipt = json.loads((root / "recovery_receipt.json").read_text())
if receipt["status"] != "recovered" or receipt["minimal_fresh_inference_sample_ids"]:
    raise ValueError("complete, unambiguous support recovery is required")
index = pd.read_csv(root / "index.tsv", sep="\t")
if len(index) != 2452 or index.locus_id.nunique() != 300:
    raise ValueError("expected unchanged 300-locus/2452-sample cohort")
manifest = pd.read_csv(root / "manifest_bench.tsv", sep="\t")
keys = ["sample_id", "cool_uri"]
def canonical_rows(frame):
    rows = frame[keys].copy()
    rows["cool_uri"] = rows.cool_uri.map(lambda value: str(Path(value).resolve()))
    return rows.sort_values("sample_id").reset_index(drop=True)
if not canonical_rows(manifest).equals(canonical_rows(index)):
    raise ValueError("generated manifest differs from recovered index")
if not (root / "config/bench.yaml").is_file():
    raise ValueError("generate versioned benchmark configs first")
targets = root / "targets"
targets.mkdir(exist_ok=True)
runs = root / "runs"
scales = ("w25", "w50", "w75", "w100", "w125")
def save(name, paths):
    (targets / name).write_text("".join(str(p) + "\n" for p in paths))
save("convert.txt", (runs / "logs/convert_to_mcool" / f"{s}.converted" for s in index.sample_id))
for batch in range(start, end):
    loci = [f"L{i:05d}" for i in range(batch * 20, (batch + 1) * 20)]
    selected = index[index.locus_id.isin(loci)]
    if selected.locus_id.nunique() != 20:
        raise ValueError(f"incomplete batch {batch}")
    tag = f"b{batch:02d}"
    save(tag + "_extract.txt", (runs / "logs/extract_balance" / f"{s}.done" for s in selected.sample_id))
    for stage in ("gap_qc", "windows"):
        save(tag + "_" + stage + ".txt",
             (runs / "window_scales/r4096" / scale / "logs" / stage / f"{s}.done"
              for scale in scales for s in selected.sample_id))
    comparisons = [f"{r.locus_id}__{r.perturbation}__ctrl_vs_pert"
                   for r in selected[selected.arm.eq("ctrl")].itertuples(index=False)]
    save(tag + "_compare.txt",
         (runs / "window_scales/r4096" / scale / "window_compare" / c / f"{c}_window_pair_metrics.tsv"
          for scale in scales for c in comparisons))
PY

mkdir -p "$AKITA_WORK/data"
for name in config scripts rules env akita_perturb; do
    if [[ ! -e "$AKITA_WORK/$name" && ! -L "$AKITA_WORK/$name" ]]; then
        ln -s "$AKITA_REPO/$name" "$AKITA_WORK/$name"
    fi
    [[ -L "$AKITA_WORK/$name" && "$(readlink -f "$AKITA_WORK/$name")" == "$AKITA_REPO/$name" ]] || exit 1
done
[[ ! -L "$AKITA_WORK/data" ]] || exit 1

run_phase() {
    local label=$1
    shift
    echo "[$(date -Is)] start $label"
    snakemake "$@" --snakefile "$AKITA_REPO/Snakefile" --directory "$AKITA_WORK" \
        --configfile "$AKITA_PHASE_CONFIG" \
        --config chroms="['chr1']" --cores "$AKITA_CORES" --scheduler greedy \
        --rerun-incomplete --latency-wait 60 \
        --use-conda --conda-prefix "$AKITA_CONDA_CACHE" --conda-frontend conda
    echo "[$(date -Is)] finish $label"
}
run_targets() {
    local label=$1 file=$2
    local targets=()
    mapfile -t targets < "$file"
    (( ${#targets[@]} > 0 )) || return 1
    run_phase "$label" "${targets[@]}"
}

# Checkpoints are separate phases to avoid replanning after each sample.
if [[ "${AKITA_PREFLIGHT:-0}" == 1 ]]; then
    run_phase preflight --dry-run "$AKITA_VERSION/runs/logs/extract_balance/L00000__ctcf_insert__ctrl.done"
    exit 0
fi
akita_perturb/.venv/bin/python akita_perturb/scripts/prepare_batch_comparisons.py \
    "$AKITA_VERSION" --start "$AKITA_BATCH_START" --end "$AKITA_BATCH_END"
run_targets convert "$AKITA_TARGETS/convert.txt"
run_phase manifest data/manifest_mcool.tsv
akita_perturb/.venv/bin/python - "$AKITA_WORK/data/manifest_mcool.tsv" "$AKITA_REPO/$AKITA_VERSION/runs/mcool" <<'PY'
from pathlib import Path
import sys
import pandas as pd
manifest = pd.read_csv(sys.argv[1], sep="\t")
expected = Path(sys.argv[2]).resolve()
for uri in manifest.cool_uri:
    path = Path(uri.split("::", 1)[0])
    if not path.is_absolute():
        path = Path(sys.argv[1]).parents[1] / path
    if path.resolve().parent != expected:
        raise ValueError(f"generated manifest points outside new mcool directory: {uri}")
if len(manifest) != 2452:
    raise ValueError("incomplete generated manifest")
PY
for ((batch=AKITA_BATCH_START; batch<AKITA_BATCH_END; batch++)); do
    tag=$(printf 'b%02d' "$batch")
    for stage in extract gap_qc windows compare; do
        AKITA_PHASE_CONFIG=$AKITA_FULL_CONFIG
        if [[ "$stage" == compare ]]; then
            AKITA_PHASE_CONFIG="$AKITA_REPO/$AKITA_VERSION/config/batches/$tag.yaml"
        fi
        run_targets "$tag $stage" "$AKITA_TARGETS/${tag}_${stage}.txt"
    done
done
echo "[$(date -Is)] all requested upstream batches completed"
