#!/bin/bash
# The whole test suite on one compute node, one pytest per folder side by side (locus_heatmap: per file, it is slow).
#
#   run_full_pytest.sh submit [--dry-run]   login node: export the commit to $LOGS/<commit>/repo and submit one job on it;
#                                           --dry-run does the same checks, prints the job and writes nothing
#   run_full_pytest.sh run                  compute node: run the tests of that copy (submitted by "submit")
#
# The copy is needed for three reasons. Compute nodes have no git, so the commit is written down beforehand. The cotton
# manifests of this branch name links that are gone, so the copy takes the ones of commit 25a7ca4 (on master). And the
# copy lies below the project folder, where the tests find the conda environments that Snakemake has built.
# The harness runs in the benchmark environment, the workflow in its own, and benchmark_p0 in both. locus_heatmap starts
# whole workflows on a stand-in cluster, so it takes the Snakemake 8.30 of production: the 9.22 of the workflow
# environment has no cluster-generic executor. test_v31_resume.py runs in the workflow environment on its own and names every
# test in v31_resume.log, because one of them, the plan on the real upstream results, may be skipped elsewhere.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
PROJECT=/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff
LOGS=$PROJECT/outputs/v31_pytest_logs
MANIFESTS=25a7ca4326cd354baadf1957365771a75e267faf
CONDA=$PROJECT/.snakemake/conda
SNAP=$CONDA/59271960b794774df1c934b1e7affef8_/bin
BENCH=/share/home/xhhuang24/biosoft/diff_tad_bench/py/bin
BASE=/share/home/xhhuang24/biosoft/miniconda3/bin      # conda, and the Snakemake that production runs

submit() {
  local dry=""
  case "${1:-}" in "") ;; --dry-run) dry=1 ;; *) echo "submit takes --dry-run only" >&2; exit 2 ;; esac
  [ -z "$(git -C "$HERE" status --porcelain)" ] || { echo "uncommitted changes" >&2; exit 2; }
  local commit out name uri; commit=$(git -C "$HERE" rev-parse HEAD); out=$LOGS/${commit:0:7}
  [ ! -e "$out" ] || { echo "$out exists already" >&2; exit 2; }
  local command=(dsub -n v31_pytest -q arm -aa -R "cpu=16,mem=80000MB" -o "$out/job_%J.out" -e "$out/job_%J.err" bash "$out/repo/test/run_full_pytest.sh" run)
  if [ -n "$dry" ]; then
    for name in manifest manifest_mcool; do
      while read -r uri; do [ -e "$uri" ] || { echo "$name.tsv names the missing $uri" >&2; exit 3; }; done \
        < <(git -C "$HERE" show "$MANIFESTS:data/$name.tsv" | awk -F'\t' 'NR > 1 {print $2}')
    done
    printf '%q ' "${command[@]}"; echo; return
  fi
  mkdir -p "$out/repo"
  git -C "$HERE" archive HEAD | tar -x -C "$out/repo"
  printf '{"commit": "%s", "uncommitted_changes": false}\n' "$commit" > "$out/code_provenance.json"
  for name in manifest manifest_mcool; do
    git -C "$HERE" show "$MANIFESTS:data/$name.tsv" > "$out/repo/data/$name.tsv"
    while read -r uri; do [ -e "$uri" ] || { echo "$name.tsv names the missing $uri" >&2; exit 3; }; done \
      < <(awk -F'\t' 'NR > 1 {print $2}' "$out/repo/data/$name.tsv")
  done
  "${command[@]}"
}

run_all() {
  case "$(hostname)" in cli-*) echo "compute nodes only; use submit" >&2; exit 2 ;; esac
  local out; out=$(dirname "$HERE")
  [ -f "$out/code_provenance.json" ] || { echo "not a copy made by submit" >&2; exit 2; }
  cd "$HERE"
  export SNAP_CODE_PROVENANCE=$out/code_provenance.json
  export MELTRON_RSCRIPT=$CONDA/fbf7b996f33d7151d65d8590bc24d1a0_/bin/Rscript CONDA_OFFLINE=true PYTHONDONTWRITEBYTECODE=1
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
  local -A jobs; local name code failed=0 folder
  start() {   # start NAME ENVBIN TESTS [BIN placed before ENVBIN, or ""] [PYTEST OPTIONS instead of -q]
    local options=("${@:5}"); [ $# -gt 4 ] || options=(-q)
    PATH=${4:+$4:}$2:$PATH:$BASE "$2/python" -m pytest "${options[@]}" -p no:cacheprovider -W ignore --basetemp="$TMP_ROOT/$1" "$3" > "$out/$1.log" 2>&1 &
    jobs[$1]=$!
  }
  source "$HERE/scripts/benchmark/job_tmpdir.sh"
  job_tmpdir v31_pytest "$BENCH/python"
  TMP_ROOT=$TMPDIR/tests
  mkdir -p "$TMP_ROOT/production"; ln -s "$BASE/snakemake" "$TMP_ROOT/production/snakemake"
  echo "node $(hostname), git: $(command -v git || echo none), commit $(cut -d'"' -f4 "$SNAP_CODE_PROVENANCE"), temporary files $TMP_ROOT"
  start harness "$BENCH" test/benchmark_harness
  start p0_bench "$BENCH" test/benchmark_p0
  start p0_snap "$SNAP" test/benchmark_p0 "" -q --ignore=test/benchmark_p0/test_v31_resume.py
  start v31_resume "$SNAP" test/benchmark_p0/test_v31_resume.py "" -v -ra
  for name in test/locus_heatmap/test_*.py; do
    start "locus_heatmap.$(basename "$name" .py)" "$SNAP" "$name" "$TMP_ROOT/production"
  done
  for folder in cworld_is is_boundary is_change multiscale tad; do start "$folder" "$SNAP" "test/$folder"; done
  for name in "${!jobs[@]}"; do
    code=0; wait "${jobs[$name]}" || code=$?; [ $code = 0 ] || failed=1
    echo "$name exit $code: $(tail -1 "$out/$name.log")"
  done
  grep -E 'test_the_real_plan_holds_the_57_unfinished_jobs_only.* (PASSED|FAILED|SKIPPED|ERROR)' "$out/v31_resume.log" || true
  exit $failed
}

case "${1:-}" in submit) submit "${@:2}" ;; run) run_all ;; *) sed -n '2,6p' "${BASH_SOURCE[0]}"; exit 2 ;; esac
