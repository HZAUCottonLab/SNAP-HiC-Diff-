#!/bin/bash
# Development runs M4-M6 of caller v3.2 on gates R, U1 and U2 (chr2), judged beside the archived M0-M3; see v32_dev.py.
#
#   plan                login node: check that all archived inputs exist and print every command; nothing is written
#   freeze [--dry-run]  login node: export the committed code to $ROOT/code and write its provenance
#   submit [--dry-run]  login node: one 16-core job per gate; the three are independent. --dry-run only prints them
#   job GATE            compute node: caller, cells, evaluate (submitted by submit)
#
# Contract v1.5.0. Only exposed data: gates C1 and C2 are not known to this driver. Archived outputs are only read. Every step
# first checks the reused run v3_2_dev_v1_3_0 against its hashes and stops with ERROR[ARCHIVE] on any difference.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT=/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff
OWN=${HERE%/code/scripts/benchmark}          # a frozen copy finds ROOT from its own place
if [ "${1:-}" != freeze ] && [ -z "${ROOT:-}" ] && [ "$OWN" != "$HERE" ] && [ -f "$OWN/code_provenance.json" ]; then ROOT=$OWN; fi
ROOT=$(realpath -m "${ROOT:-$PROJECT/outputs/v3_2_dev_v1_5_0}")
CONDA=$PROJECT/.snakemake/conda
SNAPENV=$CONDA/59271960b794774df1c934b1e7affef8_/bin
BENCH=/share/home/xhhuang24/biosoft/diff_tad_bench/py/bin
CPUS=16 MB_PER_CORE=5000 GATES="R U1 U2"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_MAX_THREADS=256

case "/$ROOT/" in */confirm_v1_1_6/*|*/v3_1_human*/*|*/v3_1_u2_mouse*/*|*/v3_2_dev_v1_3_0/*)
  echo "ERROR[SEALED] $ROOT lies inside a sealed folder" >&2; exit 2 ;; esac

plan() { local gate; for gate in $GATES; do "$SNAPENV/python" "$HERE/v32_dev.py" plan "$gate" --root "$ROOT"; done; }

freeze() {
  local repo changes; repo=$(cd "$HERE/../.." && pwd)
  case "${1:-}" in ""|--dry-run) ;; *) echo "freeze takes --dry-run only" >&2; exit 2 ;; esac
  [ ! -e "$ROOT" ] || { echo "$ROOT exists already" >&2; exit 2; }
  changes=$(git -C "$repo" status --porcelain)
  [ -z "$changes" ] || { echo "uncommitted changes" >&2; exit 2; }
  if [ "${1:-}" = --dry-run ]; then echo "would freeze $(git -C "$repo" rev-parse HEAD) in $ROOT"; return; fi
  mkdir -p "$ROOT"/{code,logs}
  git -C "$repo" archive HEAD | tar -x -C "$ROOT/code"
  printf '{"commit": "%s", "uncommitted_changes": false}\n' "$(git -C "$repo" rev-parse HEAD)" > "$ROOT/code_provenance.json"
  echo "frozen $(cut -d'"' -f4 "$ROOT/code_provenance.json") in $ROOT"
}

submit() {
  local dry="" gate id
  case "${1:-}" in "") ;; --dry-run) dry=1 ;; *) echo "submit takes --dry-run only" >&2; exit 2 ;; esac
  if [ -z "$dry" ]; then
    [ "$HERE" = "$ROOT/code/scripts/benchmark" ] && [ -f "$ROOT/code_provenance.json" ] || {
      echo "run freeze first, then the copy in \$ROOT/code" >&2; exit 2; }
    [ ! -e "$ROOT/jobs.tsv" ] || { echo "$ROOT/jobs.tsv exists: the jobs are not submitted twice" >&2; exit 2; }
    plan > "$ROOT/logs/plan.txt"            # no job without all inputs
  fi
  for gate in $GATES; do
    local command=(dsub -n "v32_dev_$gate" -q arm -aa -R "cpu=$CPUS,mem=$((CPUS * MB_PER_CORE))MB"
      -o "$ROOT/logs/${gate}_%J.out" -e "$ROOT/logs/${gate}_%J.err" bash "$ROOT/code/scripts/benchmark/v32_dev.sh" job "$gate")
    if [ -n "$dry" ]; then printf '%q ' "${command[@]}"; echo; continue; fi
    id=$("${command[@]}" | sed -n 's/.*<\([0-9]*\)>.*/\1/p')
    [ -n "$id" ] || { echo "submit failed: $gate" >&2; exit 1; }
    printf '%s\t%s\n' "$gate" "$id" | tee -a "$ROOT/jobs.tsv"
  done
}

job() {
  case "$(hostname)" in cli-*) echo "compute nodes only; use submit" >&2; exit 2 ;; esac
  case " $GATES " in *" ${1:-} "*) ;; *) echo "GATE is one of $GATES" >&2; exit 2 ;; esac
  source "$HERE/job_tmpdir.sh"
  job_tmpdir "v32_dev_$1" "$BENCH/python"
  export SNAP_CODE_PROVENANCE=$ROOT/code_provenance.json
  echo "node $(hostname) start $(date) TMPDIR $TMPDIR"
  PATH=$SNAPENV:$PATH python "$HERE/v32_dev.py" caller "$1" --root "$ROOT"
  PATH=$BENCH:$PATH python "$HERE/v32_dev.py" cells "$1" --root "$ROOT"
  PATH=$BENCH:$PATH python "$HERE/v32_dev.py" evaluate "$1" --root "$ROOT"
  echo "DONE $(date)"
}

case "${1:-}" in
  plan) plan ;;
  freeze) freeze "${@:2}" ;;
  submit) submit "${@:2}" ;;
  job) job "${2:-}" ;;
  *) sed -n '2,8p' "${BASH_SOURCE[0]}"; exit 2 ;;
esac
