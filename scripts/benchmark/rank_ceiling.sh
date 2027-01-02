#!/bin/bash
# Stage 0 of the ranking plan; see rank_ceiling.py and docs/benchmark/rank_stage0.md. This driver never submits a job.
#
#   freeze COMMIT [--dry-run]   login node: export the approved commit (40 characters, equal to HEAD) with a SHA-256 manifest
#   verify                      check a frozen copy against its manifest
#   job NAME [ARGS...]          compute node: verify, run the tests, then rank_ceiling.py --out $ROOT/NAME ARGS
#
# ROOT is outputs/rank_stage0_v1_<first 12 characters of the commit>; a frozen copy finds it from its own place.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
OUTPUTS=/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/outputs
OWN=${HERE%/code/scripts/benchmark}
if [ "$OWN" != "$HERE" ] && [ -f "$OWN/code_provenance.json" ]; then ROOT=$OWN
elif [ "${1:-}" = freeze ]; then ROOT=${ROOT:-$OUTPUTS/rank_stage0_v1_$(printf %.12s "${2:-}")}
else ROOT=$HERE; fi
ROOT=$(realpath -m "$ROOT")
BENCH=/share/home/xhhuang24/biosoft/diff_tad_bench/py/bin
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

case "/$ROOT/" in */confirm_v1_1_6/*|*/v3_1_human*/*|*/v3_1_u2_mouse*/*|*/v3_2_dev_*/*|*/multitool_comparison_v1/*)
  echo "ERROR[SEALED] $ROOT lies inside a sealed folder" >&2; exit 2 ;; esac

freeze() {
  local repo commit=${1:-}; repo=$(cd "$HERE/../.." && pwd)
  [[ $commit =~ ^[0-9a-f]{40}$ ]] || { echo "freeze needs the approved commit, 40 characters" >&2; exit 2; }
  case "${2:-}" in ""|--dry-run) ;; *) echo "freeze takes --dry-run only" >&2; exit 2 ;; esac
  [ ! -e "$ROOT" ] || { echo "$ROOT exists already" >&2; exit 2; }
  [ -z "$(git -C "$repo" status --porcelain)" ] || { echo "uncommitted changes" >&2; exit 2; }
  [ "$(git -C "$repo" rev-parse HEAD)" = "$commit" ] || { echo "HEAD is not $commit" >&2; exit 2; }
  if [ "${2:-}" = --dry-run ]; then echo "would freeze $commit in $ROOT"; return; fi
  mkdir -p "$ROOT"/{code,logs}
  git -C "$repo" archive "$commit" | tar -x -C "$ROOT/code"
  (cd "$ROOT/code" && find . -type f -print0 | LC_ALL=C sort -z | xargs -0 sha256sum) > "$ROOT/code.sha256"
  printf '{"commit": "%s", "uncommitted_changes": false, "manifest_sha256": "%s"}\n' \
    "$commit" "$(sha256sum < "$ROOT/code.sha256" | cut -d' ' -f1)" > "$ROOT/code_provenance.json"
  echo "frozen $commit in $ROOT"
}

verify() {
  local recorded; recorded=$(sed -n 's/.*"manifest_sha256": "\([0-9a-f]*\)".*/\1/p' "$ROOT/code_provenance.json")
  [ -n "$recorded" ] && [ "$recorded" = "$(sha256sum < "$ROOT/code.sha256" | cut -d' ' -f1)" ] \
    || { echo "ERROR[FROZEN] the manifest changed" >&2; return 3; }
  (cd "$ROOT/code" && sha256sum --quiet --strict -c "$ROOT/code.sha256") \
    || { echo "ERROR[FROZEN] a file changed" >&2; return 3; }
  [ "$(find "$ROOT/code" ! -type d | wc -l)" = "$(wc -l < "$ROOT/code.sha256")" ] \
    && [ -z "$(find "$ROOT/code" ! -type d ! -type f)" ] \
    || { echo "ERROR[FROZEN] a file or link was added" >&2; return 3; }
}

job() {
  local name=${1:?NAME of the new output folder}; shift
  case "$(hostname)" in cli-*) echo "compute nodes only" >&2; exit 2 ;; esac
  case "$name" in */*|.*|code|logs) echo "NAME must be a new folder name" >&2; exit 2 ;; esac
  [ "$HERE" = "$ROOT/code/scripts/benchmark" ] || { echo "run the frozen copy in $ROOT/code" >&2; exit 2; }
  [ ! -e "$ROOT/$name" ] || { echo "$ROOT/$name exists already" >&2; exit 2; }
  verify
  source "$HERE/job_tmpdir.sh"
  job_tmpdir rank_stage0
  export PATH=$BENCH:$PATH SNAP_CODE_PROVENANCE=$ROOT/code_provenance.json
  echo "node $(hostname) start $(date)"
  cd "$ROOT/code"
  PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python -m pytest -q -x -p no:cacheprovider --basetemp "$TMPDIR/pytest" \
    test/benchmark_harness/test_rank_ceiling.py
  python scripts/benchmark/rank_ceiling.py --out "$ROOT/$name" "$@"
  times
  echo "DONE $(date)"
}

case "${1:-}" in
  freeze) freeze "${@:2}" ;;
  verify) verify ;;
  job) job "${@:2}" ;;
  *) sed -n '2,8p' "${BASH_SOURCE[0]}"; exit 2 ;;
esac
