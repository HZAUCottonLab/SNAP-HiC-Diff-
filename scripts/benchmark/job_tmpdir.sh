# Source this on a compute node before CHESS or hictkpy:  job_tmpdir NAME [PYTHON that must import hictkpy]
#
# Donau may hand over a TMPDIR that does not exist on the node; hictk then fails after minutes, or never says why.
# The folder is new, belongs to this job alone, and is removed when the calling shell ends.
job_tmpdir() {
  local base=${SNAP_TMP_BASE:-/tmp}
  TMPDIR=$base/${1:?name}.${BATCH_JOB_ID:-nojob}.$$
  export TMPDIR
  mkdir -p "$TMPDIR" && : > "$TMPDIR/.probe" && rm "$TMPDIR/.probe" \
    || { echo "ERROR[TMPDIR] $TMPDIR cannot be written" >&2; return 3; }
  trap 'rm -rf -- "$TMPDIR"' EXIT
  [ -z "${2:-}" ] || "$2" -c 'import hictkpy' \
    || { echo "ERROR[HICTKPY] $2 cannot import hictkpy" >&2; return 3; }
}
