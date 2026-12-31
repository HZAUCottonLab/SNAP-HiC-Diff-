#!/bin/bash
# Gate U2 of caller v3.1 on mouse replicates (chr2); see v31_u2_mouse.py.
#
#   freeze      login node: export the committed code, write its provenance and set up one folder per arm
#   dry-submit  login node: submit the dry run of the frozen copy as one job of 4 cores
#   dry-run     compute node: check files, depths, tables and contract and print the plan; reads no matrix (submitted by dry-submit)
#   chain       login node: submit the jobs of both arms. The two chains share no dependency
#   manifest ARM, gate ARM, aux-gate, guard NAME COMMAND..., status      the jobs themselves (submitted by chain)
#
# ROOT is a new folder outputs/<name>; ARCHIVE is the v1.1.6 confirmation, which is only read.
# After freeze, always call the copy in $ROOT/code.
# primary_deep stops at its first failure. aux_lowdepth runs every step under "guard", which writes a failure
# down and ends with success, so the last job can always write gate_U2/aux_status.json.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SELF=$HERE/v31_u2_mouse.sh STEP=$HERE/v31_u2_mouse.py
PROJECT=/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff
# A frozen copy finds ROOT from its own place, because a job need not inherit the environment.
if [ -e "$HERE/../../../code_provenance.json" ]; then ROOT=$(cd "$HERE/../../.." && pwd); fi
ROOT=${ROOT:-$PROJECT/outputs/v3_1_u2_mouse_v1_2_1}
ARCHIVE=${ARCHIVE:-$PROJECT/outputs/confirm_v1_1_6}
AUX=aux_lowdepth
MB_PER_CORE=5000      # the arm queue ends a job above 5 GB per core, so a job asks for exactly what its cores allow
GATE_CPUS=48          # four cells of TOOL_CPUS = 12 side by side, see v31_u2_mouse.py
SHARED="G1E-ER4_earlyG1_bio1 G1E-ER4_earlyG1_bio2 G1E-ER4_midG1_bio1 G1E-ER4_midG1_bio2 G1E-ER4_lateG1_bio1 G1E-ER4_lateG1_bio2 mESC_CTCF_UT_bio1 mESC_CTCF_UT_bio2"

samples() { case "$1" in primary_deep) echo "$SHARED mESC_CTCF_auxin2d_bio1" ;; "$AUX") echo "$SHARED mESC_CTCF_auxin2d_bio2" ;; esac; }
query() { case "$1" in primary_deep) echo "call_rep1 null" ;; "$AUX") echo "call_rep2 null_lowdepth" ;; esac; }

freeze_arm() {
  local A=$ROOT/$1 f n w names=""
  mkdir -p "$A"/{driver,logs,gate_b_human/logs,gate_b_human/run/tune}
  ln -s ../code "$A/code"
  cp "$ROOT/code_provenance.json" "$A/code_provenance.json"
  # The archived drivers find their folder from their own place; only paths, genome, samples and depth change.
  for f in run.sh stage.sh snap.sh snapjob.sh human_is.py band_matrix.py human_rundir.py background.py; do
    cp "$ARCHIVE/driver/$f" "$A/driver/$f"; done
  sed "s#$ARCHIVE#$A#g" "$ARCHIVE/driver/env.sh" > "$A/driver/env.sh"
  ! grep -q "$ARCHIVE" "$A"/driver/* || { echo "a driver still names the archive" >&2; exit 3; }
  grep -qxF "export SNAP_CODE_PROVENANCE=$A/code_provenance.json" "$A/driver/env.sh" || {
    echo "env.sh does not name the commit for nodes without git" >&2; exit 3; }
  # The query pairs join the global-null run of the tuning pairs.
  sed -i -e 's/"tune": tuning,/"tune": query + tuning,/' -e 's/hg38/mm10/' "$A/driver/human_rundir.py"
  grep -q '"tune": query + tuning,' "$A/driver/human_rundir.py" && grep -q 'mm10' "$A/driver/human_rundir.py" || {
    echo "human_rundir.py was not adapted" >&2; exit 3; }
  cat > "$A/driver/human.py" <<'PY'
"""Paths, samples and pairs of one arm of gate U2. Written by v31_u2_mouse.sh freeze; the archived drivers import it by this name."""
from pathlib import Path
import sys
OUT = Path(__file__).resolve().parents[1]
CODE, GATE = OUT / "code", OUT / "gate_b_human"
sys.path.insert(0, str(CODE / "scripts"))
from benchmark import v31_u2_mouse as u2
PLAN = u2.ARMS[OUT.name]
CHROMS, TARGET, SEED = u2.CHROMS, PLAN.target, u2.SEED
TUNING, SPLITS, NAME, SAMPLES = list(u2.TUNING.values()), PLAN.queries, u2.NAME, PLAN.samples
RESULTS = GATE / "run/main/results"
raw = u2.raw
PY
  for f in earlyG1 midG1 lateG1; do names+=" G1E-ER4_${f}_bio1_vs_G1E-ER4_${f}_bio2"; done
  { for n in $names $(query "$1" | sed 's/[^ ]*/mESC_CTCF_UT_vs_auxin2d.&/g'); do
      for w in 25 50 75 100 125; do echo "results/window_scales/r4000/w$w/meltron/$n/${n}_meltron_merged.tsv"; done; done
    for n in $(query "$1" | sed 's/[^ ]*/mESC_CTCF_UT_vs_auxin2d.&/g'); do
      echo "results/multiscale/r4000/$n/candidate_union.tsv"
      echo "results/multiscale/r4000/$n/is_change/${n}_is_change_loci.tsv"; done      # the calls of caller v2
  } > "$A/gate_b_human/run/tune/t_u2.txt"
}

freeze() {
  local repo arm; repo=$(cd "$HERE/../.." && pwd)
  [ ! -e "$ROOT" ] || { echo "$ROOT exists already" >&2; exit 2; }
  [ -z "$(git -C "$repo" status --porcelain)" ] || { echo "uncommitted changes" >&2; exit 2; }
  mkdir -p "$ROOT"/{code,logs}
  git -C "$repo" archive HEAD | tar -x -C "$ROOT/code"
  printf '{"commit": "%s", "uncommitted_changes": false}\n' "$(git -C "$repo" rev-parse HEAD)" > "$ROOT/code_provenance.json"
  for arm in primary_deep "$AUX"; do freeze_arm "$arm"; done
  (cd "$ROOT" && sha256sum ./*/driver/* ./*/gate_b_human/run/tune/t_u2.txt code_provenance.json) > "$ROOT/driver.sha256"
  echo "frozen $(cut -d'"' -f4 "$ROOT/code_provenance.json") in $ROOT"
}

compute_only() { case "$(hostname)" in cli-*) echo "compute nodes only; use chain" >&2; exit 2 ;; esac; }

steps() {     # steps ARM [RUNNER...]: the four steps of the gate; RUNNER gets the name of the step and its command
  local arm=$1 step bin; shift
  for step in prepare caller cells evaluate; do
    bin=$SNAPENV/bin; case $step in cells|evaluate) bin=$BENCH ;; esac
    PATH=$bin:$PATH ${1:+"$@" "$step"} "$bin/python" "$STEP" "$step" "$arm" --root "$ROOT"
  done
}

guard() {     # guard NAME COMMAND...
  local name=$1; shift
  "$SNAPENV/bin/python" "$STEP" guard "$AUX" "$name" --root "$ROOT" -- "$@"
}

submit() {    # submit NAME CORES DEPENDENCY SCRIPT ARGS...; prints the job id and adds it to chain.tsv
  local name=$1 cpu=$2 after=$3 id; shift 3
  id=$(dsub -n "v31_U2_$name" -q arm -aa -R "cpu=$cpu,mem=$((cpu * MB_PER_CORE))MB" ${after:+-D "$after"} -o "$ROOT/logs/${name}_%J.out" -e "$ROOT/logs/${name}_%J.err" bash "$@" | sed -n 's/.*<\([0-9]*\)>.*/\1/p')
  [ -n "$id" ] || { echo "submit failed: $name" >&2; exit 1; }
  printf '%s\t%s\n' "$name" "$id" | tee -a "$ROOT/chain.tsv" >&2; echo "$id"
}
after() { local state=$1 text="" id; shift; for id in "$@"; do text+="${text:+&&}$id=$state"; done; echo "$text"; }

chain_arm() { # chain_arm ARM PREFIX STATE: with STATE=ENDED every command runs under guard
  local arm=$1 p=$2 state=$3 s j last thin=() is=() D=$ROOT/$1/driver
  job() {     # job NAME CORES DEPENDENCY COMMAND...
    local name=$1 cpu=$2 dep=$3; shift 3
    if [ "$state" = ENDED ]; then submit "${p}_$name" "$cpu" "$dep" "$SELF" guard "$name" bash "$@"
    else submit "${p}_$name" "$cpu" "$dep" "$@"; fi
  }
  last=$(job rundir 2 "" "$D/run.sh" SNAPENV human_rundir.py main)
  last=$(job manifest 2 "$(after $state "$last")" "$SELF" manifest "$arm")
  for s in $(samples "$arm"); do
    j=$(job "thin_$s" 8 "$(after $state "$last")" "$D/run.sh" SNAPENV "$STEP" thin "$arm" "$s" --root "$ROOT"); thin+=("$j")
    j=$(job "is_$s" 10 "$(after $state "$j")" "$D/run.sh" CWENV human_is.py "$s" 10); is+=("$j"); done
  last=$(job metrics 2 "$(after $state "${thin[@]}")" "$D/stage.sh" gate_b_human metrics 16)
  last=$(job is_merge 2 "$(after $state "$last" "${is[@]}")" "$D/stage.sh" gate_b_human is 8)
  last=$(job background 8 "$(after $state "$last")" "$D/run.sh" SNAPENV background.py human)
  last=$(job meltron 2 "$(after $state "$last")" "$D/snapjob.sh" gate_b_human tune t_u2.txt 8 make)
  if [ "$state" = ENDED ]; then
    last=$(submit "${p}_gate" $GATE_CPUS "$(after $state "$last")" "$SELF" aux-gate)
    submit "${p}_status" 1 "$(after $state "$last")" "$SELF" status > /dev/null
  else submit "${p}_gate" $GATE_CPUS "$(after $state "$last")" "$SELF" gate "$arm" > /dev/null; fi
}

chain() {
  [ -d "$ROOT/primary_deep/driver" ] && [ ! -e "$ROOT/chain.tsv" ] || {
    echo "run freeze first; an existing chain is not submitted twice" >&2; exit 2; }
  chain_arm primary_deep P SUCCEEDED
  chain_arm "$AUX" A ENDED
}

case "${1:-}" in
  dry-submit)
    [ -d "$ROOT/logs" ] || { echo "run freeze first" >&2; exit 2; }
    dsub -n v31_U2_dry_run -q arm -aa -R "cpu=4,mem=$((4 * MB_PER_CORE))MB" -o "$ROOT/logs/dry_run_%J.out" -e "$ROOT/logs/dry_run_%J.err" bash "$SELF" dry-run ;;
  dry-run) compute_only; source "$ARCHIVE/driver/env.sh"; exec "$SNAPENV/bin/python" "$STEP" --dry-run --root "$ROOT" ;;
  freeze) freeze ;;
  chain) chain ;;
  manifest) compute_only; export MAXJOBS=2 GATE=gate_b_human; exec bash "$ROOT/$2/driver/snap.sh" main t_manifest.txt ;;
  gate) compute_only; source "$ROOT/$2/driver/env.sh"; echo "node $(hostname) start $(date)"; steps "$2"; echo "DONE $(date)" ;;
  aux-gate) compute_only; source "$ROOT/$AUX/driver/env.sh"; steps "$AUX" guard ;;
  guard) compute_only; source "$ROOT/$AUX/driver/env.sh"; shift; guard "$@" ;;
  status) source "$ROOT/$AUX/driver/env.sh"; "$SNAPENV/bin/python" "$STEP" status "$AUX" --root "$ROOT" ;;
  *) sed -n '2,15p' "${BASH_SOURCE[0]}"; exit 2 ;;
esac
