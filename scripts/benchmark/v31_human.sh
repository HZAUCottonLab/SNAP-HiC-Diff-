#!/bin/bash
# Gates R and U1 of caller v3.1 on human replicates; see v31_human.py.
#
#   freeze      login node: export the committed code, write its provenance and set up the U1 upstream folder
#   r-submit    login node: submit gate R as one compute job, 48 cores
#   R           the whole of gate R (submitted by r-submit)
#   preflight-submit  login node: submit the ICE preflight of U1, 16 cores
#   preflight   one compute job: writes u1_preflight.json, which sets the chromosomes of U1 (submitted by preflight-submit)
#   u1-chain    login node, after the preflight: submit the upstream jobs of U1 (110M thinning, insulation, windows, Meltron) and gate U1 behind them
#   U1          one compute job: the whole of gate U1 (submitted by u1-chain)
#
# ROOT is a new folder outputs/<name>; ARCHIVE is the v1.1.6 confirmation, which is only read.
# After freeze, always call the copy in $ROOT/code.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
PROJECT=/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff
# A frozen copy finds ROOT from its own place, because a job need not inherit the environment.
if [ -e "$HERE/../../../code_provenance.json" ]; then ROOT=$(cd "$HERE/../../.." && pwd); fi
ROOT=${ROOT:-$PROJECT/outputs/v3_1_human_v1_2_3}
ARCHIVE=${ARCHIVE:-$PROJECT/outputs/confirm_v1_1_6}
EXTERNAL=$(dirname "$(dirname "$ARCHIVE")")/data/benchmark_external/hg38      # as in v31_human.py
MB_PER_CORE=5000      # the arm queue ends a job above 5 GB per core, so a job asks for exactly what its cores allow
GATE_CPUS=48          # up to three cells of TOOL_CPUS = 16 side by side, see v31_human.py
SAMPLES="GM12878_bio3 GM12878_bio5 IMR90_bio1 IMR90_bio2 HFFc6_bio1 HFFc6_bio2 K562_bio1 K562_bio2 HAP1_bio2 HAP1_bio3"

freeze() {
  local repo; repo=$(cd "$HERE/../.." && pwd)
  [ ! -e "$ROOT" ] || { echo "$ROOT exists already" >&2; exit 2; }
  [ -z "$(git -C "$repo" status --porcelain)" ] || { echo "uncommitted changes" >&2; exit 2; }
  mkdir -p "$ROOT"/{code,driver,logs,gate_b_human/logs}
  git -C "$repo" archive HEAD | tar -x -C "$ROOT/code"
  printf '{"commit": "%s", "uncommitted_changes": false}\n' "$(git -C "$repo" rev-parse HEAD)" > "$ROOT/code_provenance.json"
  # The archived drivers find their folder from their own place; only paths, samples and depth change.
  local f; for f in run.sh stage.sh snap.sh snapjob.sh human_thin.py human_is.py band_matrix.py human_rundir.py background.py; do
    cp "$ARCHIVE/driver/$f" "$ROOT/driver/$f"; done
  sed "s#$ARCHIVE#$ROOT#g" "$ARCHIVE/driver/env.sh" > "$ROOT/driver/env.sh"
  ! grep -q "$ARCHIVE" "$ROOT"/driver/* || { echo "a driver still names the archive" >&2; exit 3; }
  grep -qxF "export SNAP_CODE_PROVENANCE=$ROOT/code_provenance.json" "$ROOT/driver/env.sh" || {
    echo "env.sh does not name the commit for nodes without git" >&2; exit 3; }
  # The query pairs join the global-null run of the tuning pairs.
  sed -i 's/"tune": tuning,/"tune": query + tuning,/' "$ROOT/driver/human_rundir.py"
  grep -q '"tune": query + tuning,' "$ROOT/driver/human_rundir.py" || { echo "human_rundir.py was not adapted" >&2; exit 3; }
  # Gate U1 allows more ICE iterations, and its preflight sets the chromosomes.
  local thin=$ROOT/driver/human_thin.py text
  sed -i -e 's/^from human import CHROMS, RESULTS,/from human import CHROMS, MAX_ITERS, RESULTS,/' \
    -e 's/t\.run_balance(iced, 1, work)/t.run_balance(iced, 1, work, max_iters=MAX_ITERS)/' \
    -e 's/record |= {"analysed_chroms": CHROMS,/record |= {"analysed_chroms": CHROMS, "balance_max_iters": MAX_ITERS,/' \
    -e 's/describe the 21 analysed ones/describe the analysed ones/' "$thin"
  for text in 'import CHROMS, MAX_ITERS,' 'work, max_iters=MAX_ITERS)' '"balance_max_iters": MAX_ITERS,' 'describe the analysed ones'; do
    [ "$(grep -cF -- "$text" "$thin")" = 1 ] || { echo "human_thin.py was not adapted: $text" >&2; exit 3; }; done
  sed "s#@EXTERNAL@#$EXTERNAL#" > "$ROOT/driver/human.py" <<'PY'
"""Paths, samples and pairs of gate U1. Written by v31_human.sh freeze; replaces human.py of the archived drivers."""
from pathlib import Path
import sys
OUT = Path(__file__).resolve().parents[1]
CODE, GATE = OUT / "code", OUT / "gate_b_human"
sys.path.insert(0, str(CODE / "scripts"))
from benchmark import v31_human as v31
CHROMS = v31.read_preflight(OUT)["chromosomes"]          # one list for all ten samples; no preflight, no job
TARGET, SEED, MAX_ITERS = v31.TARGETS["U1"], v31.U1_SEED, v31.U1_MAX_ITERS
TUNING, SPLITS, NAME = list(v31.TUNING.values()), v31.QUERIES["U1"], v31.NAMES["U1"]
SAMPLES = [s for pair in (*TUNING, *SPLITS.values()) for s in pair]
RESULTS = GATE / "run/main/results"
def raw(sample):
    line, bio = sample.rsplit("_bio", 1)
    return f"@EXTERNAL@/{v31.FILES[line]}.bio{bio}.mcool::/resolutions/4000"
PY
  # Everything gate U1 reads: Meltron tables of the five pairs and candidate regions of the two null queries.
  mkdir -p "$ROOT/gate_b_human/run/tune"
  local n w; { for n in GM12878_bio3_vs_GM12878_bio5 IMR90_bio1_vs_IMR90_bio2 HFFc6_bio1_vs_HFFc6_bio2 U1_null.K562 U1_null.HAP1; do
      for w in 25 50 75 100 125; do echo "results/window_scales/r4000/w$w/meltron/$n/${n}_meltron_merged.tsv"; done; done
    for n in U1_null.K562 U1_null.HAP1; do echo "results/multiscale/r4000/$n/candidate_union.tsv"; done
  } > "$ROOT/gate_b_human/run/tune/t_u1.txt"
  (cd "$ROOT" && sha256sum driver/* code_provenance.json) > "$ROOT/driver.sha256"
  echo "frozen $(cut -d'"' -f4 "$ROOT/code_provenance.json") in $ROOT"
}

preflight_submit() {
  local RECORD=$ROOT/u1_preflight.job.tsv
  [ -d "$ROOT/driver" ] && [ ! -e "$RECORD" ] && [ ! -e "$ROOT/u1_preflight.json" ] || {
    echo "run freeze first; the preflight is not submitted twice" >&2; exit 2; }
  submit U1_preflight 16 "" "$HERE/v31_human.sh" preflight > /dev/null
}

preflight() {
  compute_only
  source "$ROOT/driver/env.sh"
  PATH=$SNAPENV/bin:$PATH python "$HERE/v31_human.py" preflight U1 --root "$ROOT" --archive "$ARCHIVE" --workers 16
}

compute_only() { case "$(hostname)" in cli-*) echo "compute nodes only; use r-submit, preflight-submit or u1-chain" >&2; exit 2 ;; esac; }

gate() {      # the four steps; each stops the job when it fails
  compute_only
  source "$ROOT/driver/env.sh"
  local step=$ROOT/code/scripts/benchmark/v31_human.py
  local common=("$1" --root "$ROOT" --archive "$ARCHIVE")
  echo "node $(hostname) start $(date)"
  PATH=$SNAPENV/bin:$PATH python "$step" prepare "${common[@]}"
  PATH=$SNAPENV/bin:$PATH python "$step" caller "${common[@]}"
  PATH=$BENCH:$PATH python "$step" cells "${common[@]}"
  PATH=$BENCH:$PATH python "$step" evaluate "${common[@]}" --workers 16
  echo "DONE $(date)"
}

submit() {    # submit NAME CORES DEPENDENCY SCRIPT ARGS...; prints the job id and adds it to $RECORD
  local name=$1 cpu=$2 after=$3 id; shift 3
  id=$(dsub -n "v31_$name" -q arm -aa -R "cpu=$cpu,mem=$((cpu * MB_PER_CORE))MB" ${after:+-D "$after"} -o "$ROOT/logs/${name}_%J.out" -e "$ROOT/logs/${name}_%J.err" bash "$@" | sed -n 's/.*<\([0-9]*\)>.*/\1/p')
  [ -n "$id" ] || { echo "submit failed: $name" >&2; exit 1; }
  printf '%s\t%s\n' "$name" "$id" | tee -a "${RECORD:-$ROOT/chain.tsv}" >&2; echo "$id"
}
ok() { local text=""; for id in "$@"; do text+="${text:+&&}$id=SUCCEEDED"; done; echo "$text"; }

r_submit() {  # has its own record, because u1-chain refuses an existing chain.tsv
  local RECORD=$ROOT/gate_R.job.tsv
  [ -d "$ROOT/driver" ] && [ ! -e "$RECORD" ] && [ ! -e "$ROOT/gate_R" ] || {
    echo "run freeze first; gate R is not submitted twice" >&2; exit 2; }
  submit R_gate $GATE_CPUS "" "$ROOT/code/scripts/benchmark/v31_human.sh" R > /dev/null
}

u1_chain() {
  local D=$ROOT/driver s j thin=() is=()
  [ -d "$D" ] && [ ! -e "$ROOT/chain.tsv" ] || { echo "run freeze first; an existing chain is not submitted twice" >&2; exit 2; }
  # The same import as in every job of the chain: no job is submitted without a valid preflight.
  (source "$D/env.sh"; cd "$D"; "$SNAPENV/bin/python" -c 'import human; print("U1 uses", len(human.CHROMS), "chromosomes:", *human.CHROMS)') >&2 || {
    echo "gate U1 needs a valid u1_preflight.json" >&2; exit 2; }
  j=$(submit U1_rundir 2 "" "$D/run.sh" SNAPENV human_rundir.py main); local rundir=$j
  j=$(submit U1_manifest 2 "$(ok "$rundir")" "$HERE/v31_human.sh" u1-manifest); local manifest=$j
  for s in $SAMPLES; do j=$(submit "U1_thin_$s" 16 "$(ok "$manifest")" "$D/run.sh" SNAPENV human_thin.py "$s" 16); thin+=("$j")
    j=$(submit "U1_is_$s" 48 "$(ok "$j")" "$D/run.sh" CWENV human_is.py "$s" 48); is+=("$j"); done
  local metrics; metrics=$(submit U1_metrics 2 "$(ok "${thin[@]}")" "$D/stage.sh" gate_b_human metrics 16)
  local merged; merged=$(submit U1_is_merge 2 "$(ok "$metrics" "${is[@]}")" "$D/stage.sh" gate_b_human is 8)
  local pool; pool=$(submit U1_background 8 "$(ok "$merged")" "$D/run.sh" SNAPENV background.py human)
  local windows; windows=$(submit U1_meltron 2 "$(ok "$pool")" "$D/snapjob.sh" gate_b_human tune t_u1.txt 8 make)
  submit U1_gate $GATE_CPUS "$(ok "$windows")" "$HERE/v31_human.sh" U1 > /dev/null
}

case "${1:-}" in
  freeze) freeze ;;
  R|U1) gate "$1" ;;
  r-submit) r_submit ;;
  preflight-submit) preflight_submit ;;
  preflight) preflight ;;
  u1-chain) u1_chain ;;
  u1-manifest) export MAXJOBS=2 GATE=gate_b_human; exec bash "$ROOT/driver/snap.sh" main t_manifest.txt ;;
  *) sed -n '2,14p' "${BASH_SOURCE[0]}"; exit 2 ;;
esac
