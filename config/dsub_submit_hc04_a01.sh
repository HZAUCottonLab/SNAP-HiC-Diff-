#!/usr/bin/env bash
# Submit the HC04_A01 300M calibration (scripts/hc04_a01.py) as 182 Donau jobs.
#   --dry-run   print every dsub command with placeholder job ids; writes nothing and needs no scheduler
#   --submit    create the output folder, submit, and list all jobs in logs/dsub/submitted.tsv
#   --probe     submit one small job that tries every program of all stages on a compute node. It has
#               its own folder, OUTDIR_probe_TIME; its log there must end with PROBE PASSED
#   --probe --dry-run   print that one command
# A failed job blocks the jobs that depend on it. Its command can be submitted again as printed.
set -euo pipefail

probe=""
case "$*" in
    --dry-run | --submit) mode="$1" ;;
    --probe) probe=yes mode=--submit ;;
    "--probe --dry-run") probe=yes mode=--dry-run ;;
    *) echo "Usage: $0 --dry-run | --submit | --probe [--dry-run]" >&2; exit 2 ;;
esac
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)"
plan="$root/config/hc04_a01_d300m.yaml"
setting() { awk -v key="$1:" '$1 == key {print $2}' "$plan"; }
cpu() { sed -n "s/^cpu:.*[{ ]$1: \([0-9]*\).*/\1/p" "$plan"; }
out="$(setting outdir)"
[[ -z "$probe" ]] || out="${out}_probe_$(date +%Y%m%d_%H%M%S)"
python="$(setting snaphic)/bin/python"
samples=($(awk -F '\t' 'NR > 1 {print $1}' "$root/$(setting inventory)"))
pairs=($(awk -F '\t' 'NR > 1 {print $1}' "$root/$(setting pairs)"))

# One thread for Python itself: the libraries would otherwise start one per core of the node.
stage_env="env OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_MAX_THREADS=256 OMP_MAX_ACTIVE_LEVELS=1"
# The compute nodes have no git; `prepare` writes the commit to this file.
stage_env+=" SNAP_CODE_PROVENANCE=$out/code_provenance.json"
placeholder=10000000

# submit NAME CPU[,mem=...] DEPENDENCY COMMAND  sets job_id
submit() {
    local name="$1" cpus="$2" dependency="$3" message
    local command=(dsub -n "hc04a01_$name" -q arm -aa -R "cpu=$cpus" -o "$out/logs/dsub/${name}_%J.log")
    [[ -z "$dependency" ]] || command+=(-D "$dependency")
    command+=("$4")
    if [[ "$mode" == --dry-run ]]; then
        printf 'dsub'; printf " '%s'" "${command[@]:1}"; printf '\n'
        job_id=$((++placeholder))
        return
    fi
    message="$("${command[@]}")"
    [[ "$message" =~ \<([0-9]+)\> ]] || { echo "No job id in: $message" >&2; exit 1; }
    job_id="${BASH_REMATCH[1]}"
    printf '%s\t%s\t%s\n' "$job_id" "$name" "$dependency" | tee -a "$out/logs/dsub/submitted.tsv"
}
# stage NAME CPU DEPENDENCY ARGUMENTS...  submits one stage of scripts/hc04_a01.py
stage() { submit "$1" "$2" "$3" "$stage_env $python -B $out/code/scripts/hc04_a01.py ${*:4}"; }
all_succeeded() { local list; list="$(printf '&&%s=SUCCEEDED' "$@")"; echo "${list:2}"; }

# barriers PREFIX  replaces ids by one empty job per 8 of them, because dsub limits the length of -D
barriers() {
    local members=("${ids[@]}") first
    ids=()
    for ((first = 0; first < ${#members[@]}; first += 8)); do
        submit "$1_bar_$((first / 8 + 1))" 1 "$(all_succeeded "${members[@]:first:8}")" true
        ids+=("$job_id")
    done
}

if [[ "$mode" == --submit ]]; then
    command -v dsub > /dev/null || { echo "dsub is not on PATH" >&2; exit 1; }
    "$python" -B "$root/scripts/hc04_a01.py" "prepare${probe:+-probe}" --output-dir "$out"
fi

if [[ -n "$probe" ]]; then
    stage probe 1 "" probe --output-dir "$out"
    exit
fi

# Stage A: thin and balance, then one gate for all replicates.
ids=()
for sample in "${samples[@]}"; do stage "A_$sample" "$(cpu thin)" "" thin "$sample"; ids+=("$job_id"); done
barriers A
stage A_audit "$(cpu audit)" "$(all_succeeded "${ids[@]}")" audit
gate="$(all_succeeded "$job_id")"

# Stage B: window metrics per pair; insulation per replicate, which is single-threaded and slow.
ids=()
for sample in "${samples[@]}"; do stage "B_IS_$sample" "$(cpu is)" "$gate" is "$sample"; ids+=("$job_id"); done
# A pair job asks for its memory by name, 5 GB per CPU as the queue gives: with 4 CPUs about 15.4 of 20 GB are used.
pair_cpus="$(cpu pair)"
pair_resources="$pair_cpus,mem=$((pair_cpus * 5000))MB"
for pair in "${pairs[@]}"; do stage "B_$pair" "$pair_resources" "$gate" pair "$pair"; ids+=("$job_id"); done

# Stage C: pool, KNN, Meltron, candidate union and summary.
barriers B
stage C_final "$(cpu final)" "$(all_succeeded "${ids[@]}")" final
