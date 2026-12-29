#!/usr/bin/env bash
# Submit the HC04_A01 300M calibration (scripts/hc04_a01.py) as 162 Donau jobs.
#   --dry-run   print every dsub command; writes nothing and needs no scheduler
#   --submit    create the output folder and submit
# A failed job blocks the jobs that depend on it. Its command can be submitted again as printed.
set -euo pipefail

mode="${1:-}"
[[ $# -eq 1 && ( "$mode" == --dry-run || "$mode" == --submit ) ]] || {
    echo "Usage: $0 --dry-run | --submit" >&2; exit 2; }
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)"
plan="$root/config/hc04_a01_d300m.yaml"
setting() { awk -v key="$1:" '$1 == key {print $2}' "$plan"; }
cpu() { sed -n "s/^cpu:.*[{ ]$1: \([0-9]*\).*/\1/p" "$plan"; }
out="$(setting outdir)"
python="$(setting snaphic)/bin/python"
samples=($(awk -F '\t' 'NR > 1 {print $1}' "$root/$(setting inventory)"))
pairs=($(awk -F '\t' 'NR > 1 {print $1}' "$root/$(setting pairs)"))

# submit NAME CPU DEPENDENCY ARGUMENTS...  sets job_id
submit() {
    local name="$1" cpus="$2" dependency="$3" message
    shift 3
    local command=(dsub -n "hc04a01_$name" -q arm -aa -R "cpu=$cpus" -o "$out/logs/dsub/${name}_%J.log")
    [[ -z "$dependency" ]] || command+=(-D "$dependency")
    command+=("$python -B $out/code/scripts/hc04_a01.py $*")
    if [[ "$mode" == --dry-run ]]; then
        printf 'dsub'; printf " '%s'" "${command[@]:1}"; printf '\n'
        job_id="ID_$name"
        return
    fi
    message="$("${command[@]}")"
    [[ "$message" =~ \<([0-9]+)\> ]] || { echo "No job id in: $message" >&2; exit 1; }
    job_id="${BASH_REMATCH[1]}"
    printf '%s\t%s\t%s\n' "$job_id" "$name" "$dependency" | tee -a "$out/logs/dsub/submitted.tsv"
}
all_succeeded() { local list; list="$(printf '&&%s=SUCCEEDED' "$@")"; echo "${list:2}"; }

if [[ "$mode" == --submit ]]; then
    command -v dsub > /dev/null || { echo "dsub is not on PATH" >&2; exit 1; }
    "$python" -B "$root/scripts/hc04_a01.py" prepare
fi

# Stage A: thin and balance, then one gate for all replicates.
ids=()
for sample in "${samples[@]}"; do submit "A_$sample" "$(cpu thin)" "" thin "$sample"; ids+=("$job_id"); done
submit A_audit "$(cpu audit)" "$(all_succeeded "${ids[@]}")" audit
gate="$(all_succeeded "$job_id")"

# Stage B: window metrics per pair; insulation per replicate, which is single-threaded and slow.
ids=()
for sample in "${samples[@]}"; do submit "B_IS_$sample" "$(cpu is)" "$gate" is "$sample"; ids+=("$job_id"); done
for pair in "${pairs[@]}"; do submit "B_$pair" "$(cpu pair)" "$gate" pair "$pair"; ids+=("$job_id"); done

# Stage C: pool, KNN, Meltron, candidate union and summary.
submit C_final "$(cpu final)" "$(all_succeeded "${ids[@]}")" final
