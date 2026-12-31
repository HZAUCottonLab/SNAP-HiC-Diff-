#!/usr/bin/env bash
# Submit the window background from several species (scripts/multispecies_background.py).
#   --dry-run RUN   print every dsub command with placeholder job ids and the worst-case core-hours; writes nothing
#   --test [PART..] create the folder of the run sample_test; submit the unit tests with a synthetic genome, the
#                   comparisons with drop10_h1410 and of the backends, and one real replicate; at most 2 core-hours.
#                   PART is one of unit, synthetic, cotton_only, backends and sample; without it all of them
#   --submit RUN    after the review: create the output folder and submit one job per replicate, one per pair,
#                   and the jobs final and report
# Every job has a hard time limit (dsub -T, seconds). A job starts only when the jobs it needs have succeeded.
set -euo pipefail

root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)"
python="$(awk '$1 == "snaphic:" {print $2}' "$root/config/hc04_a01_d300m.yaml")/bin/python"
mode="${1:-}" run="${2:-}"
case "$mode $#" in
    "--dry-run 2" | "--submit 2") ;;
    "--test "*) run=sample_test parts=" ${*:2} " ;;
    "--on-node 2")      # part of the tests, run from the clone in the output folder
        export PYTHONDONTWRITEBYTECODE=1
        cd "$root"
        pytest() {      # NAME SELECTION FILES...
            MULTISPECIES_SLOW=1 "$python" -B -m pytest -q -p no:cacheprovider --basetemp "$TMPDIR/pytest_$1" \
                --durations 8 -k "$2" "${@:3}"
        }
        new=test/benchmark_p0/test_multispecies_background.py
        [[ "$2" == unit ]] || { pytest "$2" "$2" "$new"; exit; }
        other=0
        pytest existing "not test_submission_chains_the_stages and not test_submitted_probe_command_runs_here and not live_git" \
            test/benchmark_p0/test_{hc04_a01,hc04_a01_rerun,depth_support}.py > "$root/../logs/existing_tests.log" 2>&1 &
        pytest unit "not cotton_only and not backends and not synthetic" "$new" || other=$?
        wait $! || other=$?
        tail -n 25 "$root/../logs/existing_tests.log"
        exit "$other" ;;
    *) echo "Usage: $0 --dry-run RUN | --test [PART...] | --submit RUN" >&2; exit 2 ;;
esac

# CPU and time limit of each kind of job. Limits hold for up to 150 Mb per pair; see docs/multispecies_background.md.
declare -A cpu=([sample]=4 [pair]=4 [final]=8 [report]=8) limit=([sample]=1800 [pair]=1200 [final]=2400 [report]=1200)

out="$(awk -v run="  $run:" 'index($0, run) == 1 {found = 1} found && $1 == "outdir:" {print $2; exit}' \
    "$root/config/multispecies_background.yaml")"
[[ -n "$out" ]] || { echo "unknown run: $run" >&2; exit 2; }
placeholder=10000000 core_seconds=0
# submit NAME CPU SECONDS DEPENDENCY COMMAND...  sets job_id
submit() {
    local message command=(dsub -n "msbg_$1" -q arm -aa -R "cpu=$2" -T "$3" -o "$out/logs/dsub/${1}_%J.log")
    [[ -z "$4" ]] || command+=(-D "$4")
    # dsub -aa passes the environment on; the temporary directory of the login node may not exist on the node.
    command+=("env -u PYTHONPATH -u PYTHONHOME TMPDIR=$out/tmp SNAP_CODE_PROVENANCE=$out/code_provenance.json \
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_MAX_THREADS=256 OMP_MAX_ACTIVE_LEVELS=1 ${*:5}")
    core_seconds=$((core_seconds + $2 * $3))
    if [[ "$mode" == --dry-run ]]; then
        printf 'dsub'; printf " '%s'" "${command[@]:1}"; printf '\n'
        job_id=$((++placeholder))
        return
    fi
    message="$("${command[@]}")"
    [[ "$message" =~ \<([0-9]+)\> ]] || { echo "No job id in: $message" >&2; exit 1; }
    job_id="${BASH_REMATCH[1]}"
    printf '%s\t%s\t%s\n' "$job_id" "$1" "$4" | tee -a "$out/logs/dsub/submitted.tsv"
}
stage() { echo "$python -B $out/code/scripts/multispecies_background.py $1 $run ${2:-}"; }

jobs=""
[[ "$mode" == --test ]] || jobs="$("$python" -B "$root/scripts/multispecies_background.py" jobs "$run")"
if [[ "$mode" != --dry-run ]]; then
    command -v dsub > /dev/null || { echo "dsub is not on PATH" >&2; exit 1; }
    # Further parts of the test may go into the folder of the first ones, if it holds the code of this commit.
    if [[ "$mode" == --test && -d "$out/logs/dsub" && -z "$(git -C "$root" status --porcelain)" &&
        "$(git -C "$out/code" rev-parse HEAD)" == "$(git -C "$root" rev-parse HEAD)" ]]; then
        echo "[INFO] using $out"
    else
        "$python" -B "$root/scripts/multispecies_background.py" prepare "$run"
    fi
fi
if [[ "$mode" == --test ]]; then
    script="$out/code/config/dsub_submit_multispecies_background.sh"
    for part in unit:360 synthetic:480 cotton_only:330 backends:330 sample:300; do
        name="${part%:*}" command="bash $script --on-node ${part%:*}"
        [[ "$parts" == "  " || "$parts" == *" $name "* ]] || continue
        [[ "$name" != sample ]] || command="$(stage sample HFFc6_bio1)"
        submit "test_$name" 4 "${part#*:}" "" "$command"
    done
    exit
fi
declare -A sample_job=()
needed=""
while IFS=$'\t' read -r kind name a b; do
    if [[ "$kind" == sample ]]; then
        submit "sample_$name" "${cpu[sample]}" "${limit[sample]}" "" "$(stage sample "$name")"
        sample_job[$name]=$job_id
    elif [[ "$kind" == pair ]]; then
        submit "pair_$name" "${cpu[pair]}" "${limit[pair]}" \
            "${sample_job[$a]}=SUCCEEDED&&${sample_job[$b]}=SUCCEEDED" "$(stage pair "$name")"
        needed+="$job_id=SUCCEEDED&&"
    fi
done <<< "$jobs"
submit final "${cpu[final]}" "${limit[final]}" "${needed%&&}" "$(stage final)"
submit report "${cpu[report]}" "${limit[report]}" "$job_id=SUCCEEDED" "$(stage report)"
if [[ "$mode" == --dry-run ]]; then
    awk -v s="$core_seconds" 'BEGIN {printf "# at most %.2f allocated core-hours\n", s / 3600}'
fi
