#!/usr/bin/env bash
# Submit the window background from several species (scripts/multispecies_background.py).
#   --dry-run RUN   print every dsub command with placeholder job ids and the worst-case core-hours; writes nothing
#   --test [PART..] create the folder of the run sample_test; submit the unit tests with a synthetic genome, the
#                   comparisons with drop10_h1410 and of the backends, and one real replicate. All parts took about
#                   2 core-hours; their limits add up to 4.5.
#                   PART is one of unit, synthetic, cotton_only, backends and sample; without it all of them
#   --sample RUN NAME  one replicate of a run, in the folder of the run, which is created if needed. For runs that test
#                   an import; the folder of a full run must not exist before --submit
#   --submit RUN    after the review: create the output folder and submit one job per replicate, one per pair,
#                   and the jobs final and report
#   --resubmit RUN SECONDS JOB...  after a failure: submit these jobs again with this time limit, and with their usual
#                   limits the jobs that wait for them. JOB is a name in logs/dsub/submitted.tsv. Finished steps are
#                   kept. Run it from the clone in the output folder
# Every job has a hard time limit (dsub -T, seconds). A job starts only when the jobs it needs have succeeded.
set -euo pipefail

root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)"
python="$(awk '$1 == "snaphic:" {print $2}' "$root/config/hc04_a01_d300m.yaml")/bin/python"
mode="${1:-}" run="${2:-}"
case "$mode $#" in
    "--dry-run 2" | "--submit 2") ;;
    "--sample 3") ;;
    "--test "*) run=sample_test parts=" ${*:2} " ;;
    "--resubmit "[4-9] | "--resubmit "[1-9][0-9]*)
        seconds="$3" again=" ${*:4} "
        [[ "$seconds" =~ ^[1-9][0-9]*$ ]] || { echo "SECONDS must be a number: $seconds" >&2; exit 2; } ;;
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
    *) echo "Usage: $0 --dry-run RUN | --test [PART...] | --sample RUN NAME | --submit RUN | --resubmit RUN SECONDS JOB..." >&2; exit 2 ;;
esac

# From here on this is a login node, which is no place for thread pools. The jobs start from env -i and never see these.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

# CPU and time limit of each kind of job. Limits hold for up to 150 Mb per pair; see docs/multispecies_background.md.
declare -A cpu=([sample]=2 [pair]=4 [final]=8 [report]=8) limit=([sample]=2700 [pair]=1800 [final]=3600 [report]=1800)

out="$(awk -v run="  $run:" 'index($0, run) == 1 {found = 1} found && $1 == "outdir:" {print $2; exit}' \
    "$root/config/multispecies_background.yaml")"
[[ -n "$out" ]] || { echo "unknown run: $run" >&2; exit 2; }
placeholder=10000000 core_seconds=0 fresh=none
# submit NAME CPU SECONDS DEPENDENCY COMMAND...  sets job_id
submit() {
    local message command time="$3"
    if [[ "$mode" == --resubmit ]]; then
        job_id="$(awk -F '\t' -v name="$1" '$2 == name {id = $1} END {print id}' "$out/logs/dsub/submitted.tsv")"
        [[ -n "$job_id" ]] || { echo "$1 was never submitted" >&2; exit 1; }
        if [[ "$again" == *" $1 "* ]]; then
            time="$seconds"
        elif [[ ! "$4" =~ $fresh ]]; then       # it waits for none of the new jobs, so its old job stays valid
            return 0
        fi
    fi
    command=(dsub -n "msbg_$1" -q arm -aa -R "cpu=$2" -T "$time" -o "$out/logs/dsub/${1}_%J.log")
    [[ -z "$4" ]] || command+=(-D "$4")
    # dsub passes the environment of the submitting shell on. The whole job, with hictk and the joblib workers, gets
    # only these variables, as the subprocesses with hc04_a01.environment() do. The shell on the node fills in $NAME.
    command+=("/usr/bin/env -i HOME=\"\$HOME\" USER=\"\$USER\" LOGNAME=\"\$LOGNAME\" CCS_JOB_ID=\"\$CCS_JOB_ID\" \
SHLVL=1 LANG=en_US.UTF-8 PATH=${python%/*}:/usr/bin:/bin TMPDIR=$out/tmp SNAP_CODE_PROVENANCE=$out/code_provenance.json \
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_MAX_THREADS=256 OMP_MAX_ACTIVE_LEVELS=1 ${*:5}")
    core_seconds=$((core_seconds + $2 * time))
    if [[ "$mode" == --dry-run ]]; then
        printf 'dsub'; printf " '%s'" "${command[@]:1}"; printf '\n'
        job_id=$((++placeholder))
        return
    fi
    message="$("${command[@]}")"
    [[ "$message" =~ \<([0-9]+)\> ]] || { echo "No job id in: $message" >&2; exit 1; }
    job_id="${BASH_REMATCH[1]}" fresh+="|${BASH_REMATCH[1]}"
    printf '%s\t%s\t%s\n' "$job_id" "$1" "$4" | tee -a "$out/logs/dsub/submitted.tsv"
}
stage() { echo "$python -B $out/code/scripts/multispecies_background.py $1 $run ${2:-}"; }

jobs=""
[[ "$mode" == --test ]] || jobs="$("$python" -B "$root/scripts/multispecies_background.py" jobs "$run")"
if [[ "$mode" == --resubmit ]]; then
    for name in "${@:4}"; do
        cut -f 2 "$out/logs/dsub/submitted.tsv" | grep -qxF -- "$name" || { echo "no job $name in $out" >&2; exit 2; }
    done
elif [[ "$mode" == --sample ]] && ! cut -f 1,2 <<< "$jobs" | grep -qxF -- "sample"$'\t'"$3"; then
    echo "no sample $3 in $run" >&2; exit 2
elif [[ "$mode" != --dry-run ]]; then
    command -v dsub > /dev/null || { echo "dsub is not on PATH" >&2; exit 1; }
    # Further parts of a test may go into the folder of the first ones, if it holds the code of this commit.
    if [[ "$mode" != --submit && -d "$out/logs/dsub" && -z "$(git -C "$root" status --porcelain)" &&
        "$(git -C "$out/code" rev-parse HEAD)" == "$(git -C "$root" rev-parse HEAD)" ]]; then
        echo "[INFO] using $out"
    else
        "$python" -B "$root/scripts/multispecies_background.py" prepare "$run"
    fi
fi
if [[ "$mode" == --test ]]; then
    script="$out/code/config/dsub_submit_multispecies_background.sh"
    for part in unit:900:2 synthetic:1200:4 cotton_only:600:4 backends:1200:4 sample:1200:2; do
        IFS=: read -r name time cores <<< "$part"
        command="bash $script --on-node $name"
        [[ "$parts" == "  " || "$parts" == *" $name "* ]] || continue
        [[ "$name" != sample ]] || command="$(stage sample HFFc6_bio1)"
        submit "test_$name" "$cores" "$time" "" "$command"
    done
    exit
fi
if [[ "$mode" == --sample ]]; then
    submit "sample_$3" "${cpu[sample]}" "${limit[sample]}" "" "$(stage sample "$3")"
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
