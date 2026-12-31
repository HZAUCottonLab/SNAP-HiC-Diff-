#!/usr/bin/env bash
# Submit the window background from several species (scripts/multispecies_background.py).
#   --dry-run RUN   print every dsub command with placeholder job ids and the worst-case core-hours; writes nothing
#   --test [PART..] create the folder of the run sample_test; submit the unit tests with a synthetic genome, the
#                   comparisons with drop10_h1410 and of the backends, and one real replicate. All parts took about
#                   2 core-hours; their limits add up to 4.5.
#                   PART is one of unit, synthetic, cotton_only, backends and sample; without it all of them
#   --sample RUN NAME  one replicate of a run, in the folder of the run, which is created if needed. Only for runs with
#                   "test: true" in the plan, and only once per replicate
#   --md5 RUN       one job that compares the MD5 of all pairs files of the run with the download manifests, in a new
#                   folder of its own, OUT_md5; result in md5.tsv there
#   --admit RUN [--dry-run]  one job that tests which pairs of other species may join the cotton background
#                   (scripts/multispecies_admission.py), in a new folder of its own, OUT_admission. It needs the window
#                   tables of the run. With --dry-run it prints the command and what is still missing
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
    "--dry-run 2" | "--submit 2" | "--md5 2" | "--admit 2") ;;
    "--admit 3") [[ "$3" == --dry-run ]] || { echo "unknown option: $3" >&2; exit 2; } ;;
    "--sample 3") ;;
    "--test "*)
        run=sample_test parts=" ${*:2} "
        for part in "${@:2}"; do        # a word that is no part, such as --dry-run, must not submit anything
            [[ " unit synthetic cotton_only backends sample " == *" $part "* ]] || { echo "unknown part: $part" >&2; exit 2; }
        done ;;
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
        new="test/benchmark_p0/test_multispecies_background.py test/benchmark_p0/test_multispecies_admission.py"
        [[ "$2" == unit ]] || { pytest "$2" "$2" $new; exit; }
        other=0
        pytest existing "not test_submission_chains_the_stages and not test_submitted_probe_command_runs_here and not live_git" \
            test/benchmark_p0/test_{hc04_a01,hc04_a01_rerun,depth_support}.py > "$root/../logs/existing_tests.log" 2>&1 &
        pytest unit "not cotton_only and not backends and not synthetic" $new || other=$?
        wait $! || other=$?
        tail -n 25 "$root/../logs/existing_tests.log"
        exit "$other" ;;
    *) echo "Usage: $0 --dry-run RUN | --test [PART...] | --sample RUN NAME | --md5 RUN | --admit RUN [--dry-run] | --submit RUN | --resubmit RUN SECONDS JOB..." >&2; exit 2 ;;
esac

# From here on this is a login node, which is no place for thread pools. The jobs start from env -i and never see these.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

# CPU and time limit of each kind of job; see docs/multispecies_background.md. The limit of a sample depends on its input
# (sample_seconds in the plan) and comes with the list of jobs. The others hold for up to 150 Mb per pair.
declare -A cpu=([sample]=2 [pair]=4 [final]=8 [report]=8 [md5]=8 [admit]=8) limit=([pair]=900 [final]=3600 [report]=1800 [md5]=3600 [admit]=900)

setting() {     # KEY  of this run in the plan
    awk -v run="  $run:" -v key="$1:" '/^  [^ ]/ {found = index($0, run) == 1} found && $1 == key {print $2; exit}' \
        "$root/config/multispecies_background.yaml"
}
out="$(setting outdir)"
[[ -n "$out" ]] || { echo "unknown run: $run" >&2; exit 2; }
if [[ "$mode" == --sample ]]; then
    [[ "$(setting test)" == true ]] || { echo "--sample is only for runs with test: true, not for $run" >&2; exit 2; }
    if [[ -f "$out/logs/dsub/submitted.tsv" ]] && cut -f 2 "$out/logs/dsub/submitted.tsv" | grep -qxF -- "sample_$3"; then
        echo "sample_$3 was already submitted in $out; use --resubmit" >&2; exit 2
    fi
fi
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

if [[ "$mode" == --md5 ]]; then
    command -v dsub > /dev/null || { echo "dsub is not on PATH" >&2; exit 1; }
    "$python" -B "$root/scripts/multispecies_background.py" prepare_md5 "$run"
    out+=_md5
    submit md5 "${cpu[md5]}" "${limit[md5]}" "" "$(stage md5)"
    exit
fi
if [[ "$mode" == --admit ]]; then
    command=prepare
    if [[ "${3:-}" == --dry-run ]]; then
        mode=--dry-run command=check
    else
        command -v dsub > /dev/null || { echo "dsub is not on PATH" >&2; exit 1; }
    fi
    if ! message="$("$python" -B "$root/scripts/multispecies_admission.py" "$command" "$run" 2>&1)"; then
        [[ "$mode" == --dry-run ]] || { echo "${message##*$'\n'}" >&2; exit 1; }
        echo "# would be refused now: ${message##*$'\n'}"
    elif [[ -n "$message" ]]; then
        echo "$message"
    fi
    out+=_admission
    submit admission "${cpu[admit]}" "${limit[admit]}" "" "$python -B $out/code/scripts/multispecies_admission.py run $run"
    [[ "$mode" != --dry-run ]] || awk -v s="$core_seconds" 'BEGIN {printf "# at most %.2f core-hours\n", s / 3600}'
    exit
fi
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
    seconds="$(awk -F '\t' -v name="$3" '$1 == "sample" && $2 == name {print $3}' <<< "$jobs")"
    submit "sample_$3" "${cpu[sample]}" "$seconds" "" "$(stage sample "$3")"
    exit
fi
declare -A sample_job=()
needed=""
while IFS=$'\t' read -r kind name a b; do        # a: time limit of a sample, or first sample of a pair
    if [[ "$kind" == sample ]]; then
        submit "sample_$name" "${cpu[sample]}" "$a" "" "$(stage sample "$name")"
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
