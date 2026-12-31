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
#   --admit RUN [--attempt N] [--dry-run]  one job that tests which pairs of other species may join the cotton background
#                   (scripts/multispecies_admission.py), in a new folder of its own, OUT_admission. The job final of the
#                   run must have succeeded. After a failed job, --attempt 2 uses the new folder OUT_admission_2, and so
#                   on; the old folder stays. With --dry-run it only checks and prints the command
#   --submit RUN    after the review: create the output folder and submit one job per replicate, one per pair,
#                   and the jobs final and report
#   --resubmit RUN SECONDS JOB...  after a failure: submit these jobs again with this time limit, and with their usual
#                   limits the jobs that wait for them. JOB is a name in logs/dsub/submitted.tsv. Finished steps are
#                   kept. Run it from the clone in the output folder
# The first argument must be exactly one of these words. Every argument is checked before anything is prepared, and a dry
# run that finds a problem fails.
# Every job has a hard time limit (dsub -T, seconds). A job starts only when the jobs it needs have succeeded.
set -euo pipefail

root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)"
python="$(awk '$1 == "snaphic:" {print $2}' "$root/config/hc04_a01_d300m.yaml")/bin/python"
usage() {
    echo "$1" >&2
    echo "Usage: $0 --dry-run RUN | --test [PART...] | --sample RUN NAME | --md5 RUN | --admit RUN [--attempt N] [--dry-run] | --submit RUN | --resubmit RUN SECONDS JOB..." >&2
    exit 2
}
count() {       # GIVEN LEAST MOST
    (($1 >= $2 && $1 <= $3)) || usage "wrong number of arguments for $mode"
}
(($# > 0)) || usage "no operation"
for argument in "$@"; do        # a quoted command line is one argument with spaces
    [[ "$argument" =~ ^[A-Za-z0-9_.+-]+$ ]] || usage "not a valid argument: '$argument'"
done
mode="$1" run="${2:-}" attempt="" parts=() again=""
# submit calls the real dsub only if this is "no". Only the operations that submit set it.
dry=yes
case "$mode" in
    --dry-run) count $# 2 2 ;;
    --submit | --md5) count $# 2 2; dry=no ;;
    --sample) count $# 3 3; dry=no ;;
    --test)
        run=sample_test parts=("${@:2}") dry=no
        for part in "${parts[@]}"; do
            case "$part" in unit | synthetic | cotton_only | backends | sample) ;; *) usage "unknown part: $part" ;; esac
        done ;;
    --resubmit)
        count $# 4 999
        seconds="$3" again=" ${*:4} " dry=no
        [[ "$seconds" =~ ^[1-9][0-9]{0,5}$ ]] || usage "SECONDS must be a number: $seconds" ;;
    --admit)
        count $# 2 5
        dry=no
        case "$#,${3:-},${5:-}" in
            2,,) ;;
            3,--dry-run,) dry=yes ;;
            4,--attempt,) attempt="$4" ;;
            5,--attempt,--dry-run) attempt="$4" dry=yes ;;
            *) usage "unknown options: ${*:3}" ;;
        esac
        [[ -z "$attempt" || "$attempt" =~ ^([2-9]|[1-9][0-9])$ ]] || usage "N of --attempt is 2 to 99: $attempt" ;;
    --on-node)          # part of the tests, run from the clone in the output folder
        count $# 2 2
        case "$2" in unit | synthetic | cotton_only | backends) ;; *) usage "unknown part: $2" ;; esac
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
    *) usage "unknown operation: $mode" ;;
esac

# From here on this is a login node, which is no place for thread pools. The jobs start from env -i and never see these.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

# CPU and time limit of each kind of job; see docs/multispecies_background.md. The limit of a sample depends on its input
# (sample_seconds in the plan) and comes with the list of jobs. The others hold for up to 150 Mb per pair.
declare -A cpu=([sample]=2 [pair]=4 [final]=8 [report]=8 [md5]=8 [admit]=8) limit=([pair]=900 [final]=3600 [report]=1800 [md5]=3600 [admit]=1800)

setting() {     # KEY  of this run in the plan
    awk -v run="  $run:" -v key="$1:" '/^  [^ ]/ {found = index($0, run) == 1} found && $1 == key {print $2; exit}' \
        "$root/config/multispecies_background.yaml"
}
out="$(setting outdir)"
[[ -n "$out" ]] || usage "unknown run: $run"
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
    if [[ "$dry" != no ]]; then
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

need_dsub() { command -v dsub > /dev/null || { echo "dsub is not on PATH" >&2; exit 1; }; }
background() { "$python" -B "$root/scripts/multispecies_background.py" "$@"; }
core_hours() { awk -v s="$core_seconds" -v text="$1" 'BEGIN {printf "# at most %.2f %s\n", s / 3600, text}'; }

prepare() {     # further parts may go into the folder of the first ones, if it holds the code of this commit
    if [[ -d "$out/logs/dsub" && -z "$(git -C "$root" status --porcelain)" &&
        "$(git -C "$out/code" rev-parse HEAD)" == "$(git -C "$root" rev-parse HEAD)" ]]; then
        echo "[INFO] using $out"
    else
        background prepare "$run"
    fi
}

md5_job() {
    need_dsub
    background prepare_md5 "$run"
    out+=_md5
    submit md5 "${cpu[md5]}" "${limit[md5]}" "" "$(stage md5)"
}

admission_job() {
    local command=check message
    [[ "$dry" == yes ]] || { need_dsub; command=prepare; }
    # The last line says why it is refused.
    message="$("$python" -B "$root/scripts/multispecies_admission.py" "$command" "$run" --attempt "${attempt:-1}" 2>&1)" ||
        { echo "refused: ${message##*$'\n'}" >&2; exit 1; }
    [[ -z "$message" ]] || echo "$message"
    out+="_admission${attempt:+_$attempt}"
    submit admission "${cpu[admit]}" "${limit[admit]}" "" \
        "$python -B $out/code/scripts/multispecies_admission.py run $run --attempt ${attempt:-1}"
    [[ "$dry" == no ]] || core_hours core-hours
}

test_jobs() {
    local script="$out/code/config/dsub_submit_multispecies_background.sh" part name time cores command
    need_dsub
    prepare
    for part in unit:900:2 synthetic:1200:4 cotton_only:600:4 backends:1200:4 sample:1200:2; do
        IFS=: read -r name time cores <<< "$part"
        command="bash $script --on-node $name"
        [[ ${#parts[@]} == 0 || " ${parts[*]} " == *" $name "* ]] || continue
        [[ "$name" != sample ]] || command="$(stage sample HFFc6_bio1)"
        submit "test_$name" "$cores" "$time" "" "$command"
    done
}

sample_job() {  # NAME
    local jobs time
    jobs="$(background jobs "$run")"
    time="$(awk -F '\t' -v name="$1" '$1 == "sample" && $2 == name {print $3}' <<< "$jobs")"
    [[ -n "$time" ]] || { echo "no sample $1 in $run" >&2; exit 2; }
    need_dsub
    prepare
    submit "sample_$1" "${cpu[sample]}" "$time" "" "$(stage sample "$1")"
}

run_jobs() {    # JOBS  all jobs of a run; with --resubmit only those named and those that wait for them
    local kind name a b needed=""
    declare -A sample_id=()
    while IFS=$'\t' read -r kind name a b; do        # a: time limit of a sample, or first sample of a pair
        if [[ "$kind" == sample ]]; then
            submit "sample_$name" "${cpu[sample]}" "$a" "" "$(stage sample "$name")"
            sample_id[$name]=$job_id
        elif [[ "$kind" == pair ]]; then
            submit "pair_$name" "${cpu[pair]}" "${limit[pair]}" \
                "${sample_id[$a]}=SUCCEEDED&&${sample_id[$b]}=SUCCEEDED" "$(stage pair "$name")"
            needed+="$job_id=SUCCEEDED&&"
        fi
    done <<< "$1"
    submit final "${cpu[final]}" "${limit[final]}" "${needed%&&}" "$(stage final)"
    submit report "${cpu[report]}" "${limit[report]}" "$job_id=SUCCEEDED" "$(stage report)"
}

case "$mode" in
    --md5) md5_job ;;
    --admit) admission_job ;;
    --test) test_jobs ;;
    --sample) sample_job "$3" ;;
    --dry-run)
        jobs="$(background jobs "$run")"
        run_jobs "$jobs"
        core_hours "allocated core-hours" ;;
    --submit)
        jobs="$(background jobs "$run")"
        need_dsub
        background prepare "$run"
        run_jobs "$jobs" ;;
    --resubmit)
        jobs="$(background jobs "$run")"
        names="$(awk -F '\t' '{print $1 "_" $2} END {print "final"; print "report"}' <<< "$jobs")"
        for name in "${@:4}"; do
            grep -qxF -- "$name" <<< "$names" && cut -f 2 "$out/logs/dsub/submitted.tsv" | grep -qxF -- "$name" ||
                { echo "no job $name in $out" >&2; exit 2; }
        done
        need_dsub
        run_jobs "$jobs" ;;
    *) usage "unknown operation: $mode" ;;
esac
