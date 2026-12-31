#!/usr/bin/env bash
# Submit the repeats of stage C without some accessions (scripts/hc04_a01_rerun.py).
#   --dry-run   print every dsub command with placeholder job ids; writes nothing and needs no scheduler
#   --test      create the folder of the positive control; submit one job with the unit tests and the control
#   --submit    after the review: create the folders of the real runs and submit them; needs a test job
#               that passed at the commit checked out here
# A new folder must not exist yet. Every job has a hard time limit (dsub -T, seconds), so all of them together,
# with the jobs that already ran, cannot take more than 10 allocated core-hours.
set -euo pipefail

root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)"
python="$(awk '$1 == "snaphic:" {print $2}' "$root/config/hc04_a01_d300m.yaml")/bin/python"
outdir() {
    awk -v run="  $1:" 'index($0, run) == 1 {found = 1} found && $1 == "outdir:" {print $2; exit}' \
        "$root/config/hc04_a01_clean_pool.yaml"
}

mode="$*"
case "$mode" in
    --dry-run | --test | --submit) ;;
    --on-node)      # the test job itself; tests that need git are left out, because not every node has it
        # What the job got from the scheduler before this script raised SHLVL by one, and what a shell opened by a
        # main run of commit 319a8c6 found in that environment.
        level=$((SHLVL - 1))
        echo "[INFO] job environment: SHLVL=$level, stdin $(readlink /proc/self/fd/0), set:" \
            $(env | grep -oE '^(SSH_[A-Z]+|BASH_ENV|ENV|BASH_FUNC_[^=]+)=' | tr '=' ' ')
        # Not in $( ): bash lowers the exported SHLVL by one there, which made this line wrong in earlier logs.
        SHLVL=$level PATH="${python%/*}:/usr/bin:/bin" "$python" -c \
            'import subprocess; subprocess.run(["/bin/bash", "-c", "command -v python Rscript"])' > "$TMPDIR/found"
        echo "[INFO] shell of commit 319a8c6 found:" $(cat "$TMPDIR/found")
        export PYTHONDONTWRITEBYTECODE=1
        cd "$root"
        tests=0 control=0
        "$python" -B -m pytest -q -p no:cacheprovider --basetemp "$TMPDIR/pytest" \
            -k "not test_submission_chains_the_stages and not test_submitted_probe_command_runs_here" \
            test/benchmark_p0/test_hc04_a01.py test/benchmark_p0/test_hc04_a01_rerun.py \
            > "$root/../logs/pytest.log" 2>&1 &
        # In the environment that broke the main runs, whatever this job was submitted from.
        env SHLVL=0 SSH_CLIENT="${SSH_CLIENT:-test}" SSH_CONNECTION="${SSH_CONNECTION:-test}" \
            BASH_ENV="$HOME/.bashrc" "$python" -B scripts/hc04_a01_rerun.py positive-control --cores 4 || control=$?
        wait $! || tests=$?
        tail -n 40 "$root/../logs/pytest.log"
        # The test of the environment must fail with the code of commit 319a8c6. For information, no condition.
        old="$TMPDIR/old_code"
        mkdir -p "$old/test/benchmark_p0"
        ln -s "$(outdir size_control)/code/scripts" "$(outdir size_control)/code/config" "$old/"
        cp test/benchmark_p0/test_hc04_a01_rerun.py "$old/test/benchmark_p0/"
        echo "[INFO] test of the environment with the code of commit 319a8c6:"
        (cd "$old" && "$python" -B -m pytest -q -p no:cacheprovider --basetemp "$TMPDIR/pytest_old" --tb=line \
            -k submitting_shell test/benchmark_p0/test_hc04_a01_rerun.py 2>&1 | tail -n 12) || true
        echo "[INFO] exit codes: tests $tests, positive control $control"
        ((tests == 0 && control == 0)) || exit 1
        "$python" -B scripts/hc04_a01_rerun.py mark-passed
        exit ;;
    *) echo "Usage: $0 --dry-run | --test | --submit" >&2; exit 2 ;;
esac

placeholder=10000000 core_seconds=0
# Two test jobs, 43884292 and 43884371; the failed main runs 43884375 and 43884376; the size control 43884377.
used=$((4 * (189 + 184) + 8 * (234 + 221) + 8 * 507))
# submit RUN NAME CPU SECONDS DEPENDENCY COMMAND...  sets job_id; the job logs into the folder of RUN
submit() {
    local out name="$2" message
    out="$(outdir "$1")"
    local command=(dsub -n "hc04a01_$name" -q arm -aa -R "cpu=$3" -T "$4" -o "$out/logs/dsub/${name}_%J.log")
    [[ -z "$5" ]] || command+=(-D "$5")
    # dsub -aa passes the environment on; the temporary directory of the login node may not exist on the node.
    command+=("env -u PYTHONPATH -u PYTHONHOME TMPDIR=$out/tmp SNAP_CODE_PROVENANCE=$out/code_provenance.json \
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_MAX_THREADS=256 OMP_MAX_ACTIVE_LEVELS=1 ${*:6}")
    core_seconds=$((core_seconds + $3 * $4))
    if [[ "$mode" == --dry-run ]]; then
        printf 'dsub'; printf " '%s'" "${command[@]:1}"; printf '\n'
        job_id=$((++placeholder))
        return
    fi
    message="$("${command[@]}")"
    [[ "$message" =~ \<([0-9]+)\> ]] || { echo "No job id in: $message" >&2; exit 1; }
    job_id="${BASH_REMATCH[1]}"
    printf '%s\t%s\t%s\n' "$job_id" "$name" "$5" | tee -a "$out/logs/dsub/submitted.tsv"
}
rerun() { echo "$python -B $(outdir "$1")/code/scripts/hc04_a01_rerun.py ${*:2}"; }
prepare() {
    command -v dsub > /dev/null || { echo "dsub is not on PATH" >&2; exit 1; }
    "$python" -B "$root/scripts/hc04_a01_rerun.py" prepare "$@"
}

if [[ "$mode" != --submit ]]; then
    [[ "$mode" == --dry-run ]] || prepare positive_control
    submit positive_control clean_pool_test 4 600 "" \
        "bash $(outdir positive_control)/code/config/dsub_submit_hc04_a01_clean_pool.sh --on-node"
fi
if [[ "$mode" != --test ]]; then
    # Refuses unless the test job left its success marker for this commit.
    [[ "$mode" == --dry-run ]] || prepare drop10 drop10_h1410 compare
    # Stage C used 5.4 of its 16 cores on average, so 8 cores are allocated for the same 16 Snakemake slots.
    needed=""
    for run in drop10 drop10_h1410; do
        submit "$run" "$run" 8 1200 "" "$(rerun "$run" final "$run" --cores 16)"
        needed+="$job_id=SUCCEEDED&&"
    done
    # The size control is finished and is not repeated; compare checks that its draws are still valid.
    submit compare compare 1 600 "${needed%&&}" "$(rerun compare compare)"
fi
if [[ "$mode" == --dry-run ]]; then
    awk -v s="$core_seconds" -v u="$used" \
        'BEGIN {printf "# at most %.2f allocated core-hours with the %.2f already used, limit 10\n", (s + u) / 3600, u / 3600}'
fi
