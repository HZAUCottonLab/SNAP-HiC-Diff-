# Supervised cohort comparisons

`rolling.py` runs four independent comparison DAGs, with 250 outstanding jobs
per DAG and a shared ceiling of 1,000 active jobs. Each DAG has its own working
directory and Snakemake metadata. The scientific configuration and commands
come from the frozen cohort checkout; per-rule CPU allocations come from the
run's existing `control/exists_only/comparison_cpu.json`.

`guard.py` is the cluster submit/status/cancel adapter. Its SQLite journal keeps
the first scheduler ID as a stable identity for Snakemake, while recording all
replacement job IDs. A failed attempt is never reported as a successful job.
The original command and CPU request are reused, with a maximum of three total
attempts, excluding nodes used by failed attempts. Memory remains scheduler
defined by CPU count; the adapter does not request a separate memory limit.

The watcher polls every 20 seconds. Production idle recovery requires a job
to have run for at least 20 minutes and to show neither additional CPU time nor
log/output metadata changes for 15 minutes. It requests termination, waits for
the scheduler to report a terminal state, then submits the replacement. Queue
age is not treated as a stall. Each newly submitted attempt also has a six-hour
runtime limit. Explicitly cancelled jobs are never restarted.

An ambiguous submission leaves `submission_unresolved.json` and blocks new
admission. Reconcile its exact command with scheduler records before removing
the latch; never blindly resubmit it. Scheduler query errors retain the last
known states and stop new batch admission after three minutes without a
successful poll. Jobs that exhaust retries remain failed; their batch is
reported for intervention instead of treating partial files as accepted output.

The final comparison audit checks both numerical products and figure manifests.
The cohort's existing presence-only policy still applies to single-material
caches. Startup reuses accepted sample provenance records after checking their
presence, without repeatedly walking every cached product directory. Frozen
code and original input identities are still checked; comparison rules retain
their existing input/provenance checks. CPU, statistical thresholds, IS algorithms, comparison methods and TAD
classification are not changed by this adapter.

## Deployment and controller handoff

1. Create an empty run-local guard directory using `guard.initialize`, with a
   reviewed `policy.json`, and record hashes of the orchestration Python files.
2. Complete the real scheduler recovery test below before replacing a controller.
3. Stop only the old controller, preserving its separately scheduled workers.
   Never use a broad user-wide or state-wide cancellation command.
4. Import each remaining worker's exact ID, pinned script, properties, CPU count,
   working directory, current state and resource counters into the guard journal.
   Preserve the original Snakemake temporary directories required by those scripts.
5. Save the imported stable IDs in `legacy_jobs.json`. This run's batch `b0001`
   waits for those workers while later batches can begin immediately.
6. Launch the run-local `run_snakemake.sh` through `dsub -s`. It invokes
   `rolling.py --run-dir RUN --root GUARD_ROOT --slots 4` on a compute node.
7. Monitor `status.json`, `events.jsonl`, per-batch logs and the scheduler. The
   journal is authoritative for retries; scheduler failure counts include old
   unsuccessful attempts and are not a count of unresolved scientific tasks.

Run one controller per guard directory. After an unexpected controller death,
reconcile any active Snakemake drivers and remote jobs before restarting; stale
Snakemake locks must not be removed while their owner is still running.

## Validation

Local state-machine regression checks:

```
python -m unittest discover -s orchestration -p 'test_*.py' -v
```

On a compute node, using a fresh directory:

```
python orchestration/integration_guard.py /absolute/path/to/fresh-test-directory
```

The integration test submits a job that fails on its first attempt and a job
that stalls on its first attempt. It verifies real scheduler termination,
replacement identities, bounded retries, and recovered file contents. Its short
idle thresholds apply only to its isolated test directory, never production.

## 2026-11-14 incident evidence

Three TW jobs on `agent-ARM-26` failed at 16:13:32, and a Gaussian job on the same
node stopped making progress around the same time. Node inspection found the
Gaussian parent waiting with no remaining compute worker processes. Temporary
filesystems had ample free space. Cgroup memory/OOM counters were inaccessible,
so OOM was not established. Replaying the four pinned commands on other nodes
succeeded without changing inputs or scientific parameters.

The node-level trigger is therefore unresolved; this deployment excludes that
node and mitigates the observed failure mode. The orchestration cause of poor
queue utilization was established: sequential 100-pair batches waited for their
slow tail, and failures had no immediate automated recovery. Concurrent batches
and persistent retries address those two control-flow weaknesses.
