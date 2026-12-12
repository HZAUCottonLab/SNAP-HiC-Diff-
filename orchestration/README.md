# Supervised cohort comparisons

`rolling.py` defaults to four independent comparison DAGs, with 250 outstanding jobs
per DAG and a shared ceiling enforced by `guard.py`. Each DAG has its own working
directory and Snakemake metadata. The scientific configuration and commands
come from the frozen cohort checkout; per-rule CPU allocations come from the
run's existing `control/exists_only/comparison_cpu.json`, overridden by explicit
guard CPU policy when an already-running driver has stale thread settings.

`guard.py` is the cluster submit/status/cancel adapter. Its SQLite journal keeps
the first scheduler ID as a stable identity for Snakemake, while recording all
replacement job IDs. A failed attempt is never reported as a successful job.
The scientific command is reused, with a maximum of three total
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
their existing input/provenance checks. Statistical thresholds, IS algorithms, comparison methods and TAD
classification are not changed by this adapter.

## CPU utilization policy

Use `--slots 12 --jobs-per-batch 150` and guard `active_limit: 1600` to keep
more independent comparisons available during single-core stages. The shared
SQLite admission check still bounds all batches together; this is not an
increase in the account's 1200-core allocation limit. Submission/status rates
are limited per driver to avoid multiplying the previous scheduler query load.

An optional `cpu_by_rule` in the guard policy overrides stale driver requests.
`resources.py` updates the worker's actual `--cores`, its rule's encoded or
plain `--set-threads` argument, and its properties header together. It rejects
unknown worker layouts. Original temporary scripts and unrelated arguments are
preserved. Retries use a new pinned script under the current CPU policy after
the previous attempt is terminal. Existing running jobs are never rewritten.

The final 2026-11-17 production allocation uses completed-job accounting,
without launching additional performance benchmarks:

| Window | Scale | TW CPU | KNN CPU | Gaussian CPU |
|---|---|---:|---:|---:|
| 100 kb | w25 | 16 | 12 | 4 |
| 200 kb | w50 | 16 | 8 | 4 |
| 300 kb | w75 | 16 | 6 | 4 |
| 400 kb | w100 | 24 | 4 | 4 |
| 500 kb | w125 | 24 | 4 | 4 |

Covariates, Meltron, and locus/boundary steps use one CPU. KNN retains at
least approximately twice the observed memory peak in each scale under
ARM's 5 GiB/core limit. Configure no separate memory request or memory limit.

Use `cpu_by_rule_scale` for TW and KNN, and omit these rules from the flat
`cpu_by_rule` map during the hot upgrade. Older in-memory watchers then retain
a worker's recorded allocation on retries; fresh submitters and restarted
watchers apply the explicit scale policy. An unknown scale fails closed.
The current supervisor and its separately scheduled workers need not stop
for a resource-policy update.

For queued jobs, first use Donau's native stop, confirm they have never
started, then update CPU, the pinned worker and journal together before
resuming the job. Donau's `dmod -S` only supports WAITING jobs and must not
be used as a hold for PENDING jobs. Check modification errors even when the
CLI returns exit code zero. If the resource contract cannot be reconciled,
retain the hold for intervention. A job that has already started keeps its
original resources and command. Allocation utilization and actual CPU usage
must be reported separately; this policy cannot guarantee 100% CPU occupancy.

## Numerical-only delivery (`--no-plots`)

### Validated equivalent execution

The optional run-local `cache_equivalence.json` permits moving to a separately
frozen checkout after old/new numerical validation. `equivalent_cache.py` checks
the old and new execution receipts, identical scientific configuration (only
run metadata paths may differ), original source/background identities, immutable
validation evidence and preserved source timestamps. The controller then uses
Snakemake's `mtime` rerun trigger; missing outputs, newer data inputs and incomplete
producers still trigger work. Already accepted output files are never touched.
Without this receipt, the normal complete rerun-trigger set remains in effect.

The optimized checkout reuses process-local HDF5/Cooler handles, CSR offsets,
weight vectors and dataset handles. It uses the same Cooler range-query engine
and balancing multiplication. KNN retains K=10000, its scaler, BallTree,
neighbors and scoring, while scoring bounded chunks inside each worker instead
of returning a whole-genome neighbor matrix. Meltron range positions, caller
joins and boundary/mask lookups are indexed without changing intervals, KS tests,
missing-value rules, FDR, candidate calling or boundary classification.

`window_parallel.window_workers` explicitly limits BLAS to one thread in both
the parent and each loky process. Snakemake otherwise sets BLAS environment
variables to the rule's CPU count, causing nested parallelism even when the
controller exports thread limits. Joblib still assigns different windows to
multiple worker processes. BLAS thread-count comparisons use tight numerical
tolerances and check unchanged decisions; identical-thread real-input old/new
outputs are also compared byte for byte.

Preserve the old checkout, execution receipts, worker scripts and metadata during
handoff. Stop only the old controller after preparing and validating the new one.
Existing queued/running workers keep their commands, resources and producer
barrier. New submissions use the new frozen checkout and the existing guard.

The 2026-11-16 user request removes further plotting from this production run.
Launch `rolling.py` with `--no-plots`, and persist the disabled rules from
`no_plots.PLOT_RULES` in the guard's `policy.json`. The submit adapter rejects
these rules before contacting Donau. Use the run's current entrypoint, not an
archived controller script which still requests figures.

The selected targets retain primary/preliminary annotated IS-change loci,
boundary events, point mapping, annotation summary and boundary strength tables.
The existing numerical producers, scientific parameters and per-rule CPU
allocations are used. Plot generation, track/provenance preparation solely for
plots, plot pruning and image acceptance are excluded. Existing images are
retained. Final source and material presence checks still apply.

`no_plots.py` checks numerical schemas and complete rows without opening the
plot directory. Final deliverables include `comparison_summary.tsv`,
`boundary_class_counts.tsv` and a `completion_scope.json` explicitly recording
`figures_required: false`. A missing or incomplete classification table still
blocks numerical completion; missing images do not. Numerical-only completion
must never be described as having passed figure acceptance.

During handoff, stop only the old controller, reconcile its separately scheduled
workers, and cancel any active plot-only jobs by exact identity. Preserve all
numerical workers, cached successful results, metadata and incomplete markers.
Ignore retired plot producers in the inherited-worker barrier. Previously
accepted full batches can be reused under the narrower numerical scope; enabling
figures later must not reuse a numerical-only completion receipt as figure proof.

## Deployment and controller handoff

1. Create an empty run-local guard directory using `guard.initialize`, with a
   reviewed `policy.json`, and record hashes of the orchestration Python files.
2. Complete the real scheduler recovery test below before replacing a controller.
3. Stop only the old controller, preserving its separately scheduled workers.
   Never use a broad user-wide or state-wide cancellation command.
4. Import each remaining worker's exact ID, pinned script, properties, CPU count,
   working directory, current state and resource counters into the guard journal.
   Preserve the original Snakemake temporary directories required by those scripts.
5. The controller captures inherited active/failed producers from the journal
   for every comparison batch. A batch waits for its inherited producers;
   unrelated batches can begin immediately. Exhausted producers block acceptance
   of their batch's partial outputs and are reported for intervention.

Normal progress/completion observations are committed in one short transaction
per watcher sweep. Scheduler queries and parallel file metadata checks happen
before acquiring that write lock. Retry/termination paths retain their own
identity check and native-action transaction, so a stale observation cannot
replace a newer producer. Per-batch status polling is capped at four checks per
second. This bounds contention between 16 drivers and the watcher on the shared
SQLite journal. `watch_metrics.json` records query/stat/update durations;
submission events record the native scheduler response time.

Worker copies, CPU argument rewriting, properties encoding and initial output
metadata are prepared outside the admission write lock. The output owner,
active-job ceiling and current CPU policy are rechecked inside that lock before
submitting, including when two requests prepared the same outputs concurrently.
The native intent, identity commit and acknowledgement ordering is retained.
Submission events also record preparation and journal-wait durations. The
acknowledgement polling interval is 20 ms with the same 1.2-second grace bound.
6. Launch the run-local `run_snakemake.sh` through `dsub -s`. It invokes
   `rolling.py --run-dir RUN --root GUARD_ROOT --slots 4` on a compute node.
7. Monitor `status.json`, `events.jsonl`, per-batch logs and the scheduler. The
   journal is authoritative for retries; scheduler failure counts include old
   unsuccessful attempts and are not a count of unresolved scientific tasks.

Run one controller per guard directory. Configure the production controller
with Donau `-jr '3(exitCode=1-255)'`, `PYTHONFAULTHANDLER=1`, and an explicit node
exclusion list for diagnosed problematic nodes. This provides up to three
scheduler-managed requeues independently of the Python process. It applies to
unexpected process exits, not a guarantee of recovery from every possible hang.

On each controller start, use a fresh generation of per-batch working directories
and locks. The `metadata` and `incomplete` stores are shared with the stable batch
directory, so unfinished outputs remain eligible for `--rerun-incomplete`.
Previous temporary directories and pinned commands remain available to surviving
workers. The journal reconciles their actual scheduler status, and a recovery
barrier prevents starting a second writer or accepting their partial outputs.
Already audited completed batches are carried forward from `status.json`; the
final cohort audit is still required. Never delete old locks while their owner
may still be running. Make DSUB entry scripts executable before submission.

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

Test controller failure recovery on a compute node by submitting
`integration_controller_requeue.py FRESH_DIRECTORY` with the native `-jr`
policy above. The first attempt intentionally sends SIGBUS to itself after
submitting and recording a remote worker. The scheduler requeues the controller;
the next attempt verifies that the original worker succeeds and no duplicate
worker was submitted. The first attempt's fatal traceback is intentional.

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

## 2026-11-15 controller failure

Controller 41018060 failed at 06:25:56 on `agent-ARM-04`, reporting command exit
135 without a Python traceback. Its peak memory was 5,377 MiB against a 40,960
MiB limit. Of 333 jobs left active in the journal, 319 had succeeded, 13 had
failed on the same node, and one Gaussian job on that node was still listed as
running with no recent CPU progress. The exact node/library trigger was not
established; the production exclusion list now includes ARM-04 and ARM-26.

The confirmed orchestration defect was that both submission and worker
supervision died with the controller, and no scheduler requeue policy was set.
Native requeue and restart-safe batch metadata address that defect. Real test
41083751 reproduced exit 135 with SIGBUS, was requeued once by Donau, and
succeeded with its single original worker intact. This validates recovery from
the observed termination mode without claiming to reproduce the node fault.

After recovery, Donau pending reason 20618 named allocation limit `limit02`.
`dlimit -J -s limit02` exposed this user's ARM CPU usage as `1199/1200` and
running jobs as `58/5000`. The global 1,000-job ceiling is an admission cap,
not a promise of 1,000 simultaneously running jobs. With 32-core comparisons,
the account's 1,200-core allocation cap can be reached by a few dozen jobs
even when other nodes appear idle. Capacity/time estimates must use account
limits as well as physical node capacity. Limit definitions require additional
permissions; the resource-usage response provides the observed cap directly.
