# HC04_A01 calibration without 10 accessions

Written on 2026-12-31, before any of the real runs was submitted. Revised on the same day after a review of commit 4bd5e3c; no real run had started, so every changed definition below was still fixed before any result was seen. In 10 cotton accessions the two replicates carry different large inversions, so their differences are not pure noise. The project owner decided to take these pairs out of the background pool and the calibration list. Only stage C (`final`: pool, leave-one-accession-out KNN, Meltron, candidate union, summary) is computed again. Everything upstream comes from the finished run `outputs/hc04_a01_d300m_upstream_cal_r2` (commit f71808c), which is only read.

## First submission, failed

On 2026-12-31 the real runs were submitted at commit 319a8c6. Both main runs, 43884375 (`drop10`) and 43884376 (`drop10_h1410`), stopped in the first Meltron steps because their shells took `python` and `Rscript` from the conda base, which lacks the R packages. No candidate region and no comparison was made. **The folders `outputs/hc04_a01_d300m_drop10` and `outputs/hc04_a01_d300m_drop10_h1410` have failed and must not be used:** their KNN tables come from shells of the same kind and may have been computed with the wrong Python. They are kept as they are. The repeats go to `hc04_a01_d300m_drop10_r2`, `hc04_a01_d300m_drop10_h1410_r2` and `hc04_a01_d300m_drop10_compare`. Pairs, read-outs, thresholds and k are unchanged.

`bash -c`, which Snakemake uses for every step, reads `~/.bashrc` if `SSH_CLIENT` is set or its standard input is a socket, and `SHLVL` is not above 0. `conda init` in that file puts the base in front of PATH. The jobs passed `SSH_CLIENT` on. A test job runs inside one more bash script, which raises `SHLVL`; this can hide the fault. The first line of the log of the test job shows what the scheduler really hands over. The second line, "shell of commit 319a8c6 found", is wrong in the logs of commit be88a3f and before: it was taken inside `$( )`, where bash lowers the exported `SHLVL` by one, so it describes a shell one level below the real one. The probe now writes to a file instead. No result depends on that line.

Now the subprocesses of a stage take over only `HOME`, `USER`, `LOGNAME` and `CCS_JOB_ID` from the submitting shell; everything else, `SHLVL` and `LANG` included, is set by `environment()` in `scripts/hc04_a01.py`. Before the first step, and again before each Snakemake call, a shell opened by Snakemake's own function must find the expected `python` and `Rscript` and load the R packages of Meltron; the job stops otherwise. The positive control runs with the variables that cause the fault.

## Pairs

The exclusions are the tables named in `config/hc04_a01_clean_pool.yaml`. The original program `scripts/hc04_a01.py` knows nothing of them and still requires its 32 pairs.

| Run | Tables | Pairs | tuning | calibration |
|---|---|---|---|---|
| finished run, `positive_control` | none | 32 | 6 | 26 |
| `drop10` | `hc04_a01_excluded_pairs.tsv` | 22 | 4 | 18 |
| `drop10_h1410` | the same and `hc04_a01_excluded_h1410.tsv` | 21 | 4 | 17 |

The role column has no "comparison" role. The 22 pairs are 4 tuning and 18 calibration pairs; H1398, the comparison pair, and H1410 are both among the 18. The 10 removed pairs are 2 tuning (L211, L289) and 8 calibration pairs.

The column `evidence` quotes the replicate identity check (`outputs/replicate_identity_qc_v1`, commit 4ffd8de). Its primary verdict is "discordant" for L134, L158 and L211 only; the other seven are "not testable". For L251 and L289 its main table shows no difference between the replicates (largest shift 0.065 and 0.034). **A supplementary analysis, done after the main result had been seen,** scored all testable breakpoints again and did find differences: L251 at HC04_D09 SV0164, allele share 0.00 in one replicate and 0.47 in the other; L289 at HC04_A05 SV0042, 0.02 and 0.97. SV0042 had been filtered out of the main table because fewer than 5 accessions do not carry it. The numbers are in `locus_fractions.tsv` of that check.

The project owner's decision date is 2026-12-31. Removing H1410 is not decided, and the check calls that pair consistent; `drop10_h1410` shows what would change.

## Read-outs, fixed before any result

Before (finished run, 32 pairs) and after are compared on the same remaining pairs. `drop10` is compared on its 22 pairs; all three runs are compared on the 21 pairs of `drop10_h1410`.

1. The share of windows with p <= 0.05 of each pair, at w25 and w50: median, SD (n - 1), maximum and number of pairs with a share >= 0.10. The share is taken over the finite p-values, separately for each of the five metrics.
2. The same for p <= 0.001.
3. k, the attainable share for both thresholds, and the observed share divided by the attainable share (median, SD, maximum). *Added after the review, before any real run.* See below.
4. The share of HC04_A01 covered by candidate regions (`candidate_union.tsv`): every pair, and median, SD and maximum.
5. For the size control: the number of complete draws n/19; minimum, median and maximum of each statistic of 1 to 3 over these draws; the number of draws below and equal to the value of `drop10`, and its rank (1 = lowest). *Rank and n/19 added after the review, before any real run.* These numbers only describe. No significance is claimed.

### Attainable share

With p = (count + 1) / (k + 1), the smallest steps of p depend on k, and k depends on the size of the pool. If p were distributed as under the null, the share of p <= x would be floor(x * (k + 1)) / (k + 1), and not x. From the background sizes of the finished run, p <= 0.001 at w25 allows at most this many background windows at or above the observed value:

| Pool | k at w25, about | Largest count | Attainable share, about |
|---|---|---|---|
| 32 pairs | 3056 | 2 | 0.00098 |
| `drop10` | 2086 | 1 | 0.00096 |
| `drop10_h1410` | 1988 | 0 | 0.00050 |

So the share of p <= 0.001 could fall by half in `drop10_h1410` from rounding alone. At w50 the largest count is 0 in all three. **A drop in the raw share alone is therefore not an improvement**; it has to be read together with observed / attainable. k and the thresholds stay as they are.

### What is compared

*Added after the review, before any real run.* Before anything is compared, `compare` requires that the windows (chromosome, id, start, end, pair) and the windows with a finite p-value of each metric are the same as in the finished run and not empty, and it stops otherwise. Counts and denominators of every pair are in `summary/pair_shares.tsv` and `summary/pair_coverage.tsv`; p-values are read back without rounding, so ties are real ties.

**The pooled share of p <= 0.05 is near 5% by construction and is not evidence of improvement.** The spread between pairs is what can change. A result without improvement is a valid result, and no read-out is added afterwards to find one. `compare` prints one table with these read-outs and writes it to `summary/comparison.tsv` in `hc04_a01_d300m_drop10_compare`.

## Size control

*The rule for the removed accessions was changed after the review, before any real run.* One seed (1 to 19, in this order) puts the 32 accessions into one random order. Each scored pair skips its own accession in this order and drops the first 10 others. The scored pairs are the 22 of `drop10` in every draw, at w25 and w50, and each of them has exactly 21 background pairs, as in `drop10`. Before the change, a pair that was itself drawn had 22. For every scored pair the file of the draw holds the dropped accessions (`removed`), the number of usable background windows and k. A draw may contain some of the 10 accessions of `drop10`.

The control compares **only with `drop10`**, not with `drop10_h1410`, whose pool is smaller by one more pair. The table therefore shows the draws only for the 22 pairs. No Meltron step runs, so the control **does not cover the candidate coverage**.

After 1200 seconds nothing new starts. Each draw is written to `summary/draws/seed_XX.tsv` as soon as it is complete, so a job killed at its limit leaves its complete draws usable. The limit depends on time only, never on a result.

**The size control is finished and is not repeated:** job 43884377 at commit 319a8c6, all 19 draws. It calls Python by its full path and computes in that process and its workers without opening a shell, so the fault above did not touch it. `compare` runs at a later commit. It accepts the draws of this one registered commit only, and only if

- the files that decide a draw are the same byte for byte, and the functions and constants that decide it have the same syntax tree (`DRAW_FILES` and `DRAW_DEFINITIONS` in `scripts/hc04_a01_rerun.py`),
- seeds, scales and the accessions dropped for every pair are the same,
- the source files still have the size, time stamp and SHA-256 that the size control recorded.

It stops otherwise. Both commits, the compared items and the SHA-256 of every draw are written to `summary/draws_provenance.json` next to the table. The test job makes the same check.

## What the smaller pool changes besides

Thresholds stay as they are. Background windows after leaving one accession out, estimated from the tables of the finished run:

| Scale | 32 pairs | drop10 | drop10_h1410 | Needed |
|---|---|---|---|---|
| w25 | about 152,800 | about 104,300 | about 99,400 | 50,000 |
| w50 | about 76,000 | about 51,700 to 51,860 | **about 49,280 to 49,450** | 50,000 |
| w75 | about 50,150 | **about 34,200** | **about 32,600** | 50,000 |

So w75 becomes diagnostic (`support_tier` FAIL) in both runs. At w50, `drop10` stays just above the limit, while **`drop10_h1410` falls below it and is diagnostic**. What the comparison says about H1410 therefore rests mainly on w25. The existing rule decides this for each pair; see `summary/C_loo_support.tsv`.

The number of neighbours k is 2% of the background, at least 1000. It falls from about 3050 to about 2090 at w25 and from about 1520 to about 1040 at w50; what this does to the share of p <= 0.001 is described under "Attainable share".

## Protection of the finished run

Every upstream file is a link of its own; folders in which stage C writes are real folders in the new output. `inputs.tsv` holds path, size and time stamp of every linked file. The job checks them, writes the SHA-256 of the files that stage C reads to `summary/input_checksums.tsv`, and compares all of it again at its end, also when the work has failed. A job killed by the scheduler cannot do that. A job stops if a link to the finished run is not a registered single file, or if Snakemake plans any rule besides the four of stage C. The real execution has the same limit through `--allowed-rules`.

`git diff f71808c..46f827a` changes more on this path than the driver and the rules compute_IS, compute_gap_qc and sliding_window: also `Snakefile` (a BLAS thread limit, active only with `parallel.single_thread_blas`, which only pair jobs set), comments in `config/config.yaml`, and `cpu.pair`. By reading, none of it changes stage C. The positive control tests it: with nothing excluded, the pools of all five scales and the KNN table, Meltron table and candidate union of one pair (H1394) must be identical to the finished run byte for byte, and the function of the size control must give the same p-values at w25 and w50.

## Jobs

| Job | Cores | Time limit | Hard cap, core-hours |
|---|---|---|---|
| finished: test jobs 43884292 and 43884371 | 4 | | 0.41 (used) |
| failed: main runs 43884375 and 43884376 | 8 | | 1.01 (used) |
| finished: size control 43884377 | 8 | | 1.13 (used) |
| test job: unit tests and positive control | 4 | 600 s | 0.67 |
| `drop10` | 8 | 1200 s | 2.67 |
| `drop10_h1410` | 8 | 1200 s | 2.67 |
| compare | 1 | 600 s | 0.17 |
| all | | | 8.72 |

The first run used 5.4 of its 16 cores on average, so the two runs get 8 cores for 16 Snakemake slots. A job that reaches its limit is stopped and has to be discussed, because a repeat would exceed the cap of 10.

```sh
bash config/dsub_submit_hc04_a01_clean_pool.sh --dry-run   # prints every dsub command, writes nothing
bash config/dsub_submit_hc04_a01_clean_pool.sh --test      # unit tests and positive control
bash config/dsub_submit_hc04_a01_clean_pool.sh --submit    # the real runs, only after the review
```

`--submit` refuses to start if one of the three output folders exists, or unless the test job has passed **at the commit that is checked out**. The test job writes `summary/PASSED.json` with its commit only if the unit tests and the positive control both ended with exit code 0 and all 18 expected results are present once and identical. Any later commit, also one that changes only text, needs a new test job. The folders of the earlier tests are kept and are not used.
