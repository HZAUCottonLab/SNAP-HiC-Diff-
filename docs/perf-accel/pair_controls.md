# Three pair controls with 4 cores

Written on 2026-12-30, before any of the three jobs was submitted. The question: does a pair job give the same files with 4 cores, 20 GB and one BLAS thread per process as r2 did with 12 cores, at a lower charge? One pair, L158_rep1_vs_rep2, passed before (job 43877805).

## Choice

From the 32 pairs finished in r2, by the scheduler records at the end of their logs:

| Role | Pair | 12-core wall | Peak | CPU user + system | Node |
|---|---|---|---|---|---|
| highest peak memory | L319_rep1_vs_rep2 | 1104 s | 15399 MB | 1577 + 519 s | agent-ARM-11 |
| longest wall time | H1409_rep1_vs_rep2 | 3027 s | 15352 MB | 1589 + 1982 s | agent-ARM-35 |
| two different accessions: none exists; next-longest wall time instead | L227_rep1_vs_rep2 | 1341 s | 15360 MB | 1645 + 697 s | agent-ARM-10 |
| median of the 32 pairs | | 1170 s | | 1549.5 + 600 s | |

All 32 pairs of r2 compare two replicates of one accession. The coordinator chose the substitute for the third role; **pairs of two different accessions are not tested here.** The peaks of the 32 pairs lie between 15330 and 15399 MB, so the first role hardly sets its pair apart.

## H1409 ran on a busy node

Its user CPU time is that of the others (1589 s; range 1425 to 1743 s). Its system time is three times the median, and its steps waited: the 100 kb windows of H1409_rep2 took 327 s for 50 s of CPU, those of L227_rep1 150 s for 47 s. No other pair ran on that node. The 3027 s therefore describe the node and not the pair, and the median of the 32 pairs replaces them in the criteria.

## Settings

As in job 43877805: 4 cores, 20 GB, `parallel.single_thread_blas: true`, `hictk.threads: 12` as in r2, a new output root per pair, inputs copied from r2. With that option every rule command gets one BLAS/OpenMP thread per process; in r2, with 12 cores, Snakemake gave each rule command as many as the rule has threads, up to 12. The three jobs are independent. Time limits: 3000 s, but 5400 s for H1409, so that a slow node does not end the job for no good reason. Worst case 12.67 core-hours. Each job is sent to a node of its own with free cores: L319 to agent-ARM-28, H1409 to agent-ARM-40, L227 to agent-ARM-41.

## Criteria, for every pair

1. All 86 files expected from the rules are there and identical to r2 (`scripts/compare_numeric_outputs.py`).
2. Peak memory of the job at most 18000 MB, and no kill.
3. Wall time of the workflow at most 1.5 times the 12-core wall time: 1656 s (L319), 1755 s (H1409, from the median), 2011.5 s (L227).
4. Charge of the whole job, comparison included, at least 40% below 12 cores times the same wall time: at most 2.208, 2.340 and 2.682 core-hours.

`summary/PAIR.json` holds the verdict from inside the job, where the peak is sampled. After the job has ended, `python scripts/perf_accel_stage_a.py judge --top outputs/perf_accel_round1` writes `summary/PAIR.final.json` with the scheduler's peak, run time and exit code; that one decides.

## Does the work depend on the content?

Partly. No significance test adds or skips windows. But `compute_window_pair_covariates.py` keeps only the windows with status PASS in **both** samples, and the smoothed-window and Tracy-Widom comparisons run on those windows alone. PASS depends on the matrix: gaps, NaN density, and a cut at the 20th percentile of coverage and of nonzero pixels within each sample. The four pairs tested or chosen have 4772 to 5011 such windows at 25 bins. Two different accessions can share fewer of them, which means less comparison work, never more than the PASS windows of one sample. Two further, smaller effects of content: a window with too few shared pixels stops early, and filling gaps takes longer where there are more gaps.

Peak memory does not depend on the pair. It comes from `compute_gap_qc.py`, which handles one sample at a time and holds the chromosome as a dense matrix twice; chromosome length sets it, and the number of nonzero pixels adds a little.

## Longer chromosomes (estimate, not measured)

The 4 kb raw matrices give these lengths: HC04_A06 128.2 Mb, A08 126.4 Mb, A11 124.3 Mb, A01 119.5 Mb; all others are shorter than A01. Two dense copies of 8-byte numbers take 13.6 GiB for A01 (29877 bins) and 15.3 GiB for A06 (32056 bins). Starting from the highest peak of r2, 15399 MB, that gives about 17.5 GB for A06, or 17.7 GB if everything grows with the square of the length. So 20 GB should suffice for every HC04 chromosome, but with only about 12% to spare on A06. The estimate holds for one chromosome per job at 300 million cis contacts; matrices that were not thinned have more nonzero pixels and may need an estimated 0.5 to 1 GB more. A peak of 20 GB would be reached at about 136 Mb. Measure one A06 pair before running many.

## Results

All three jobs ended on 2026-12-30 with exit code 0 and met every criterion (`judge`, `outputs/perf_accel_round1/pair_controls/summary/*.final.json`). Peak and charge are the scheduler's; the charge covers the whole job, comparison included.

| Pair | Job | Identical files | Peak | Workflow wall | 12-core reference wall | Charge | 12-core charge | Charge saved |
|---|---|---|---|---|---|---|---|---|
| L319_rep1_vs_rep2 | 43878498 | 86/86 | 15344 MB | 1017.7 s | 1104 s | 1.541 core-hours | 3.680 | 58% |
| H1409_rep1_vs_rep2 | 43878499 | 86/86 | 15315 MB | 1140.8 s | 1170 s (median) | 1.766 core-hours | 3.900 | 55% |
| L227_rep1_vs_rep2 | 43878500 | 86/86 | 15285 MB | 1267.5 s | 1341 s | 1.906 core-hours | 4.470 | 57% |

The 12-core reference is the run time of the whole r2 job, on nodes that several pair jobs shared; the controls had nodes of their own choice. The wall times therefore do not show that 4 cores are faster. Pairs of two different accessions and chromosomes longer than HC04_A01 remain untested.
