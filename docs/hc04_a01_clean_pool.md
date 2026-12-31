# HC04_A01 calibration without 10 accessions

Written on 2026-12-31, before any of the real runs was submitted. In 10 cotton accessions the two replicates carry different large inversions, so their differences are not pure noise. The project owner decided to take these pairs out of the background pool and the calibration list. Only stage C (`final`: pool, leave-one-accession-out KNN, Meltron, candidate union, summary) is computed again. Everything upstream comes from the finished run `outputs/hc04_a01_d300m_upstream_cal_r2` (commit f71808c), which is only read.

## Pairs

The exclusions are the tables named in `config/hc04_a01_clean_pool.yaml`. The original program `scripts/hc04_a01.py` knows nothing of them and still requires its 32 pairs.

| Run | Tables | Pairs | tuning | calibration |
|---|---|---|---|---|
| finished run, `positive_control` | none | 32 | 6 | 26 |
| `drop10` | `hc04_a01_excluded_pairs.tsv` | 22 | 4 | 18 |
| `drop10_h1410` | the same and `hc04_a01_excluded_h1410.tsv` | 21 | 4 | 17 |

The role column has no "comparison" role. H1398, the comparison pair, is listed there as calibration: 18 = 17 calibration pairs + H1398. The 10 removed pairs are 2 tuning (L211, L289) and 8 calibration pairs.

The column `evidence` quotes the replicate identity check (`outputs/replicate_identity_qc_v1`, commit 4ffd8de). Its primary verdict is "discordant" for L134, L158 and L211 only; the other seven are "not testable". For L251 and L289 it shows no difference between the replicates (largest shift 0.065 and 0.034), so their removal rests on the owner's decision and not on this check. The owner's decision date was not recorded; `decision_date` is the day this work was ordered. Removing H1410 is not decided, and the check calls that pair consistent; `drop10_h1410` shows what would change.

## Read-outs, fixed before any result

Before (finished run, 32 pairs) and after are compared on the same remaining pairs. `drop10` is compared on its 22 pairs; all three runs are compared on the 21 pairs of `drop10_h1410`.

1. The share of windows with p <= 0.05 of each pair, at w25 and w50: median, SD (n - 1), maximum and number of pairs with a share >= 0.10. The share is taken over the finite p-values, separately for each of the five metrics.
2. The same for p <= 0.001.
3. The share of HC04_A01 covered by candidate regions (`candidate_union.tsv`): every pair, and median, SD and maximum.
4. For the size control: minimum, median and maximum of each statistic of 1 and 2 over the random draws, and the number of draws below and equal to the value of `drop10`.

**The pooled share of p <= 0.05 is near 5% by construction and is not evidence of improvement.** The spread between pairs is what can change. A result without improvement is a valid result, and no read-out is added afterwards to find one. `compare` prints one table with exactly these read-outs and writes it to `summary/comparison.tsv` in the folder of the size control.

## Size control

Each draw removes 10 accessions at random from the 32 (seeds 1 to 19, in this order) and gives the KNN p-values at w25 and w50. The scored pairs are the 22 of `drop10` in every draw, always without their own accession in the background, so that only the background differs. If a scored pair was itself drawn out, 22 pairs are left as its background instead of 21. A draw may contain some of the 10 removed accessions; `summary/draws.tsv` lists them. No Meltron step runs, so there is no control for the coverage. After 1200 seconds nothing new starts, and a draw that is not complete by then is left out as a whole. That limit depends on time only, never on a result.

## What the smaller pool changes besides

Thresholds stay as they are. Background windows after leaving one accession out, estimated from the tables of the finished run:

| Scale | 32 pairs | drop10 | drop10_h1410 | Needed |
|---|---|---|---|---|
| w25 | about 152,800 | about 104,300 | about 99,400 | 50,000 |
| w50 | about 76,000 | about 51,800 | **about 49,400** | 50,000 |
| w75 | about 50,150 | **about 34,200** | **about 32,600** | 50,000 |

So w75 becomes diagnostic (`support_tier` FAIL) in both runs, and **w50 does so as well in `drop10_h1410`**. The existing rule decides this for each pair; see `summary/C_loo_support.tsv`.

The number of neighbours k is 2% of the background, at least 1000. It falls from about 3050 to about 2090 at w25 and from about 1520 to about 1040 at w50. With p = (count + 1) / (k + 1), p <= 0.001 then allows at most 1 background window instead of 2 above the observed value at w25, and none at w50 before and after. The share of p <= 0.001 at w25 therefore changes a little through k alone; the size control shows by how much.

## Protection of the finished run

Every upstream file is a link of its own; folders in which stage C writes are real folders in the new output. `inputs.tsv` holds path, size and time stamp of every linked file. The job checks them, writes the SHA-256 of the files that stage C reads to `summary/input_checksums.tsv`, and compares all of it again at its end. It stops if a link to the finished run is not a registered single file, or if Snakemake plans any rule besides the four of stage C.

`git diff f71808c..46f827a` changes more on this path than the driver and the rules compute_IS, compute_gap_qc and sliding_window: also `Snakefile` (a BLAS thread limit, active only with `parallel.single_thread_blas`, which only pair jobs set), comments in `config/config.yaml`, and `cpu.pair`. By reading, none of it changes stage C. The positive control tests it: with nothing excluded, the pools of all five scales and the KNN table, Meltron table and candidate union of one pair (H1394) must be identical to the finished run byte for byte, and the function of the size control must give the same p-values at w25 and w50.

## Jobs

| Job | Cores | Time limit | Hard cap, core-hours |
|---|---|---|---|
| unit tests and positive control | 4 | 900 s | 1.00 |
| `drop10` | 8 | 1200 s | 2.67 |
| `drop10_h1410` | 8 | 1200 s | 2.67 |
| size control | 8 | 1500 s | 3.33 |
| compare | 1 | 600 s | 0.17 |
| all | | | 9.83 |

The first run used 5.4 of its 16 cores on average, so the two runs get 8 cores for 16 Snakemake slots. A job that reaches its limit is stopped and has to be discussed, because a repeat would exceed the cap of 10.

```sh
bash config/dsub_submit_hc04_a01_clean_pool.sh --dry-run   # prints every dsub command, writes nothing
bash config/dsub_submit_hc04_a01_clean_pool.sh --test      # unit tests and positive control
bash config/dsub_submit_hc04_a01_clean_pool.sh --submit    # the real runs, only after the review
```

`--submit` refuses to start unless the positive control has passed and none of the three output folders exists.
