# Gap QC and sliding windows, fast backends: contract v2

Contract id: `gap-window-v2`. Frozen on 2026-12-30, before the full comparison of this version.

Changes since `gap-window-v1` (in git at e8113b9), all from the review in `review_round2_codex.md`; no rule for a
number of the pipeline's own files changed:

- which stored formats are accepted, and in what order duplicates are summed (4.1);
- an empty matrix is an error (4.6);
- one writer at a time for each target, `.done` made by the program under that lock, and `reference` also refuses a
  folder in which a fast program has only started (5);
- header-only gap tables are checked against `n_gaps` (6).

Records of v1 are not accepted; those results need a new output folder.

The references are `scripts/compute_gap_qc.py` and `scripts/sliding_window.py` as they stand at 18b11f1. They stay
unchanged and stay the default. There is no tolerance anywhere in this contract: if a value cannot be reproduced bit
for bit, the work stops and the size of the difference is reported. A change to any rule below needs a new contract id
and a new full comparison.

Equality is a requirement for every input. It has been tested on small made-up chromosomes and on HC04_A01 at 4 kb with
the files our pipeline writes (canonical CSR for ln(O/E)), on aarch64 with numpy 1.26.4. It is not proven for other
chromosomes, resolutions, input formats or platforms.

## 1. Where the time goes today

HC04_A01 at 4 kb (29,877 bins), sample L319_rep1, unchanged `sliding_window.py`, 4 cores; jobs 43879289 and 43879290.

| Phase | w25 wall / CPU (s) | w125 wall / CPU (s) |
|---|---|---|
| imports | 3.9 / 0.8 | 3.9 / 0.8 |
| load ln(O/E), check symmetry, expand to 29,877 x 29,877 | 1.3 / 1.3 | 1.3 / 1.3 |
| all windows, 4 processes | 4.4 / 10.7 | 4.6 / 12 |
| write four HDF5 files | **124.4 / 23.7** | **25.0 / 12.0** |

- Writing takes about 90 % (w25) and 70 % (w125) of the wall time, most of it without using the CPU. HDF5 sends
  every header and chunk to the shared file system on its own: 242,271 write calls for 146 MB (w25), 75,472 for
  218 MB (w125).
- The same gaussian file built in memory and written in one piece takes 4.4 s instead of 33.4 s (w25) and 2.6 s
  instead of 6.0 s (w125), at the same compression and size. The compression level hardly matters (w125: 2.45 s with
  gzip 1, 2.61 s with gzip 4).
- One process without the dense chromosome needs 4.6 s (w25) and 5.2 s (w125) for all windows, about as long as four
  processes, which first have to copy 3.6 GB to disk and read it back.
- Memory is the dense float32 chromosome, 3.6 GB. In gap QC it is a dense float64 chromosome, 7.1 GB, held twice for
  a moment (`toarray().astype(np.float64)`), and every scale reads and expands it again.

## 2. What must be equal

| Output | Rule |
|---|---|
| `{sample}__{chrom}_gaps.tsv`, `{sample}__{chrom}_window_qc.tsv` | identical bytes |
| `{sample}__{chrom}_{ln_oe,gap_filled,zscore,gaussian}.h5` | same names; same groups `w%06d`; in each the datasets `matrix`, `window_start`, `window_end` with the same shape, type and attributes; values identical bit for bit, positions of NaN and signs of zeros included |
| a chromosome without any window | no file, as today |

HDF5 container bytes may differ, for instance the position of a chunk in the file. The fast backend keeps gzip level 4
and h5py's chunk shapes, so that readers need the same filters and read the same pieces. `ln_oe` stays: the heatmaps of
significant windows read it.

Log texts and benchmark files are not part of the contract.

### Readers checked

| Reader | What it reads |
|---|---|
| `scripts/compare_gaussian_smoothed_windows.py` `load_window_matrix` | gaussian: `f["w%06d"]["matrix"][:]`, one opening per window |
| `scripts/plot_knn_significant_heatmap.py` `_load_h5_matrix` | ln_oe and gaussian, the same access |
| `scripts/compare_numeric_outputs.py` | every object, attribute and value |
| `jupyter/h1398_a11_breakpoint_explorer.ipynb`, `window_comparison_visualization.ipynb`, `windows_normalize.ipynb` | `h5py.File(path, "r")` |
| `scripts/compute_window_pair_covariates.py` | window QC table |
| `scripts/sliding_window.py`, `scripts/plot_locus_heatmap.py`, `scripts/detect_breakpoint_by_nan_density.py`, `gap_example.ipynb` | gap table |

`rules/window_compare.smk`, `rules/locus_heatmap.smk` and `scripts/perf_accel_stage_a.py` only name the files.

## 3. Gap QC

One process reads the balanced chromosome once and serves every window scale.

1. Values are `cooler.matrix(balance=True, sparse=True)`, the same call as today. Adding them to a zero array turns
   -0.0 into 0.0; a pixel that is not stored is 0.0; a stored pixel of a masked bin is NaN.
2. Coverage of a bin is `np.nansum` over its whole dense row, zeros included. numpy adds in pairs, so the result depends
   on the length of the row and on where the zeros are. The row is therefore expanded in full (in blocks of rows) and
   the same function is called. A sum over the stored values only would be another number.
3. Gap bins of a window: `detect_gaps_in_window` of the reference is called with the bins of that window. It keeps the
   unstable `np.argsort(signal)[::-1]` and the first maximum of `np.argmax`; with ties, any other sort selects other
   bins. Fewer than 10 bins, constant or zero signal: no gaps.
4. `raw_sum_cpm` is `np.nanmean` over the upper triangle (k = 1) in row-major order; `nz_frac` counts finite nonzero
   pixels; `bad_bin_frac` is gaps / bins.
5. Internal breakpoint: as `detect_breakpoint_by_nan_density`, first maximum of the 5 x 5 zero-or-NaN fraction with gap
   bins left out, then the fraction in rows > K, columns < K.
6. Windows, thresholds, the order in which a later failure overrides an earlier one, the text of `fail_reason`, columns,
   order of rows and number format are those of the reference. The last window ends at the true chromosome end.

## 4. Sliding windows

One process for each sample and scale; only a stretch of the diagonal is dense at any time.

1. Duplicate entries are summed as `densify_ln_oe` does: in the order in which `tocoo()` gives them, before any other
   conversion, in the stored type. Only a CSR matrix that is already canonical is used directly. A CSC matrix that is not
   canonical is refused: there the reference reads invalid memory, because `check_symmetric_oe` changes the arrays that
   `densify_ln_oe` reads next, so no result exists to be equal to. A missing entry is NaN; a stored 0.0 is an observation
   (O/E = 1) and stays 0.0. Both triangles have to agree, tested by `check_symmetric_oe` on the whole chromosome.
2. Pixels with |i - j| <= 1 are NaN before anything else.
3. Gap runs are classified on the whole chromosome, not per window. Here the last window ends at `bins * resolution`, not
   at the true chromosome end.
4. The stages call the reference's own `fill_gaps_classified`, `global_robust_zscore` and `normalized_gaussian`. This
   keeps the strict row-major choice among equally near sources and every conversion between float32 and float64.
5. `matrix` is float32; `window_start` and `window_end` are int64 scalars.
6. A matrix of 0 x 0 bins is an error, as in the reference. It is found before anything is published: no HDF5 file, no
   record, no `.done`.

No `fastmath`, no parallel numerical loops, no approximation.

## 5. Choice of backend, records and interrupted runs

- `gap_qc.backend` and `sliding_window.backend` in the configuration are `reference` (also when absent) or `fast`,
  independently of each other. Every other value and every other key in these sections is an error. With the default,
  the Snakemake plan and the outputs are those of 18b11f1.
- An output folder never holds results of both backends of a step. The fast programs describe their files in
  `{scale}/logs/gap_qc/{sample}.backend.json` and `{scale}/logs/windows/{sample}.backend.json`, outside the folder of the
  results: contract, code version, SHA-256 of scripts and inputs, parameters, and name, size and SHA-256 of each file,
  for each chromosome.
- `reference` refuses a folder with any such record of the step. `fast` refuses any result that no valid record names
  with its size.
- Files are written completely under a hidden name in the same folder, flushed to disk and then renamed. Order: remove
  the old files of the chromosome, publish the record, publish the files. A file under its final name is therefore
  always complete and always named by a record; a killed run can be repeated in the same folder as long as `.done` is
  absent. (Tested by stopping or killing the programs; not tested: loss of power, a full disk.)
- One writer for each target. A fast program holds an exclusive `flock` on
  `{scale root}/.window_locks/gap_qc__{sample}.lock` (all scales of the sample) or
  `sliding_window__{sample}__{scale}.lock`, from before the check of the folder until `.done` exists. A second process does
  not wait; it ends with an error that names the first one (host, process, job, start). The system ends the lock with
  the process, also after SIGKILL; the files stay and are never deleted. Different samples do not touch each other.
- `.done` is made by the fast program, still under the lock, after every recorded file has been found with its size. The
  rule only checks that it exists. With `reference` the rule makes it, as before. Beside a `.done` file every
  recorded file has to exist.
- `reference` also refuses a folder with a lock file of the step, so it notices a fast program that has not published
  anything yet. The reference programs themselves take no lock, because that would change the default. What this leaves
  open is described in `known_limits.md`; runs that overlap in one output folder remain forbidden.
- `checkpoint sliding_window`, its output and `rule sliding_window_h5` stay as they are. Nothing asks for the
  checkpoint `compute_gap_qc` by name, so in fast mode an ordinary rule makes the same files for all scales of a sample.

## 6. Acceptance

1. Tests on small made-up chromosomes against the reference programs: duplicate entries that cancel, an empty matrix,
   ties, windows without any value, no gaps, gaps at both chromosome ends, incomplete last window, stored zeros,
   chromosomes of a few bins, interrupted writes, choice of backend, two writers of one target.
2. HC04_A01, all 64 samples x 5 scales against run r2: 0 of 1,920 files differ. The rows of every gap table are as many as
   the sum of `n_gaps` in its window QC table, so that a table with only a header is known to be right.
3. One pair job with 4 cores and both fast steps against r2, all 86 files of the pair: 0 differ.
