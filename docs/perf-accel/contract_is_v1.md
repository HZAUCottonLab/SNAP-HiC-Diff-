# Insulation score, banded backend: contract v1

Contract id: `cworld-is-v1`. Frozen on 2026-12-30, before the kernel was written.

The reference is the rule `compute_IS_chrom` as it stands at f71808c: `scripts/convert_cool_to_cworld.py`
followed by `env/cworld-dekker/scripts/perl/matrix2insulation.pl` (Perl 5.32.1), once per distance, and then
`merge_IS`. The banded backend is accepted only if its files equal those of the reference **byte for byte**.
There is no tolerance. A change to any rule below needs a new contract id and a new full comparison.

## 1. What must be equal

| Output | Rule |
|---|---|
| ten `{sample}__{chrom}--is*--*.insulation.bedGraph` | same names; every data row, all four columns, same order, same line ends |
| first line of each bedGraph | same text, except the output path inside `name='...'` and `description='...'` |
| `{sample}__{chrom}.is_manifest.tsv` | identical bytes: ten rows, distances in the configured order, `distance<TAB>file name` |
| `IS/{sample}/{sample}_IS.tsv` | identical bytes; written by the unchanged `merge_IS` rule |

The banded backend does **not** write `.insulation` (raw score, delta, delta square), `.insulation.boundaries`,
`.insulation.boundaries.bed` or the `.log` table. Nothing in the workflow reads them. Whoever needs them must use
the reference backend, in its own output folder.

## 2. Input

1. Open the balanced cooler with `cooler.Cooler`; the bin size must equal the configured resolution.
2. Read `clr.matrix(balance=True)` as dense float64, in row blocks. Each block holds the rows `s..e-1` and the
   columns `s..e-1+2*w_max`. cooler then computes `count * (weight_row * weight_column)` as in the full read.
   Only the upper band, offsets 0 to `2*w_max`, is kept.
3. NaN becomes 0.
4. Bins must start at `i * resolution` and be `resolution` wide; only the last one may be shorter.

## 3. Numbers

For a cell value `v` of the band:

    v = 0                              ->  0
    otherwise                          ->  float("%.8f" % float("%.6g" % v))

`float` is correctly rounded (C `strtod`). This was measured, not assumed: job 43877694 passed 129,575 decimal texts
through the real Perl of the CWorld environment, among them 10,801 for which Perl's documented digit accumulation
and `strtod` give different bits. Perl agreed with `strtod` on all of them, before and after the `%.8f` step, and
printed every number as `%.15g`. `test/cworld_is/check_perl_numbers.py` repeats the measurement.

CWorld skips `%.8f` for texts that are plain integers. `%.6g` writes integers only below 1e6, where the step
changes nothing, so the rule needs no exception.

## 4. Score of one distance

`N` is the number of bins, `r` the resolution, `d` the distance, `ids = d // ids_divisor`.

- `w = max(2, ceil((d - 1) / r))`. The 1 is CWorld's header size (r + 1) minus its header spacing (r).
- `k = ceil(ids / r)`, plus 1 if odd.
- File name: `--is{w*r+1}--nt0--ids{k*r+1}--ss1--immean`.
- Bins `y` with `w <= y < N - w` have a score; all others are `NA`.
- The box of `y` holds the `w*w` cells in rows `y-w .. y-1` and columns `y+1 .. y+w`. Zeros, masked bins
  included, count as data.
- `raw[y]`: sort the box ascending, add the values one after another starting from 0, divide by `w*w`.
- `m`: the same operation (sort ascending, add one after another, divide by the count) over all `raw[y]`.
- `score[y] = log(raw[y] / m) / log(2)` with the C library's `log`; `NA` if `raw[y]` or `m` is 0.
- Text: `%.15g`. Rows are `chrom<TAB>start<TAB>end<TAB>score`, one for each of the N bins.

Not allowed: prefix sums, `np.sum` (pairwise summation), compensated sums, fast-math, float32, `np.log`.
Memory stays bounded: boxes are built for a limited number of bins at a time.

## 5. Failures

The backend must fail wherever the reference fails, with exit code 1 and a message, and must then leave no
manifest, no bedGraph and no record behind. All ten distances are computed and checked before anything is written.

Same outcome as the reference:

- the bin size is not the expected one, the chromosome is unknown, or the cooler has no weights;
- `w > N` or `k > N`;
- `N <= 2w`: no bin has a complete box;
- every score is `NA`, for example a matrix of zeros;
- no boundary is found, or no boundary has a directionality. CWorld averages both lists and dies when one of
  them is empty, and it writes the bedGraph only afterwards. The backend therefore runs CWorld's boundary search
  (delta of the mean left and mean right differences over `k/2` bins, sign changes, valley strength above 0) and
  uses it only for this decision.

Stricter than the reference, on purpose:

- a negative or infinite value inside the band. Neither occurs in a balanced count matrix;
- a chromosome name with characters other than letters, digits, `_` and `.`, which CWorld's header parser may split;
- bins that break rule 2.4;
- more cells within reach of one distance than CWorld accepts (400 million);
- output files of the reference backend beside the requested output.

## 6. Choosing the backend, and mixing

- `meltron.cworld_is.backend`: `reference` or `banded`. A missing key means `reference`; any other value is an error.
  The default stays `reference`.
- The text of the reference rule (input, params, shell) does not change, and neither does the plan of a default run.
- Snakemake may run with `--rerun-triggers mtime`. Changing the backend inside an existing output folder would then
  silently keep the old files. The workflow therefore stops while it is being parsed when
  - the backend is `banded` and the output folder holds a manifest or an `IS.tsv` without a banded record;
  - the backend is `reference` and the output folder holds a banded record.

  The remedy is a new output folder.

## 7. Record

Beside each manifest the banded backend writes `{sample}__{chrom}.backend.json`: backend, contract id, commit and
cleanliness of the code (`scripts/code_provenance.py`), SHA-256 of the script and of the input cooler, resolution,
distances, `w` and `k` of each distance, versions of Python, NumPy and cooler, machine, and the SHA-256 of the data
rows of each bedGraph. It is written after the bedGraphs and before the manifest.

**No record means the source is unverified. It does not prove that the reference made the files.** Old results get
no record afterwards.

## 8. Evidence required before the backend may be recommended

1. Synthetic matrices against the real Perl: all-zero rows, consecutive masked bins, first and last bins, integers,
   values above 1, 4.9e-9 / 5.0e-9 / 5.1e-9, `%.6g` midpoints, negative zero, no boundary, `N` just above `2w`,
   an incomplete last bin, fewer than 20,000 headers.
2. Three real crops of 3,000 bins (start, mask-dense region, end of HC04_A01), all ten distances, real Perl.
3. One full HC04_A01 sample against its r2 result: at least 50 times faster, at most 5 GB.
4. The other 62 r2 samples, by the independent reviewer.

A difference that cannot be explained stops the work. The contract is not relaxed to fit the code.
