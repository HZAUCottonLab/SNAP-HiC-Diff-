# Upstream provenance

- Project: Meltron, https://github.com/pombo-lab/Meltron
- License: MIT (see `LICENSE`)
- Commit: `ad3461e8c1c7c9baeb0df48bf33121aabfbf7e0c` (2021-11-26), the same commit
  that the `env/Meltron` submodule points to
- Source file: `command_line_apps/Meltron.R`

| File | SHA-256 of the verbatim upstream copy |
|---|---|
| `Meltron.R` | `91ffa7a1e377cd5bced8a3199d5abb9fcab652795d7bbc71b69331ab5d7e9bd9` |
| `LICENSE` | `0c3b3aa73e1651591d6d016f49a3c7c276359b27335b7772ba9185be67fb3195` |

The pipeline runs the copy in this directory. The `env/Meltron` submodule stays
only as a record of where the code came from and does not have to be initialized.

## Local changes

`Meltron.R` was committed unchanged first, so `git log -p` on the file shows the
exact patch. `LICENSE` is unchanged.

1. `--cores` takes effect. Upstream read `parser$cores`, which is always `NULL`.
2. Intervals are half-open. An end that already lies on a bin edge no longer gains
   one bin. Coordinates are numeric and written without exponents. Intervals that
   break `0 <= start < end` are an error.
3. `--n-tests` is required and fixes the Bonferroni term. Upstream used the number
   of supplied intervals, so scores changed with the pre-filter. With no intervals
   or no tests, the output has a header and no rows.
4. The one-sided KS p-value is the asymptotic one, computed as `-log10(p)`. Scores
   stay finite and are never below 0. Upstream switched to the exact test when
   `m * n < 10000`, so small intervals score slightly differently.
5. Rows are looked up by key instead of scanning the whole table per interval.

The score is a descriptive filter, not a p-value: the KS test treats nested scales
and overlapping bins as independent values.
