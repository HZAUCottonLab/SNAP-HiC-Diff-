# Known limits of the fast backends and their checks

- While the workflow is parsed, files are checked against their records by size only; hashing the files of 301 samples is too much for the login node. A bedGraph replaced by one of the same size after `IS.tsv` was made is not noticed until the next merge, which compares SHA-256. A replaced `IS.tsv` of the same size is not noticed at all by the workflow; `covered_files(record, contents=True)` in `scripts/cworld_is_backend.py` finds it.
- `scripts/compare_numeric_outputs.py` counts a table with only a header as empty, except `*_gaps.tsv` with exactly the header of `compute_gap_qc.py`.

## Fast gap QC and sliding windows

- The same holds for their records, `window_scales/r*/SCALE/logs/{gap_qc,windows}/SAMPLE.backend.json`: while the workflow is parsed only names and sizes are compared. `covered_files(scale_dir, step, sample, contents=True)` in `scripts/window_backend.py` compares SHA-256.
- One job of the fast gap QC makes the tables of all window scales of a sample. If the table of one scale is missing, all scales of that sample are made again, and Snakemake then repeats their later steps.
- The fast sliding windows keep the four HDF5 files of one chromosome in memory until they are written, about 0.2 GB for 120 Mb at 4 kb.
- A program killed from outside may leave hidden files `.NAME.tmp.PID` in the folders of the results. No program reads them.
- Compared with the reference only on HC04_A01 at 4 kb, on aarch64 with numpy 1.26.4 and h5py 3.16.0. The coverage is a floating-point sum whose grouping numpy may choose differently on another platform; repeat the comparison there. See `round2_gap_window_report.md`.
- Compute nodes differ: agent-ARM-35 has no git, agent-ARM-40 has. On a node without git, 25 tests in `test/benchmark_p0` fail or cannot start; compare the names of the failed tests before and after a change, not only their number.
