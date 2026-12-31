# Known limits of the fast backends and their checks

- While the workflow is parsed, files are checked against their records by size only; hashing the files of 301 samples is too much for the login node. A bedGraph replaced by one of the same size after `IS.tsv` was made is not noticed until the next merge, which compares SHA-256. A replaced `IS.tsv` of the same size is not noticed at all by the workflow; `covered_files(record, contents=True)` in `scripts/cworld_is_backend.py` finds it.
- `scripts/compare_numeric_outputs.py` counts a table with only a header as empty, except `*_gaps.tsv` with exactly the header of `compute_gap_qc.py`.
- The record of the merged table, `IS/SAMPLE/SAMPLE_IS.backend.json`, does not hold the hash of the program that made it. It names the commit and whether there were uncommitted changes, the size and SHA-256 of `IS.tsv`, and the SHA-256 of each chromosome's record. The merge programs (`merge_is_banded.py` and `convert_cworld_IS_to_meltron_IS.py`) are therefore known only through the commit. If the record says `uncommitted_changes: true` or has no commit, it does not tell which version of them ran. The records of the chromosomes hold the hash of `compute_is_banded.py`, and those of the gap QC and the sliding windows the hashes of their programs.

## Fast gap QC and sliding windows

What was compared

- Compared with the reference only on HC04_A01 at 4 kb (64 samples) and on small made-up chromosomes, on aarch64 with numpy 1.26.4 and h5py 3.16.0, with the files this pipeline writes. The coverage is a floating-point sum whose grouping numpy may choose differently on another platform; repeat the comparison there. See `round2_gap_window_report.md`.
- ln(O/E) comes from our pipeline as canonical CSR. COO and CSR files with duplicate coordinates were tested only with made-up data. A CSC file that is not canonical is refused: `check_symmetric_oe` of the reference changes the arrays it is given, and the reference then reads invalid memory.
- Very short chromosomes: a chromosome with fewer bins than about half a window has no window, so neither backend writes HDF5 files (w25: none for 11 bins, one window for 12), while the rules may expect them. Do not run such chromosomes, or leave out the large window scales. This behaviour is the reference's and was not changed.
- A chromosome with zero bins (not one with bins but no pixels, which is fine) is an error in both steps. The fast sliding windows look at all chromosomes first and say `the ln(O/E) matrix is empty (0 x 0 bins)`. The fast gap QC goes chromosome by chromosome: if the empty one follows a normal one, it ends with the unclear message `need at least one array to concatenate`, which names no chromosome, and leaves the tables of the first chromosome and one record that names only them, without `.done`. The run has failed and nothing uses these tables. Look for a chromosome without bins in the balanced `.cool` files. The reference fails there too and also leaves the first tables.
- No gap table of HC04_A01 has only a header. That case was tested with made-up data; `compare_numeric_outputs.py` accepts it only if the window QC table beside it, when there is one, has no gaps either.
- That check compares the number of rows of a gap table with the sum of `n_gaps` in the window QC table beside it. A gap table alone, or beside a QC table with only a header, is not checked, and equal wrong numbers in both tables are not noticed. Compare both kinds of tables, as the full comparison does.

Checks at the start

- The same as above holds for their records, `window_scales/r*/SCALE/logs/{gap_qc,windows}/SAMPLE.backend.json`: while the workflow is parsed only names and sizes are compared. A file overwritten by one of the same size is not noticed. `covered_files(scale_dir, step, sample, contents=True)` in `scripts/window_backend.py` compares SHA-256.
- An interrupted run can be repeated in the same folder only while `.done` is absent. If `.done` is there and a recorded file is missing or has another size, the folder is refused; keep it and use a new output folder.
- Stopping and killing the programs, and errors while renaming and flushing, were tested. Loss of power, a disk that is really full and the loss of a node were not.

Two runs in one output folder (forbidden; this is what the lock does not cover)

- The lock (`flock` on files in `.window_locks`) was tested on `/share/home` between two compute nodes. On another file system, or where it is mounted without shared locks, test it again: `flock` may then work only within one node. The programs cannot notice that by themselves: two nodes would both get the lock, and results could be mixed without a message. Until it is tested, let only one node write to a target.
- The reference programs take no lock, since that would change the default. A reference run refuses a folder in which a fast program has started, and a fast program refuses a folder with results of the reference. What remains: a reference job that has started but not yet made a file is not visible. For gap QC the log of the reference rule is seen, so only the moment before it is open; for the sliding windows both backends use the same log path, so the gap lasts until the first HDF5 file appears. A reference job that is already running also does not look again. If it then replaces files of a fast program by files of the same size, the record and `.done` stay and the usual check passes; only SHA-256 (`contents=True`) shows it.
- A fast program that is refused in a folder of the reference has already left its lock file there, so afterwards the reference may refuse the folder too. Use a new output folder for each workflow and each backend. Do not delete lock files, and do not use `--nolock` to get past a conflict.
- Snakemake deletes the declared outputs of a job before it starts and after it fails, without looking at the lock. A second workflow in the same folder can therefore delete files of the first one. A later start then finds files missing and makes them again or refuses the folder.
- If a node is lost, the file server may keep its lock for a while. The message then names a process that no longer exists. Use a new output folder; do not delete the lock file, or two programs could each hold a lock of their own.

Other

- One job of the fast gap QC makes the tables of all window scales of a sample. If the table of one scale is missing, all scales of that sample are made again, and Snakemake then repeats their later steps.
- The fast sliding windows keep the four HDF5 files of one chromosome in memory until they are written, about 0.2 GB for 120 Mb at 4 kb.
- A program killed from outside may leave hidden files `.NAME.tmp.PID` in the folders of the results. No program reads them.
- `jupyter/window_comparison_visualization.ipynb` and `jupyter/gap_example.ipynb` use older keys, paths and column names and need to be adapted for the results of either backend.
- Compute nodes differ: agent-ARM-35 has no git, agent-ARM-40 has. On a node without git, 25 tests in `test/benchmark_p0` fail or cannot start; compare the names of the failed tests before and after a change, not only their number.
