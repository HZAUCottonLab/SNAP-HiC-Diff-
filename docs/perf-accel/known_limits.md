# Known limits of the banded insulation backend and its checks

- While the workflow is parsed, files are checked against their records by size only; hashing the files of 301 samples is too much for the login node. A bedGraph replaced by one of the same size after `IS.tsv` was made is not noticed until the next merge, which compares SHA-256. A replaced `IS.tsv` of the same size is not noticed at all by the workflow; `covered_files(record, contents=True)` in `scripts/cworld_is_backend.py` finds it.
- `scripts/compare_numeric_outputs.py` rejects a legal gap table that has only a header. That file is not among the 86 of the pair comparison.
