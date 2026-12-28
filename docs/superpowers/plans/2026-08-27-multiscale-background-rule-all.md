# Multiscale Background Rule-All Implementation Plan


> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Configure the five validated 4 kb KNN backgrounds, expand all window-dependent analysis into five scale-qualified branches in one Snakemake DAG, aggregate their candidates, and complete the repository's full `rule all` through one dsub submission.

**Architecture:** A small configuration module derives one ordered scale map from `resolution`, `window_bins`, `step_fraction`, and exact background presets. Shared convert/balance/O-E/CWorld-IS/TAD products remain unqualified; every window-dependent rule carries a `{scale}` wildcard under `results/window_scales/r4000/w*`. Scale-qualified KNN and Meltron outputs feed one existing candidate module extended to write the evidence ledger, interval union, and unchanged IS-change outputs.

**Tech Stack:** Python 3.12, pandas, NumPy, scikit-learn, h5py, cooler, pytest, Snakemake 8.30.0, Bash, cluster-generic, Donau/dsub, existing Conda environments.

## Global Constraints

- Work on `codex/multiscale-window-analysis-design` and preserve every pre-existing dirty or untracked user file.
- Do not reset, clean, stash, delete, or stage unrelated paths.
- Use `resolution: 4000`, `window_bins: [25, 50, 75, 100, 125]`, and `step_fraction: 0.2`.
- Derive `window_size_bp = resolution_bp * window_bins`, `step_bins = ceil(window_bins * step_fraction)`, and `step_size_bp = resolution_bp * step_bins`.
- Remove active `window_size` and `step_size` configuration; no compatibility alias may satisfy the new DAG.
- Keep all five background files in `/share/home/xhhuang24/project/PanTE/background_pool` and configure only their absolute paths.
- Do not copy, symlink, regenerate, or edit background data from this repository.
- Submit all five scale branches through one Snakemake DAG; never loop over scales outside Snakemake.
- Reuse only scale-independent products. Old `results/windows`, `results/window_compare`, `results/knn_empirical_pvalue`, `results/meltron`, and `results/is_change` files are not inputs to the new multiscale targets.
- Preserve the five raw KNN empirical-P-value definitions, the “any P < 0.05” final KNN predicate, `meltron_best_score >= 5`, and all current IS-change scoring/classification thresholds.
- A candidate may be supported by one window scale. Primary IS-change calls still require at least two CWorld IS scale bands.
- Header-only empty candidates and IS-change outputs are valid. Never relax thresholds to force non-empty results.
- Keep numerical algorithms and dependencies unchanged.
- Make final scale-dependent tables atomic and leave one focused runnable test for every non-trivial new branch.
- Do not commit generated results, scheduler logs, temporary data, Conda state, or `.snakemake` state.

---

## File Map

| File | Responsibility |
| --- | --- |
| `scripts/window_scale_config.py` | Validate the one scale/preset configuration and return ordered metadata. |
| `scripts/validate_knn_background.py` | Stream one background table, enforce schema/geometry/identity, and atomically write a JSON audit. |
| `scripts/compute_knn_empirical_pvalue.py` | Preserve scale provenance in KNN output and publish valid empty outputs atomically. |
| `scripts/plot_knn_significant_heatmap.py` | Resolve shared ICE matrices and scale-specific H5 matrices from explicit roots. |
| `scripts/prepare_meltron_intervals.py` | Carry source-window scale identity into a scale-qualified Meltron ID and interval map. |
| `scripts/merge_meltron_scores.py` | Join Meltron scores back to the full source-window identity. |
| `scripts/is_change_candidates.py` | Select by full scale identity and build the cross-scale region summaries. |
| `scripts/build_is_change_candidates.py` | Consume five ordered KNN/Meltron pairs and atomically write evidence, union TSV, and union BED. |
| `rules/compute_gap_qc.smk`, `rules/sliding_window.smk`, `rules/window_compare.smk` | Expand window generation/comparison by `{scale}` while reading shared upstream products. |
| `rules/knn_empirical_pvalue.smk`, `rules/knn_significant_heatmap.smk` | Validate/use the exact background and produce scale-qualified KNN diagnostics. |
| `rules/meltron.smk`, `rules/is_change.smk` | Run Meltron per scale, then aggregate once and call unchanged IS-change logic. |
| `Snakefile` | Load scale metadata, constrain wildcards, remove the unused legacy window target, and make full `rule all` depend on all scale and aggregate outputs. |
| `config/config.yaml` | Hold the approved five scales and five absolute background presets. |
| `test/multiscale/*.py` and existing KNN/Meltron/IS-change tests | Lock configuration, background, provenance, union, path, and DAG behavior. |
| `README.md` | Document the new configuration, output contract, concurrency, and single dsub entry point. |

### Task 1: Add the authoritative scale and preset parser

**Files:**
- Create: `scripts/window_scale_config.py`
- Create: `test/multiscale/test_window_scale_config.py`

**Interfaces:**
- Consumes: the complete YAML mapping passed as `config: Mapping[str, Any]`.
- Produces: `build_window_scales(config) -> dict[str, dict[str, int | str]]`.
- Scale metadata keys: `resolution_bp`, `window_bins`, `window_size_bp`, `step_bins`, `step_size_bp`, and `background_file`.

- [ ] **Step 1: Write the failing scale and preset contract tests**

Create `test/multiscale/test_window_scale_config.py`:

```python
from copy import deepcopy

import pytest

from scripts.window_scale_config import build_window_scales


def valid_config():
    root = "/share/home/xhhuang24/project/PanTE/background_pool/results/multiscale_4k/window_scales"
    bins_and_labels = ((25, "100kb"), (50, "200kb"), (75, "300kb"), (100, "400kb"), (125, "500kb"))
    return {
        "resolution": 4000,
        "window_analysis": {
            "window_bins": [value for value, _ in bins_and_labels],
            "step_fraction": 0.2,
        },
        "knn_empirical_pvalue": {
            "background_presets": [
                {
                    "resolution_bp": 4000,
                    "window_bins": value,
                    "step_bins": value // 5,
                    "file": f"{root}/{label}/window_compare/HiC_window_background.tsv",
                }
                for value, label in bins_and_labels
            ]
        },
    }


def test_build_window_scales_returns_the_approved_order_and_geometry():
    scales = build_window_scales(valid_config())
    assert list(scales) == ["w25", "w50", "w75", "w100", "w125"]
    assert scales["w25"] == {
        "resolution_bp": 4000,
        "window_bins": 25,
        "window_size_bp": 100000,
        "step_bins": 5,
        "step_size_bp": 20000,
        "background_file": (
            "/share/home/xhhuang24/project/PanTE/background_pool/results/"
            "multiscale_4k/window_scales/100kb/window_compare/"
            "HiC_window_background.tsv"
        ),
    }
    assert scales["w125"]["step_size_bp"] == 100000


def test_build_window_scales_rounds_fractional_steps_up():
    config = valid_config()
    config["window_analysis"]["window_bins"] = [16]
    config["knn_empirical_pvalue"]["background_presets"] = [{
        "resolution_bp": 4000,
        "window_bins": 16,
        "step_bins": 4,
        "file": "/background/r4000_w16.tsv",
    }]
    assert build_window_scales(config)["w16"]["step_bins"] == 4


@pytest.mark.parametrize(
    ("mutate", "message"),
    [
        (lambda c: c.update(resolution=0), "resolution must be a positive integer"),
        (lambda c: c.update(window_size=300000), "remove legacy config key: window_size"),
        (lambda c: c.update(step_size=32000), "remove legacy config key: step_size"),
        (lambda c: c["window_analysis"].update(window_bins=[]), "window_bins must be a non-empty list"),
        (lambda c: c["window_analysis"].update(window_bins=[25, 25]), "window_bins must not contain duplicates"),
        (lambda c: c["window_analysis"].update(step_fraction=float("inf")), "step_fraction must be finite"),
        (lambda c: c["window_analysis"].update(step_fraction=0), "step_fraction must be greater than 0 and at most 1"),
        (lambda c: c["knn_empirical_pvalue"].update(background_presets=[]), "background_presets must be a non-empty list"),
        (
            lambda c: c["knn_empirical_pvalue"]["background_presets"].pop(),
            "missing background preset for resolution_bp=4000, window_bins=125, step_bins=25",
        ),
        (
            lambda c: c["knn_empirical_pvalue"]["background_presets"].append(
                deepcopy(c["knn_empirical_pvalue"]["background_presets"][0])
            ),
            "duplicate background preset",
        ),
        (
            lambda c: c["knn_empirical_pvalue"]["background_presets"][0].update(step_bins=6),
            "unused background preset for active resolution",
        ),
    ],
)
def test_build_window_scales_rejects_invalid_configuration(mutate, message):
    config = valid_config()
    mutate(config)
    with pytest.raises(ValueError, match=message):
        build_window_scales(config)
```

- [ ] **Step 2: Run the focused test and verify the red state**

Run:

```bash
PYTHONDONTWRITEBYTECODE=1 pytest -q test/multiscale/test_window_scale_config.py
```

Expected: collection fails with `ModuleNotFoundError: No module named 'scripts.window_scale_config'`.

- [ ] **Step 3: Implement the minimal parser**

Create `scripts/window_scale_config.py`:

```python
"""Validate bin-derived window scales and exact KNN background presets."""

from math import ceil, isfinite
from typing import Any, Mapping


def _positive_integer(value, label):
    if type(value) is not int or value <= 0:
        raise ValueError(f"{label} must be a positive integer")
    return value


def build_window_scales(
    config: Mapping[str, Any],
) -> dict[str, dict[str, int | str]]:
    for legacy_key in ("window_size", "step_size"):
        if legacy_key in config:
            raise ValueError(f"remove legacy config key: {legacy_key}")

    resolution = _positive_integer(config.get("resolution"), "resolution")
    raw_windows = config.get("window_analysis")
    if not isinstance(raw_windows, Mapping):
        raise ValueError("window_analysis must be a mapping")

    window_bins_values = raw_windows.get("window_bins")
    if not isinstance(window_bins_values, list) or not window_bins_values:
        raise ValueError("window_bins must be a non-empty list")
    if any(type(value) is not int or value <= 0 for value in window_bins_values):
        raise ValueError("window_bins must contain positive integers")
    if len(window_bins_values) != len(set(window_bins_values)):
        raise ValueError("window_bins must not contain duplicates")

    step_fraction = raw_windows.get("step_fraction")
    if isinstance(step_fraction, bool) or not isinstance(step_fraction, (int, float)):
        raise ValueError("step_fraction must be numeric")
    if not isfinite(step_fraction):
        raise ValueError("step_fraction must be finite")
    if not 0 < step_fraction <= 1:
        raise ValueError("step_fraction must be greater than 0 and at most 1")

    raw_presets = config.get("knn_empirical_pvalue", {}).get("background_presets")
    if not isinstance(raw_presets, list) or not raw_presets:
        raise ValueError("background_presets must be a non-empty list")

    active_presets = {}
    for preset in raw_presets:
        if not isinstance(preset, Mapping):
            raise ValueError("each background preset must be a mapping")
        preset_resolution = _positive_integer(
            preset.get("resolution_bp"), "background resolution_bp"
        )
        if preset_resolution != resolution:
            continue
        preset_bins = _positive_integer(
            preset.get("window_bins"), "background window_bins"
        )
        preset_step = _positive_integer(
            preset.get("step_bins"), "background step_bins"
        )
        path = preset.get("file")
        if not isinstance(path, str) or not path.strip():
            raise ValueError("background preset file must be a non-empty string")
        key = (preset_resolution, preset_bins, preset_step)
        if key in active_presets:
            raise ValueError(f"duplicate background preset: {key}")
        active_presets[key] = path

    expected = []
    scales = {}
    for window_bins in window_bins_values:
        step_bins = ceil(window_bins * step_fraction)
        key = (resolution, window_bins, step_bins)
        expected.append(key)
        if key not in active_presets:
            raise ValueError(
                "missing background preset for "
                f"resolution_bp={resolution}, window_bins={window_bins}, "
                f"step_bins={step_bins}"
            )
        scales[f"w{window_bins}"] = {
            "resolution_bp": resolution,
            "window_bins": window_bins,
            "window_size_bp": resolution * window_bins,
            "step_bins": step_bins,
            "step_size_bp": resolution * step_bins,
            "background_file": active_presets[key],
        }

    unused = sorted(set(active_presets).difference(expected))
    if unused:
        raise ValueError(f"unused background preset for active resolution: {unused[0]}")
    return scales
```

- [ ] **Step 4: Run the parser tests**

Run:

```bash
PYTHONDONTWRITEBYTECODE=1 pytest -q test/multiscale/test_window_scale_config.py
```

Expected: all tests pass.

- [ ] **Step 5: Commit the parser without changing production configuration**

```bash
git add -- scripts/window_scale_config.py test/multiscale/test_window_scale_config.py
git diff --cached --check
git commit -m "feat: validate multiscale background presets"
```

### Task 2: Validate each large background before KNN

**Files:**
- Create: `scripts/validate_knn_background.py`
- Create: `test/multiscale/test_validate_knn_background.py`

**Interfaces:**
- Consumes: one background path plus one scale mapping returned by `build_window_scales` and `knn_k`.
- Produces: `validate_background(path: Path, scale: Mapping, knn_k: int) -> dict` and an atomic JSON audit through the CLI.
- The validator reads rows incrementally; it does not copy or rewrite the background.

- [ ] **Step 1: Write failing schema, geometry, duplicate, tail, and size tests**

Create `test/multiscale/test_validate_knn_background.py`:

```python
import csv
from pathlib import Path

import pytest

from scripts.validate_knn_background import REQUIRED_COLUMNS, validate_background


SCALE = {
    "resolution_bp": 4000,
    "window_bins": 25,
    "window_size_bp": 100000,
    "step_bins": 5,
    "step_size_bp": 20000,
}


def row(start=0, end=100000, comparison="a_vs_b"):
    values = {
        "comparison": comparison,
        "chrom": "HC04_A01",
        "window_start": str(start),
        "window_end": str(end),
    }
    for column in REQUIRED_COLUMNS:
        values.setdefault(column, "0.5")
    return values


def write_table(path: Path, rows, columns=REQUIRED_COLUMNS):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def test_validate_background_returns_scale_audit(tmp_path):
    path = tmp_path / "background.tsv"
    write_table(path, [row(), row(20000, 120000, "c_vs_d")])
    audit = validate_background(path, SCALE, knn_k=2)
    assert audit["row_count"] == 2
    assert audit["valid_knn_rows"] == 2
    assert audit["resolution_bp"] == 4000
    assert audit["window_bins"] == 25
    assert audit["step_bins"] == 5


def test_validate_background_accepts_the_existing_partial_tail_rule(tmp_path):
    path = tmp_path / "background.tsv"
    write_table(path, [row(20000, 67999)])
    assert validate_background(path, SCALE, knn_k=1)["row_count"] == 1


@pytest.mark.parametrize(
    ("rows", "message"),
    [
        ([row(1, 100001)], "not on the 20000 bp step grid"),
        ([row(0, 40000)], "window length 40000 is outside"),
        ([row(), row()], "duplicate logical background row"),
        ([{**row(), "MSE": "nan"}], "valid KNN rows 0 is smaller than knn_k 1"),
    ],
)
def test_validate_background_rejects_invalid_rows(tmp_path, rows, message):
    path = tmp_path / "background.tsv"
    write_table(path, rows)
    with pytest.raises(ValueError, match=message):
        validate_background(path, SCALE, knn_k=1)


def test_validate_background_rejects_missing_columns(tmp_path):
    path = tmp_path / "background.tsv"
    write_table(path, [row()], columns=["chrom", "window_start", "window_end"])
    with pytest.raises(ValueError, match="background missing columns"):
        validate_background(path, SCALE, knn_k=1)
```

- [ ] **Step 2: Run the validator tests and verify the red state**

Run:

```bash
PYTHONDONTWRITEBYTECODE=1 pytest -q test/multiscale/test_validate_knn_background.py
```

Expected: collection fails because `scripts.validate_knn_background` does not exist.

- [ ] **Step 3: Implement the streaming validator and atomic audit writer**

Create `scripts/validate_knn_background.py`:

```python
#!/usr/bin/env python3
"""Validate one scale-specific KNN background and write a JSON audit."""

import argparse
import csv
import json
from math import isfinite
import os
from pathlib import Path
import tempfile


IDENTITY_COLUMNS = ("comparison", "chrom", "window_start", "window_end")
NUMERIC_COLUMNS = ("EC", "IB", "SP", "MSE", "SSIM", "Spearman", "tw_pvalue", "NCC")
REQUIRED_COLUMNS = (*IDENTITY_COLUMNS, *NUMERIC_COLUMNS)


def validate_background(path: Path, scale, knn_k: int) -> dict:
    if type(knn_k) is not int or knn_k <= 0:
        raise ValueError("knn_k must be a positive integer")
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f"background is missing or empty: {path}")

    resolution = int(scale["resolution_bp"])
    window_bins = int(scale["window_bins"])
    window_size = int(scale["window_size_bp"])
    step_bins = int(scale["step_bins"])
    step_size = int(scale["step_size_bp"])
    minimum_tail = ((window_bins // 2) - 1) * resolution + 1
    identities = set()
    row_count = 0
    valid_knn_rows = 0
    observed_lengths = set()

    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = sorted(set(REQUIRED_COLUMNS).difference(reader.fieldnames or []))
        if missing:
            raise ValueError(f"background missing columns: {', '.join(missing)}")
        for line_number, record in enumerate(reader, start=2):
            row_count += 1
            try:
                start = int(record["window_start"])
                end = int(record["window_end"])
            except ValueError as error:
                raise ValueError(
                    f"{path}:{line_number} has non-integer coordinates"
                ) from error
            if start % step_size:
                raise ValueError(
                    f"{path}:{line_number} window_start {start} is not on the "
                    f"{step_size} bp step grid"
                )
            length = end - start
            observed_lengths.add(length)
            if not minimum_tail <= length <= window_size:
                raise ValueError(
                    f"{path}:{line_number} window length {length} is outside "
                    f"[{minimum_tail}, {window_size}]"
                )
            identity = (
                record["comparison"],
                record["chrom"],
                start,
                end,
            )
            if identity in identities:
                raise ValueError(
                    f"{path}:{line_number} duplicate logical background row: {identity}"
                )
            identities.add(identity)
            try:
                numeric = [float(record[column]) for column in NUMERIC_COLUMNS]
            except ValueError:
                numeric = []
            if numeric and all(isfinite(value) for value in numeric):
                valid_knn_rows += 1

    if row_count == 0:
        raise ValueError(f"background has no data rows: {path}")
    if valid_knn_rows < knn_k:
        raise ValueError(
            f"valid KNN rows {valid_knn_rows} is smaller than knn_k {knn_k}"
        )
    return {
        "background_file": str(path.resolve()),
        "resolution_bp": resolution,
        "window_bins": window_bins,
        "window_size_bp": window_size,
        "step_bins": step_bins,
        "step_size_bp": step_size,
        "row_count": row_count,
        "valid_knn_rows": valid_knn_rows,
        "observed_window_lengths_bp": sorted(observed_lengths),
    }


def atomic_json(data, output: Path):
    output.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary = tempfile.mkstemp(
        dir=output.parent, prefix=f".{output.name}.", suffix=".tmp"
    )
    try:
        with os.fdopen(descriptor, "w") as handle:
            json.dump(data, handle, indent=2, sort_keys=True)
            handle.write("\n")
        os.replace(temporary, output)
    except BaseException:
        Path(temporary).unlink(missing_ok=True)
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--background", required=True, type=Path)
    parser.add_argument("--resolution-bp", required=True, type=int)
    parser.add_argument("--window-bins", required=True, type=int)
    parser.add_argument("--step-bins", required=True, type=int)
    parser.add_argument("--knn-k", required=True, type=int)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    scale = {
        "resolution_bp": args.resolution_bp,
        "window_bins": args.window_bins,
        "window_size_bp": args.resolution_bp * args.window_bins,
        "step_bins": args.step_bins,
        "step_size_bp": args.resolution_bp * args.step_bins,
    }
    audit = validate_background(args.background, scale, args.knn_k)
    atomic_json(audit, args.out)
    print(
        f"[OK] r{args.resolution_bp} w{args.window_bins}: "
        f"{audit['row_count']} rows"
    )


if __name__ == "__main__":
    main()
```

- [ ] **Step 4: Run the focused tests**

Run:

```bash
PYTHONDONTWRITEBYTECODE=1 pytest -q test/multiscale/test_validate_knn_background.py
```

Expected: all tests pass.

- [ ] **Step 5: Revalidate the five real files with the producer's existing check**

Run from `/share/home/xhhuang24/project/PanTE/background_pool`:

```bash
PYTHONDONTWRITEBYTECODE=1 python scripts/validate_multiscale_backgrounds.py --config config/config.yaml
```

Expected:

```text
[OK] 100kb
[OK] 200kb
[OK] 300kb
[OK] 400kb
[OK] 500kb
```

- [ ] **Step 6: Commit the consumer validator**

```bash
git add -- scripts/validate_knn_background.py test/multiscale/test_validate_knn_background.py
git diff --cached --check
git commit -m "feat: validate scale-specific KNN backgrounds"
```

### Task 3: Carry scale provenance through KNN and heatmap I/O

**Files:**
- Modify: `scripts/compute_knn_empirical_pvalue.py:1-231`
- Modify: `scripts/plot_knn_significant_heatmap.py:40-566`
- Create: `test/multiscale/test_scale_provenance.py`

**Interfaces:**
- Produces `SCALE_COLUMNS = ["resolution_bp", "window_bins", "window_size_bp", "step_bins", "step_size_bp"]`.
- Produces `attach_scale_metadata(frame, resolution_bp, window_bins, step_bins) -> DataFrame`.
- Produces `scale_h5_path(scale_outdir, sample, chrom, stage) -> Path`.
- KNN CLI adds `--config`, `--resolution-bp`, `--window-bins`, and `--step-bins`; final workflow always supplies them.
- Heatmap CLI adds `--common-outdir` and `--scale-outdir` so ICE stays shared and H5 is scale-specific.

- [ ] **Step 1: Write failing provenance, empty-output, and path tests**

Create `test/multiscale/test_scale_provenance.py`:

```python
from pathlib import Path

import pandas as pd

from scripts.compute_knn_empirical_pvalue import (
    SCALE_COLUMNS,
    attach_scale_metadata,
    empty_knn_output,
)
from scripts.plot_knn_significant_heatmap import scale_h5_path


def test_attach_scale_metadata_adds_the_full_constant_identity():
    frame = pd.DataFrame([{
        "chrom": "HC04_A01",
        "window_id": 7,
        "window_start": 20000,
        "window_end": 120000,
        "comparison": "a_vs_b",
    }])
    result = attach_scale_metadata(frame, 4000, 25, 5)
    assert result.loc[0, SCALE_COLUMNS].to_dict() == {
        "resolution_bp": 4000,
        "window_bins": 25,
        "window_size_bp": 100000,
        "step_bins": 5,
        "step_size_bp": 20000,
    }


def test_empty_knn_output_keeps_the_final_schema():
    query = pd.DataFrame(columns=[
        "chrom", "window_id", "window_start", "window_end", "comparison",
    ])
    query = attach_scale_metadata(query, 4000, 25, 5)
    result = empty_knn_output(query, ["MSE", "d_SSIM"])
    assert result.empty
    assert result.columns.tolist() == [
        *SCALE_COLUMNS,
        "chrom", "window_id", "window_start", "window_end", "comparison",
        "knn_valid_k", "knn_dist_median", "knn_dist_max",
        "MSE_empirical_pvalue", "bg_MSE_median",
        "d_SSIM_empirical_pvalue", "bg_d_SSIM_median",
    ]


def test_scale_h5_path_never_falls_back_to_legacy_results_windows():
    root = Path("results/window_scales/r4000/w25")
    assert scale_h5_path(root, "H1394", "HC04_A01", "gaussian") == (
        root / "windows/H1394/H1394__HC04_A01_gaussian.h5"
    )
```

- [ ] **Step 2: Verify the tests fail for missing public interfaces**

Run:

```bash
PYTHONDONTWRITEBYTECODE=1 pytest -q test/multiscale/test_scale_provenance.py
```

Expected: collection fails because `SCALE_COLUMNS` and the new helpers are absent.

- [ ] **Step 3: Add scale metadata and empty-output helpers to KNN**

Add near the imports in `scripts/compute_knn_empirical_pvalue.py`:

```python
import os
import tempfile


SCALE_COLUMNS = [
    "resolution_bp",
    "window_bins",
    "window_size_bp",
    "step_bins",
    "step_size_bp",
]
WINDOW_COLUMNS = ["chrom", "window_id", "window_start", "window_end", "comparison"]


def attach_scale_metadata(frame, resolution_bp, window_bins, step_bins):
    values = (resolution_bp, window_bins, step_bins)
    if any(type(value) is not int or value <= 0 for value in values):
        raise ValueError("resolution_bp, window_bins, and step_bins must be positive integers")
    result = frame.copy()
    result["resolution_bp"] = resolution_bp
    result["window_bins"] = window_bins
    result["window_size_bp"] = resolution_bp * window_bins
    result["step_bins"] = step_bins
    result["step_size_bp"] = resolution_bp * step_bins
    return result


def empty_knn_output(query_df, score_cols):
    result = query_df[[*SCALE_COLUMNS, *WINDOW_COLUMNS]].copy()
    for column in ("knn_valid_k", "knn_dist_median", "knn_dist_max"):
        result[column] = pd.Series(index=result.index, dtype=float)
    for score in score_cols:
        result[f"{score}_empirical_pvalue"] = pd.Series(
            index=result.index, dtype=float
        )
        result[f"bg_{score}_median"] = pd.Series(index=result.index, dtype=float)
    return result


def atomic_tsv(frame, output):
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary = tempfile.mkstemp(
        dir=output.parent, prefix=f".{output.name}.", suffix=".tmp"
    )
    os.close(descriptor)
    try:
        frame.to_csv(temporary, sep="\t", index=False)
        os.replace(temporary, output)
    except BaseException:
        Path(temporary).unlink(missing_ok=True)
        raise
```

Replace the argument/config/output portion of `main()` with this exact flow; retain `derive_scores` and `compute_knn_pvalues` unchanged:

```python
    parser.add_argument("--config", required=True, help="Workflow YAML configuration")
    parser.add_argument("--resolution-bp", required=True, type=int)
    parser.add_argument("--window-bins", required=True, type=int)
    parser.add_argument("--step-bins", required=True, type=int)
    args = parser.parse_args()

    Path(args.log).parent.mkdir(parents=True, exist_ok=True)
    with open(args.config) as handle:
        knn_cfg = yaml.safe_load(handle)["knn_empirical_pvalue"]
    knn_k = knn_cfg["knn_k"]
    score_cols = knn_cfg["score_columns"]
    n_jobs = knn_cfg.get("n_jobs", 80)

    query_df = pd.read_csv(args.input, sep="\t")
    query_df = derive_scores(query_df, knn_cfg.get("derive_scores", {}))
    query_df = attach_scale_metadata(
        query_df, args.resolution_bp, args.window_bins, args.step_bins
    )
    if query_df.empty:
        atomic_tsv(empty_knn_output(query_df, score_cols), args.out)
        log("[INFO] Input contains zero windows; wrote a valid empty output", args.log)
        return

    bg_df = pd.read_csv(args.background, sep="\t")
    bg_cols = ["EC", "IB", "SP", "MSE", "SSIM", "Spearman", "tw_pvalue", "NCC"]
    missing = sorted(set(bg_cols).difference(bg_df.columns))
    if missing:
        raise ValueError(f"Background missing columns: {', '.join(missing)}")
    bg_df = derive_scores(
        bg_df[bg_cols].copy(), knn_cfg.get("derive_scores", {})
    )
    bg_df = bg_df.replace([np.inf, -np.inf], np.nan).dropna()
    if len(bg_df) < knn_k:
        raise ValueError(
            f"Background has {len(bg_df)} valid rows, smaller than knn_k {knn_k}"
        )
    knn_results = compute_knn_pvalues(
        query_df,
        bg_df,
        knn_k,
        n_jobs=n_jobs,
        score_cols=score_cols,
        log_file=args.log,
    )
    out_df = pd.concat(
        [
            query_df[[*SCALE_COLUMNS, *WINDOW_COLUMNS]].reset_index(drop=True),
            knn_results.reset_index(drop=True),
        ],
        axis=1,
    )
    atomic_tsv(out_df, args.out)
    log(f"[INFO] Saved {len(out_df)} rows to {args.out}", args.log)
```

- [ ] **Step 4: Parameterize heatmap matrix roots and retain scale columns in scan outputs**

Add to `scripts/plot_knn_significant_heatmap.py`:

```python
SCALE_COLUMNS = [
    "resolution_bp",
    "window_bins",
    "window_size_bp",
    "step_bins",
    "step_size_bp",
]


def scale_h5_path(scale_outdir, sample, chrom, stage):
    return (
        Path(scale_outdir)
        / "windows"
        / sample
        / f"{sample}__{chrom}_{stage}.h5"
    )
```

Make the loader signatures and path bodies explicit:

```python
def load_iced_matrix(sample, chrom, window_start, window_end, common_outdir):
    cool_path = Path(common_outdir) / "balanced" / sample / f"{sample}__{chrom}_iced.cool"
    if not cool_path.exists():
        raise FileNotFoundError(f"Cool file not found: {cool_path}")
    clr = cooler.Cooler(str(cool_path))
    actual_chrom = chrom if chrom in clr.chromnames else list(clr.chromnames)[0]
    mat = clr.matrix(balance=True, sparse=True).fetch(
        f"{actual_chrom}:{window_start}-{window_end}"
    ).toarray()
    return (mat + mat.T) / 2.0


def load_ln_oe_matrix(sample, chrom, window_id, scale_outdir):
    return _load_h5_matrix(
        scale_h5_path(scale_outdir, sample, chrom, "ln_oe"), window_id
    )


def load_gaussian_matrix(sample, chrom, window_id, scale_outdir):
    return _load_h5_matrix(
        scale_h5_path(scale_outdir, sample, chrom, "gaussian"), window_id
    )


def _load_h5_matrix(path, window_id):
    if not path.exists():
        raise FileNotFoundError(f"H5 file not found: {path}")
    key = f"w{window_id:06d}"
    with h5py.File(path, "r") as handle:
        if key not in handle:
            raise KeyError(f"Key '{key}' not found in {path}")
        matrix = handle[key]["matrix"][:]
    return (matrix + matrix.T) / 2.0
```

Change `build_pval_df` and scan manifest selection to use:

```python
identity_columns = [*SCALE_COLUMNS, "chrom", "window_id", "window_start", "window_end", "comparison"]
result = df[identity_columns].copy()

manifest_columns = [
    *SCALE_COLUMNS, "chrom", "window_id", "window_start", "window_end",
]
manifest_df = sig_df[manifest_columns].copy()
```

Add CLI arguments and pass them through `run_chrom`:

```python
    parser.add_argument("--common-outdir", required=True)
    parser.add_argument("--scale-outdir", required=True)
```

Update `run_chrom` to accept `common_outdir` and `scale_outdir` and call:

```python
        m_ci_raw = load_iced_matrix(control, chrom, ws, we, common_outdir)
        m_ti_raw = load_iced_matrix(treatment, chrom, ws, we, common_outdir)
        m_cl = load_ln_oe_matrix(control, chrom, wid, scale_outdir)
        m_tl = load_ln_oe_matrix(treatment, chrom, wid, scale_outdir)
        m_cg = load_gaussian_matrix(control, chrom, wid, scale_outdir)
        m_tg = load_gaussian_matrix(treatment, chrom, wid, scale_outdir)
```

- [ ] **Step 5: Run the provenance test and existing KNN-facing tests**

Run:

```bash
PYTHONDONTWRITEBYTECODE=1 pytest -q \
  test/multiscale/test_scale_provenance.py \
  test/is_change/test_is_change_candidates.py
```

Expected: all tests pass.

- [ ] **Step 6: Commit scale-aware KNN and heatmap I/O**

```bash
git add -- \
  scripts/compute_knn_empirical_pvalue.py \
  scripts/plot_knn_significant_heatmap.py \
  test/multiscale/test_scale_provenance.py
git diff --cached --check
git commit -m "feat: preserve scale provenance through KNN"
```

### Task 4: Preserve the full source identity through Meltron

**Files:**
- Modify: `scripts/prepare_meltron_intervals.py:1-180`
- Modify: `scripts/merge_meltron_scores.py:1-205`
- Modify: `test/cworld_is/test_prepare_meltron_intervals.py:1-125`
- Modify: `test/cworld_is/test_merge_meltron_scores.py:1-287`

**Interfaces:**
- Meltron's four-column interval file remains `chrom, start, end, ID`.
- `ID` becomes `r{resolution_bp}_w{window_bins}_{chrom}_{window_id}`.
- The interval map and merged result carry `SCALE_COLUMNS` plus source `window_start`/`window_end` separately from Meltron `start`/`end`.

- [ ] **Step 1: Extend the existing preparer fixture and assert scale-qualified identity**

Add these fields to `write_enriched` in `test/cworld_is/test_prepare_meltron_intervals.py`:

```python
        "resolution_bp": 4000,
        "window_bins": 25,
        "window_size_bp": 100000,
        "step_bins": 5,
        "step_size_bp": 20000,
```

Change the first expected interval and add an interval-map assertion:

```python
    assert intervals.to_dict("records") == [{
        "chrom": "HC04_A01",
        "start": 4000,
        "end": 8000,
        "ID": "r4000_w25_HC04_A01_17",
    }]
    interval_map = pd.read_csv(
        output.with_name("H1398_vs_L134_interval_map.tsv"), sep="\t"
    )
    assert interval_map.loc[0, [
        "resolution_bp", "window_bins", "window_size_bp",
        "step_bins", "step_size_bp", "window_start", "window_end",
    ]].tolist() == [4000, 25, 100000, 5, 20000, 4000, 8000]
```

- [ ] **Step 2: Run the preparer test and verify the identity assertion fails**

Run:

```bash
PYTHONDONTWRITEBYTECODE=1 pytest -q test/cworld_is/test_prepare_meltron_intervals.py
```

Expected: failure because the current ID is `HC04_A01_17` and the map lacks scale columns.

- [ ] **Step 3: Make the preparer require and preserve source scale metadata**

Add:

```python
SCALE_COLUMNS = [
    "resolution_bp",
    "window_bins",
    "window_size_bp",
    "step_bins",
    "step_size_bp",
]
```

After coordinate normalization, validate and construct IDs:

```python
    missing_scale = sorted(set(SCALE_COLUMNS).difference(df.columns))
    if missing_scale:
        parser.error(f"input missing scale columns: {', '.join(missing_scale)}")
    df_filtered["ID"] = (
        "r" + df_filtered["resolution_bp"].astype(str)
        + "_w" + df_filtered["window_bins"].astype(str)
        + "_" + df_filtered["chrom"].astype(str)
        + "_" + df_filtered["window_id"].astype(str)
    )
```

Use this exact interval-map selection:

```python
    interval_map_columns = [
        *SCALE_COLUMNS,
        "chrom", "start", "end", "window_start", "window_end",
        "window_id", "ID", "n_significant",
    ]
    interval_map = df_filtered[interval_map_columns].rename(
        columns={"start": "interval_start", "end": "interval_end"}
    )
```

For zero rows, write an empty interval map with:

```python
empty_map_columns = [
    *SCALE_COLUMNS,
    "chrom", "interval_start", "interval_end",
    "window_start", "window_end", "window_id", "ID", "n_significant",
]
```

- [ ] **Step 4: Extend merge fixtures to require source identity**

Change every interval-map row helper in `test/cworld_is/test_merge_meltron_scores.py` to include:

```python
{
    "ID": "r4000_w25_HC04_A01_17",
    "resolution_bp": 4000,
    "window_bins": 25,
    "window_size_bp": 100000,
    "step_bins": 5,
    "step_size_bp": 20000,
    "window_start": 4000,
    "window_end": 8000,
    "window_id": 17,
    "n_significant_metrics": 3,
}
```

Use the same scale-qualified ID in directional fixtures. Add:

```python
def test_merge_restores_full_source_window_identity(tmp_path):
    # Build one-row directional tables and interval map using the helpers above.
    result = run_merge(decondensation, condensation, interval_map, output)
    assert result.returncode == 0, result.stderr
    row = pd.read_csv(output, sep="\t").iloc[0]
    assert row[[
        "resolution_bp", "window_bins", "window_size_bp",
        "step_bins", "step_size_bp", "window_start", "window_end", "window_id",
    ]].tolist() == [4000, 25, 100000, 5, 20000, 4000, 8000, 17]
```

- [ ] **Step 5: Join the full interval map in the merger**

In `scripts/merge_meltron_scores.py` define:

```python
SCALE_COLUMNS = [
    "resolution_bp",
    "window_bins",
    "window_size_bp",
    "step_bins",
    "step_size_bp",
]
SOURCE_COLUMNS = [*SCALE_COLUMNS, "window_start", "window_end", "window_id"]
```

Replace the interval-map join with:

```python
    if not args.interval_map or not os.path.exists(args.interval_map):
        parser.error("interval map is required")
    interval_map = pd.read_csv(args.interval_map, sep="\t")
    metric_count_column = next(
        (
            column
            for column in ("n_significant", "n_significant_metrics")
            if column in interval_map.columns
        ),
        None,
    )
    required = {"ID", *SOURCE_COLUMNS}
    missing = sorted(required.difference(interval_map.columns))
    if missing:
        parser.error(f"interval map missing columns: {', '.join(missing)}")
    if metric_count_column is None:
        parser.error("interval map requires n_significant or n_significant_metrics")
    if interval_map["ID"].isna().any() or interval_map["ID"].duplicated().any():
        parser.error("interval map ID must be non-missing and unique")
    interval_map = interval_map[
        ["ID", *SOURCE_COLUMNS, metric_count_column]
    ].rename(columns={metric_count_column: "n_significant_metrics"})
    merged = merged.merge(
        interval_map, on="ID", how="left", validate="one_to_one"
    )
```

Place `*SOURCE_COLUMNS` before Meltron score columns in both non-empty and empty output schemas.

- [ ] **Step 6: Run the complete tracked Meltron tests**

Run:

```bash
PYTHONDONTWRITEBYTECODE=1 pytest -q \
  test/cworld_is/test_prepare_meltron_intervals.py \
  test/cworld_is/test_merge_meltron_scores.py
```

Expected: all tests pass, including empty and one-direction-only cases.

- [ ] **Step 7: Commit the source-identity handoff**

```bash
git add -- \
  scripts/prepare_meltron_intervals.py \
  scripts/merge_meltron_scores.py \
  test/cworld_is/test_prepare_meltron_intervals.py \
  test/cworld_is/test_merge_meltron_scores.py
git diff --cached --check
git commit -m "feat: preserve scale identity through Meltron"
```

### Task 5: Build the cross-scale evidence ledger and region union

**Files:**
- Modify: `scripts/is_change_candidates.py:1-134`
- Modify: `scripts/build_is_change_candidates.py:1-76`
- Modify: `test/is_change/test_is_change_candidates.py:1-315`

**Interfaces:**
- `select_final_windows(knn, meltron, settings, return_audit=False)` joins on the full source identity.
- `merge_candidate_windows(selected, settings)` returns region rows with scale support and metric minima.
- The CLI accepts equal-length ordered lists for `--knn-enriched` and `--meltron-merged`.
- The CLI writes `--out-candidates`, `--out-union-tsv`, and `--out-union-bed` atomically.

- [ ] **Step 1: Update test row helpers to include scale identity**

In `test/is_change/test_is_change_candidates.py` add:

```python
SCALE_COLUMNS = [
    "resolution_bp", "window_bins", "window_size_bp", "step_bins", "step_size_bp",
]


def scale_values(window_bins=75):
    step_bins = window_bins // 5
    return {
        "resolution_bp": 4000,
        "window_bins": window_bins,
        "window_size_bp": 4000 * window_bins,
        "step_bins": step_bins,
        "step_size_bp": 4000 * step_bins,
    }
```

Merge `scale_values(window_bins)` into every KNN row and Meltron row. Meltron rows must also expose the source `window_start` and `window_end` while retaining algorithm-facing `start` and `end`.

- [ ] **Step 2: Add failing duplicate-window-id-across-scales and region-summary tests**

Add:

```python
def test_same_window_id_at_two_scales_is_not_a_collision(settings):
    knn = pd.DataFrame([
        knn_row(1, 0, 100000, window_bins=25, MSE_empirical_pvalue=0.01),
        knn_row(1, 0, 200000, window_bins=50, MSE_empirical_pvalue=0.02),
    ])
    meltron = pd.DataFrame([
        meltron_row(1, 0, 104000, 6.0, window_bins=25, source_end=100000),
        meltron_row(1, 0, 204000, 7.0, window_bins=50, source_end=200000),
    ])
    selected = select_final_windows(knn, meltron, settings)
    assert selected["window_bins"].tolist() == [25, 50]


def test_cross_scale_union_records_support_and_keeps_single_scale_regions(settings):
    selected = pd.DataFrame([
        {**knn_row(1, 0, 100000, window_bins=25), **meltron_row(
            1, 0, 104000, 6.0, window_bins=25, source_end=100000
        )},
        {**knn_row(1, 0, 200000, window_bins=50), **meltron_row(
            1, 0, 204000, 8.0, window_bins=50, source_end=200000
        )},
        {**knn_row(2, 400000, 500000, window_bins=25), **meltron_row(
            2, 400000, 504000, 5.0, window_bins=25, source_end=500000
        )},
    ])
    regions = merge_candidate_windows(selected, settings)
    assert regions[[
        "region_start", "region_end", "support_window_bins",
        "support_scale_count", "source_window_count", "best_meltron_score",
    ]].to_dict("records") == [
        {
            "region_start": 0,
            "region_end": 200000,
            "support_window_bins": "25,50",
            "support_scale_count": 2,
            "source_window_count": 2,
            "best_meltron_score": 8.0,
        },
        {
            "region_start": 400000,
            "region_end": 500000,
            "support_window_bins": "25",
            "support_scale_count": 1,
            "source_window_count": 1,
            "best_meltron_score": 5.0,
        },
    ]
```

- [ ] **Step 3: Verify the new identity tests fail**

Run:

```bash
PYTHONDONTWRITEBYTECODE=1 pytest -q test/is_change/test_is_change_candidates.py
```

Expected: failures because current identity is only `chrom/window_id` and region output lacks scale support.

- [ ] **Step 4: Replace candidate identity and region aggregation**

In `scripts/is_change_candidates.py` use:

```python
SCALE_COLUMNS = [
    "resolution_bp", "window_bins", "window_size_bp", "step_bins", "step_size_bp",
]
IDENTITY_KEYS = [
    "resolution_bp", "window_bins", "chrom", "window_start", "window_end",
]
KNN_COORDS = ["chrom", "window_start", "window_end", "window_bins"]
```

Require `[*SCALE_COLUMNS, "chrom", "window_id", "window_start", "window_end"]` in KNN and `[*SCALE_COLUMNS, "chrom", "window_id", "window_start", "window_end", "start", "end", "ID", "meltron_best_score"]` in Meltron. Use `IDENTITY_KEYS` for missing/duplicate checks and the one-to-one merge. Keep the existing five-P-value check, strict `< settings.raw_knn_pvalue_threshold` predicate, `>= settings.meltron_score_threshold` predicate, start-consistency check, and Meltron-end-delta audit.

Replace the region columns and summary updates with:

```python
columns = [
    "region_id", "chrom", "region_start", "region_end",
    "support_window_bins", "support_scale_count", "source_window_count",
    "member_window_ids", "member_ids", "best_meltron_score",
    *[f"min_{column}" for column in p_columns],
]

member_window_id = (
    f"r{int(window['resolution_bp'])}_w{int(window['window_bins'])}:"
    f"{window['chrom']}:{window['window_id']}"
)
```

For each merged region, accumulate a set of integer `window_bins`, increment `source_window_count`, append the scale-qualified member ID and Meltron ID, take the maximum `meltron_best_score`, and take each P-value minimum. Finalize with:

```python
region["support_window_bins"] = ",".join(
    str(value) for value in sorted(region.pop("_window_bins"))
)
region["support_scale_count"] = len(region["support_window_bins"].split(","))
region["member_window_ids"] = ",".join(region["member_window_ids"])
region["member_ids"] = ",".join(region["member_ids"])
```

- [ ] **Step 5: Replace the CLI with ordered multiscale inputs and three atomic outputs**

In `scripts/build_is_change_candidates.py` define:

```python
def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--knn-enriched", nargs="+", required=True)
    parser.add_argument("--meltron-merged", nargs="+", required=True)
    parser.add_argument("--config", required=True)
    parser.add_argument("--out-candidates", required=True)
    parser.add_argument("--out-union-tsv", required=True)
    parser.add_argument("--out-union-bed", required=True)
    parser.add_argument("--log", required=True)
    return parser.parse_args()


def atomic_table(frame, path, header=True):
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary = tempfile.mkstemp(
        dir=output.parent, prefix=f".{output.name}.", suffix=".tmp"
    )
    os.close(descriptor)
    try:
        frame.to_csv(temporary, sep="\t", index=False, header=header)
        os.replace(temporary, output)
    except BaseException:
        Path(temporary).unlink(missing_ok=True)
        raise
```

Use this main aggregation flow:

```python
    if len(args.knn_enriched) != len(args.meltron_merged):
        raise ValueError("KNN and Meltron input lists must have equal lengths")
    selected_scales = []
    for knn_path, meltron_path in zip(args.knn_enriched, args.meltron_merged):
        selected, audit = select_final_windows(
            pd.read_csv(knn_path, sep="\t"),
            pd.read_csv(meltron_path, sep="\t"),
            settings,
            return_audit=True,
        )
        selected_scales.append(selected)
        log(
            f"{knn_path}: matched={audit['matched_windows']} "
            f"selected={audit['selected_windows']}",
            args.log,
        )
    candidates = pd.concat(selected_scales, ignore_index=True)
    candidates = candidates.sort_values(
        ["chrom", "window_start", "window_end", "window_bins"], kind="stable"
    ).reset_index(drop=True)
    regions = merge_candidate_windows(candidates, settings)
    bed = regions[["chrom", "region_start", "region_end", "region_id"]]
    atomic_table(candidates, args.out_candidates)
    atomic_table(regions, args.out_union_tsv)
    atomic_table(bed, args.out_union_bed, header=False)
```

When every selected frame is empty, construct `candidates` with the same columns as the first empty selected frame before sorting; the existing `merge_candidate_windows` columns then produce a valid header-only union TSV and a zero-byte BED.

- [ ] **Step 6: Update the CLI tests for three outputs and all-empty behavior**

Change the existing subprocess test to pass one-element lists and:

```python
        "--out-candidates", str(candidates_output),
        "--out-union-tsv", str(union_output),
        "--out-union-bed", str(bed_output),
```

Assert the evidence table keeps `SCALE_COLUMNS`, the union has the support columns, the BED has four tab-separated fields, and invalid input leaves all three previous outputs unchanged. Add one invocation with header-only KNN/Meltron inputs and assert successful header-only TSV outputs.

- [ ] **Step 7: Run candidate tests**

Run:

```bash
PYTHONDONTWRITEBYTECODE=1 pytest -q test/is_change/test_is_change_candidates.py
```

Expected: all tests pass.

- [ ] **Step 8: Commit the cross-scale aggregator**

```bash
git add -- \
  scripts/is_change_candidates.py \
  scripts/build_is_change_candidates.py \
  test/is_change/test_is_change_candidates.py
git diff --cached --check
git commit -m "feat: aggregate candidates across window scales"
```

### Task 6: Switch the production configuration and the whole DAG atomically

**Files:**
- Modify: `config/config.yaml:20-77`
- Modify: `Snakefile:1-256`
- Modify: `rules/compute_gap_qc.smk:1-84`
- Modify: `rules/sliding_window.smk:1-98`
- Modify: `rules/window_compare.smk:1-290`
- Modify: `rules/knn_empirical_pvalue.smk:1-48`
- Modify: `rules/knn_significant_heatmap.smk:1-111`
- Modify: `rules/meltron.smk:1-121`
- Modify: `rules/is_change.smk:1-143`
- Modify: `test/is_change/test_is_change_workflow.py:1-51`
- Create: `test/multiscale/test_multiscale_workflow.py`

Make these files one coherent commit: production config must never use the new schema while an active rule still reads `WINDOW_SIZE`, `STEP_SIZE`, or an unqualified window path.

- [ ] **Step 1: Write the failing production config and DAG contract test**

Create `test/multiscale/test_multiscale_workflow.py`:

~~~python
from pathlib import Path

import yaml


REPO = Path(__file__).resolve().parents[2]
SCALES = ["w25", "w50", "w75", "w100", "w125"]
BACKGROUND_ROOT = (
    "/share/home/xhhuang24/project/PanTE/background_pool/results/"
    "multiscale_4k/window_scales"
)


def read(relative):
    return (REPO / relative).read_text()


def test_config_has_exact_bin_derived_presets():
    config = yaml.safe_load(read("config/config.yaml"))
    assert "window_size" not in config
    assert "step_size" not in config
    assert config["resolution"] == 4000
    assert config["window_analysis"] == {
        "window_bins": [25, 50, 75, 100, 125],
        "step_fraction": 0.2,
    }
    root = BACKGROUND_ROOT
    assert [
        (p["resolution_bp"], p["window_bins"], p["step_bins"], p["file"])
        for p in config["knn_empirical_pvalue"]["background_presets"]
    ] == [
        (4000, 25, 5, f"{root}/100kb/window_compare/HiC_window_background.tsv"),
        (4000, 50, 10, f"{root}/200kb/window_compare/HiC_window_background.tsv"),
        (4000, 75, 15, f"{root}/300kb/window_compare/HiC_window_background.tsv"),
        (4000, 100, 20, f"{root}/400kb/window_compare/HiC_window_background.tsv"),
        (4000, 125, 25, f"{root}/500kb/window_compare/HiC_window_background.tsv"),
    ]


def test_one_scale_wildcard_dag_keeps_common_is_and_tad_targets():
    snakefile = read("Snakefile")
    assert "WINDOW_SCALES = build_window_scales(config)" in snakefile
    assert "SCALE_LABELS = tuple(WINDOW_SCALES)" in snakefile
    assert 'scale="w25|w50|w75|w100|w125"' in snakefile
    assert 'include: "rules/build_windows.smk"' not in snakefile
    assert "WINDOW_SIZE" not in snakefile
    assert "STEP_SIZE" not in snakefile
    for value in (
        "validated/manifest.validated.tsv", "logs/extract_balance",
        "logs/expected", "logs/oe", "/IS/", "SCALE_ALL_OUTPUTS",
        "MULTISCALE_ALL_OUTPUTS", "TAD_ALL_OUTPUTS",
    ):
        assert value in snakefile
    for scale in SCALES:
        assert scale in snakefile


def test_window_dependent_rules_are_scale_qualified():
    for relative in (
        "rules/compute_gap_qc.smk", "rules/sliding_window.smk",
        "rules/window_compare.smk", "rules/knn_empirical_pvalue.smk",
        "rules/knn_significant_heatmap.smk", "rules/meltron.smk",
    ):
        text = read(relative)
        assert "SCALE_ROOT" in text, relative
        assert "{scale}" in text, relative
    is_change = read("rules/is_change.smk")
    assert "MULTISCALE_ROOT" in is_change
    assert "SCALE_LABELS" in is_change
    for option in (
        "--knn-enriched {input.knn_enriched}",
        "--meltron-merged {input.meltron_merged}",
        "--out-candidates", "--out-union-tsv", "--out-union-bed",
    ):
        assert option in is_change


def test_runner_has_no_outer_scale_submission_loop():
    runner = read("run_snakemake.sh")
    assert "snakemake \\" in runner
    assert "-j 1000" in runner
    assert "for scale in" not in runner
    assert "dsub -s" not in runner


def test_minimal_fixture_expands_five_sibling_jobs_in_one_dag(tmp_path):
    import subprocess

    fixture = tmp_path / "Snakefile"
    fixture.write_text(
        """
SCALES = ["w25", "w50", "w75", "w100", "w125"]

rule all:
    input:
        expand("results/{scale}.done", scale=SCALES)

rule branch:
    output:
        "results/{scale}.done"
    shell:
        "touch {output}"
"""
    )
    result = subprocess.run(
        ["snakemake", "-n", "--printshellcmds", "--cores", "1", "-s", str(fixture)],
        cwd=tmp_path,
        text=True,
        capture_output=True,
    )
    output = result.stdout + result.stderr
    assert result.returncode == 0, output
    assert output.count("rule branch:") == 5
    for scale in SCALES:
        assert f"scale={scale}" in output
~~~

Update `test/is_change/test_is_change_workflow.py` to require `MULTISCALE_ROOT`, all three aggregate candidate filenames, list-valued KNN/Meltron inputs, and `--candidate-regions`; remove assertions for the old unqualified candidate path.

- [ ] **Step 2: Verify the tests fail on the single-scale DAG**

~~~bash
PYTHONDONTWRITEBYTECODE=1 pytest -q \
  test/multiscale/test_multiscale_workflow.py \
  test/is_change/test_is_change_workflow.py
~~~

- [ ] **Step 3: Put the approved geometry and only five absolute paths in config**

Replace scalar window keys with:

~~~yaml
resolution: 4000
window_analysis:
  window_bins: [25, 50, 75, 100, 125]
  step_fraction: 0.2
~~~

Replace `background_file` with:

~~~yaml
  background_presets:
    - {resolution_bp: 4000, window_bins: 25, step_bins: 5, file: "/share/home/xhhuang24/project/PanTE/background_pool/results/multiscale_4k/window_scales/100kb/window_compare/HiC_window_background.tsv"}
    - {resolution_bp: 4000, window_bins: 50, step_bins: 10, file: "/share/home/xhhuang24/project/PanTE/background_pool/results/multiscale_4k/window_scales/200kb/window_compare/HiC_window_background.tsv"}
    - {resolution_bp: 4000, window_bins: 75, step_bins: 15, file: "/share/home/xhhuang24/project/PanTE/background_pool/results/multiscale_4k/window_scales/300kb/window_compare/HiC_window_background.tsv"}
    - {resolution_bp: 4000, window_bins: 100, step_bins: 20, file: "/share/home/xhhuang24/project/PanTE/background_pool/results/multiscale_4k/window_scales/400kb/window_compare/HiC_window_background.tsv"}
    - {resolution_bp: 4000, window_bins: 125, step_bins: 25, file: "/share/home/xhhuang24/project/PanTE/background_pool/results/multiscale_4k/window_scales/500kb/window_compare/HiC_window_background.tsv"}
~~~

No production script or rule may duplicate or derive these locations.

- [ ] **Step 4: Load one ordered scale map in the Snakefile**

~~~python
from window_scale_config import build_window_scales

WINDOW_SCALES = build_window_scales(config)
SCALE_LABELS = tuple(WINDOW_SCALES)
SCALE_ROOT = "{}/window_scales/r{}".format(config["outdir"], config["resolution"])
MULTISCALE_ROOT = "{}/multiscale/r{}".format(config["outdir"], config["resolution"])

def get_scale_value(wildcards, key):
    return WINDOW_SCALES[wildcards.scale][key]

def get_scale_outdir(wildcards):
    return "{}/{}".format(SCALE_ROOT, wildcards.scale)

wildcard_constraints:
    scale="w25|w50|w75|w100|w125"
~~~

Delete `WINDOW_SIZE`, `STEP_SIZE`, `knn_heatmap_chrom_done_by_comp`, and the `rules/build_windows.smk` include.

- [ ] **Step 5: Qualify every window-dependent rule with `{scale}`**

Use the same path contract for outputs, inputs, logs, benchmarks, shell directories, and downstream dependencies:

| Family | Exact path below `SCALE_ROOT/{scale}` |
| --- | --- |
| Gap/window | `windows/{sample}/{sample}__{chrom}_*` and `logs/{gap_qc,windows}/{sample}.done` |
| Compare | `window_compare/{comparison}/{comparison}_{covariates,gaussian_metrics,tw,window_pair_metrics}.tsv` |
| KNN | `knn_empirical_pvalue/{comparison}/{comparison}_knn_enriched.tsv` |
| Heatmap | `knn_significant_heatmap/{comparison}/...` and corresponding logs |
| Meltron | `meltron/{comparison}/{comparison}_*.tsv` |

In `compute_gap_qc` and `sliding_window` use:

~~~python
    params:
        resolution=lambda w: get_scale_value(w, "resolution_bp"),
        window_size=lambda w: get_scale_value(w, "window_size_bp"),
        step_size=lambda w: get_scale_value(w, "step_size_bp"),
        scale_outdir=get_scale_outdir,
~~~

Keep balanced cool, O/E NPZ, CWorld IS, and TAD outputs under shared `OUTDIR`. Use scale-qualified QC/H5 inputs in window comparison, shared balanced cool inputs for Tracy-Widom, and `get_scale_value(w, "resolution_bp")` for TW. Delete unused `merge_all_window_pair_metrics`.

Update every checkpoint lookup to carry the same scale, including `checkpoints.sliding_window.get(scale=w.scale, sample=...)`; no checkpoint may resolve another scale's marker.

- [ ] **Step 6: Make the exact background audit an explicit KNN dependency**

Add before KNN:

~~~python
rule validate_knn_background:
    input:
        script=SCRIPT_DIR + "/scripts/validate_knn_background.py",
        background=lambda w: get_scale_value(w, "background_file"),
    output:
        audit=SCALE_ROOT + "/{scale}/audits/knn_background.json",
    log:
        SCALE_ROOT + "/{scale}/logs/knn_empirical_pvalue/background_validation.log",
    params:
        resolution=lambda w: get_scale_value(w, "resolution_bp"),
        window_bins=lambda w: get_scale_value(w, "window_bins"),
        step_bins=lambda w: get_scale_value(w, "step_bins"),
        knn_k=config["knn_empirical_pvalue"]["knn_k"],
    threads:
        4
    conda:
        "../env/SNAP-HiC-Diff.yaml"
    shell:
        r"""
        set -euo pipefail
        mkdir -p "$(dirname "{output.audit}")" "$(dirname "{log}")"
        python "{input.script}" --background "{input.background}" \
          --resolution-bp {params.resolution} \
          --window-bins {params.window_bins} \
          --step-bins {params.step_bins} \
          --knn-k {params.knn_k} --out "{output.audit}" > "{log}" 2>&1
        """
~~~

Make KNN consume both `audit` and that exact `background`, and pass `--config config/config.yaml` plus the three scale CLI options. Put KNN and heatmap paths under `SCALE_ROOT/{scale}`. Pass both roots in scan and chromosome modes:

~~~bash
--common-outdir "{OUTDIR}" \
--scale-outdir "{params.scale_outdir}"
~~~

An empty heatmap manifest remains valid; every declared chromosome job writes its no-op `.done` marker.

- [ ] **Step 7: Run Meltron per scale and aggregate exactly once per comparison**

Keep shared IS inputs but qualify all Meltron outputs, logs, and benchmarks. Replace candidate inputs with the ordered scale lists:

~~~python
knn_enriched=lambda w: expand(
    SCALE_ROOT + "/{scale}/knn_empirical_pvalue/{comparison}/{comparison}_knn_enriched.tsv",
    scale=SCALE_LABELS, comparison=w.comparison,
)
meltron_merged=lambda w: expand(
    SCALE_ROOT + "/{scale}/meltron/{comparison}/{comparison}_meltron_merged.tsv",
    scale=SCALE_LABELS, comparison=w.comparison,
)
~~~

The aggregate rule writes:

~~~python
candidates=MULTISCALE_ROOT + "/{comparison}/all_scale_candidates.tsv"
union_tsv=MULTISCALE_ROOT + "/{comparison}/candidate_union.tsv"
union_bed=MULTISCALE_ROOT + "/{comparison}/candidate_union.bed"
~~~

Pass all three CLI output options. Use `candidate_union.tsv` as the unchanged caller and plotter candidate input. Put caller outputs under `MULTISCALE_ROOT/{comparison}/is_change/` and the plot manifest under `MULTISCALE_ROOT/{comparison}/is_change/figures/manifest.tsv`. Do not change CWorld IS scale bands, calling thresholds, or caller/plotter algorithms.

- [ ] **Step 8: Make full rule all enumerate common, scale, aggregate, and TAD groups**

Define the common group:

~~~python
COMMON_ALL_OUTPUTS = [
    "data/manifest_mcool.tsv",
    OUTDIR + "/validated/manifest.validated.tsv",
] + expand(
    OUTDIR + "/logs/extract_balance/{sample}.done", sample=SAMPLES
) + expand(
    OUTDIR + "/logs/expected/{sample}_{stage}.done",
    sample=SAMPLES, stage=["cooltools", "to_npz"],
) + expand(
    OUTDIR + "/logs/oe/{sample}.done", sample=SAMPLES
) + expand(
    OUTDIR + "/IS/{sample}/{sample}_IS.tsv", sample=SAMPLES
)
~~~

Build `SCALE_ALL_OUTPUTS` by expanding all five labels over:

~~~python
SCALE_ROOT + "/{scale}/audits/knn_background.json"
SCALE_ROOT + "/{scale}/logs/{stage}/{sample}.done"
SCALE_ROOT + "/{scale}/window_compare/{comparison}/{comparison}_covariates.tsv"
SCALE_ROOT + "/{scale}/window_compare/{comparison}/{comparison}_gaussian_metrics.tsv"
SCALE_ROOT + "/{scale}/window_compare/{comparison}/{comparison}_tw.tsv"
SCALE_ROOT + "/{scale}/window_compare/{comparison}/{comparison}_window_pair_metrics.tsv"
SCALE_ROOT + "/{scale}/knn_empirical_pvalue/{comparison}/{comparison}_knn_enriched.tsv"
SCALE_ROOT + "/{scale}/logs/knn_significant_heatmap/{comparison}/{chrom}.done"
SCALE_ROOT + "/{scale}/meltron/{comparison}/{comparison}_meltron_merged.tsv"
~~~

Build `MULTISCALE_ALL_OUTPUTS` per comparison from evidence TSV, union TSV/BED, primary IS-change loci, and figure manifest. Then replace `rule all` input with:

~~~python
COMMON_ALL_OUTPUTS,
SCALE_ALL_OUTPUTS,
MULTISCALE_ALL_OUTPUTS,
TAD_ALL_OUTPUTS,
~~~

This is one DAG with five sibling branches. No scale depends on another, so all ready branches are eligible concurrently.

- [ ] **Step 9: Run focused tests and parse the real DAG**

~~~bash
PYTHONDONTWRITEBYTECODE=1 pytest -q \
  test/multiscale/test_window_scale_config.py \
  test/multiscale/test_validate_knn_background.py \
  test/multiscale/test_scale_provenance.py \
  test/multiscale/test_multiscale_workflow.py \
  test/cworld_is/test_prepare_meltron_intervals.py \
  test/cworld_is/test_merge_meltron_scores.py \
  test/is_change/test_is_change_candidates.py \
  test/is_change/test_is_change_workflow.py
CONDA_OFFLINE=true snakemake -n --cores 1 \
  -s Snakefile --configfile config/config.yaml all
~~~

Expected: tests pass; dry-run contains all five branches, aggregate IS-change, and TAD, with no ambiguous rule, wildcard error, or missing producer.

- [ ] **Step 10: Commit the coherent DAG switch**

~~~bash
git add -- config/config.yaml Snakefile \
  rules/compute_gap_qc.smk rules/sliding_window.smk \
  rules/window_compare.smk rules/knn_empirical_pvalue.smk \
  rules/knn_significant_heatmap.smk rules/meltron.smk rules/is_change.smk \
  test/is_change/test_is_change_workflow.py \
  test/multiscale/test_multiscale_workflow.py
git diff --cached --check
git commit -m "feat: run five window scales in one DAG"
~~~

### Task 7: Document and verify the complete local handoff

**Files:**
- Modify: `README.md`

- [ ] **Step 1: Replace single-window documentation with the multiscale contract**

Document:

| Label | Window bins | Window bp | Step bins | Step bp |
| --- | ---: | ---: | ---: | ---: |
| `w25` | 25 | 100,000 | 5 | 20,000 |
| `w50` | 50 | 200,000 | 10 | 40,000 |
| `w75` | 75 | 300,000 | 15 | 60,000 |
| `w100` | 100 | 400,000 | 20 | 80,000 |
| `w125` | 125 | 500,000 | 25 | 100,000 |

State explicitly:

- the five production absolute background paths live only in `config/config.yaml` and are read in place;
- `results/window_scales/r4000/w*/` holds scale-dependent windows, comparisons, KNN, diagnostics, and Meltron;
- `results/multiscale/r4000/<comparison>/all_scale_candidates.tsv` is the evidence ledger;
- `candidate_union.tsv` and `candidate_union.bed` are the any-scale union with support columns;
- primary IS-change still requires at least two CWorld IS scale bands;
- header-only empty outputs are successful results;
- one manual `dsub -s run_snakemake.sh` starts one full DAG whose ready scale branches are eligible concurrently.

- [ ] **Step 2: Run the complete tracked test suite**

Use only tracked tests so unrelated untracked user fixtures are not imported:

~~~bash
PYTHONDONTWRITEBYTECODE=1 pytest --import-mode=importlib -q \
  $(git ls-files 'test/**/*.py')
~~~

Expected: all tracked tests pass.

- [ ] **Step 3: Verify shells, offline environments, real config, and real backgrounds**

~~~bash
bash -n run_snakemake.sh config/dsub_submit.sh
CONDA_OFFLINE=true bash scripts/conda_envs.sh verify
CONDA_OFFLINE=true snakemake -n --cores 1 \
  -s Snakefile --configfile config/config.yaml all
cd /share/home/xhhuang24/project/PanTE/background_pool
PYTHONDONTWRITEBYTECODE=1 python scripts/validate_multiscale_backgrounds.py \
  --config config/config.yaml
~~~

Expected: shell syntax and environment checks succeed; dry-run has no DAG errors; producer validation reports `[OK]` for 100/200/300/400/500 kb.

- [ ] **Step 4: Review only intended source changes**

Return to the project and run:

~~~bash
git status --short
git diff --check
git diff -- README.md config/config.yaml Snakefile rules scripts test
~~~

Confirm:

- no unrelated dirty or untracked path is staged;
- old unqualified window outputs are not inputs to new targets;
- there is one scale wildcard rather than copied rule families;
- no background file is copied, linked, regenerated, or edited;
- KNN, Meltron, and IS-change thresholds are unchanged;
- every empty-table path retains its final schema.

- [ ] **Step 5: Commit documentation**

~~~bash
git add -- README.md
git diff --cached --check
git commit -m "docs: explain multiscale rule all"
~~~

### Task 8: Submit one full-DAG parent job, monitor it, and prove rule all complete

**Files:**
- No source files; generated results and scheduler logs remain untracked.

**Submission invariant:** One successful attempt begins with exactly one manual `dsub -s run_snakemake.sh`. That parent runs one Snakemake DAG and may submit many ready rule jobs through `config/dsub_submit.sh`. Never submit one parent per scale, add an outer scale loop, or wait for one scale before making another eligible.

- [ ] **Step 1: Authenticate and inspect live Donau capacity**

Run on the login node:

~~~bash
dlogin
dnode | head -20
dqueue
~~~

Expected: authentication succeeds and the `arm` queue is visible. Record queue pressure. The parent requests 10 cores; current child maximum is 80, below the 128-core arm node limit. If the queue is busy, allow jobs to remain pending rather than serializing scales or changing analysis geometry.

- [ ] **Step 2: Repeat final preflight immediately before submission**

~~~bash
test -x run_snakemake.sh
test -x config/dsub_submit.sh
CONDA_OFFLINE=true bash scripts/conda_envs.sh verify
CONDA_OFFLINE=true snakemake -n --cores 1 \
  -s Snakefile --configfile config/config.yaml all
~~~

Expected: launchers are executable, all compute-node Conda environments already exist offline, and the entire DAG parses.

- [ ] **Step 3: Make the one manual parent submission**

Run exactly once:

~~~bash
dsub -s run_snakemake.sh
~~~

Capture the parent job ID. Do not issue scale-specific `dsub` commands.

- [ ] **Step 4: Monitor parent and children to terminal state**

Use the captured ID:

~~~bash
djob -l PARENT_JOB_ID
dpeek PARENT_JOB_ID
djob -ll PARENT_JOB_ID
~~~

Also inspect `logs/cluster/<rule>_<jobid>.out` and `.err` for child failures. The parent Snakemake log should show jobs from more than one `w*` branch RUNNING/PENDING together once shared dependencies are ready. Require parent state `SUCCEEDED`, then review `cpuUtil`, `MEM_MAX_SUM`, `EXIT_MESSAGE`, and `MRUN_TIME`.

If a parent or child fails:

1. diagnose the first root cause from `djob -ll`, parent output, and the matching cluster log;
2. implement the smallest in-scope fix;
3. rerun the focused test, tracked suite, environment verification, and real-config dry-run;
4. submit a new full-DAG attempt with one `dsub -s run_snakemake.sh`.

A retry remains one full DAG; never retry by manually submitting individual scales. Snakemake may reuse complete new multiscale targets, but old unqualified single-window outputs remain ineligible.

- [ ] **Step 5: Prove full rule-all completion and accept valid empty results**

~~~bash
CONDA_OFFLINE=true snakemake -n --cores 1 \
  -s Snakefile --configfile config/config.yaml all
find results/window_scales/r4000 \
  -path '*/audits/knn_background.json' -type f -print
find results/multiscale/r4000 -type f \
  \( -name 'all_scale_candidates.tsv' \
     -o -name 'candidate_union.tsv' \
     -o -name 'candidate_union.bed' \
     -o -name '*_is_change_loci.tsv' \
     -o -name 'manifest.tsv' \) -print
~~~

Expected:

- Snakemake prints `Nothing to be done` for `all`;
- exactly five audit JSON files exist, one per `w25/w50/w75/w100/w125`;
- every comparison has evidence, union TSV/BED, final IS-change, and plot-manifest paths;
- TSVs retain headers even with zero data rows;
- a zero-byte union BED and header-only final tables are accepted;
- shared convert/balance/O-E/IS products and every configured TAD target are complete;
- no generated result or scheduler log is committed.
