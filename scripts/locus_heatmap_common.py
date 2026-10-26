"""Shared identity, path and schema helpers for the locus heatmap rules.

The locus identity deliberately reuses `plot_is_change_loci.locus_manifest_id`
so the diagnostic rule and this rule can never disagree about which locus a
figure belongs to.
"""

from pathlib import Path

import pandas as pd

from plot_is_change_loci import locus_manifest_id


BATCH_COLUMNS = (
    "batch_id", "locus_id", "comparison", "region_id", "chrom",
    "event_start", "event_end", "summit", "is_change_type",
    "rank_within_region", "position_state", "strength_state", "evidence_tier",
    "png", "pdf",
)

MANIFEST_COLUMNS = (
    "batch_id", "locus_id", "comparison", "region_id", "chrom",
    "event_start", "event_end", "plot_start", "plot_end", "status",
    "gap_scale", "png", "pdf",
)

INPUT_COLUMNS = (
    "comparison", "region_id", "chrom", "event_start", "event_end", "summit",
    "is_change_type", "confidence_tier", "rank_within_region",
    "position_state", "strength_state", "evidence_tier",
)

STATUSES = (
    "ok",
    "no_coverage",
    "missing_cooler",
    "too_wide",
    "no_boundary",
    "failed",
)

BATCH_DIGITS = 4


def frame_locus_ids(frame: pd.DataFrame) -> pd.Series:
    """Return the stable locus identity for every row, without inventing a key."""
    return frame.apply(lambda row: locus_manifest_id(row), axis=1)


def require_annotated_columns(frame: pd.DataFrame, path) -> None:
    missing = [column for column in INPUT_COLUMNS if column not in frame.columns]
    if missing:
        raise ValueError(
            "annotated loci {} missing columns: {}".format(path, ", ".join(sorted(missing)))
        )


def sort_loci(frame: pd.DataFrame) -> pd.DataFrame:
    """Deterministic order, so equal inputs always produce equal batch ids."""
    return frame.sort_values(
        ["chrom", "event_start", "event_end", "region_id", "rank_within_region", "locus_id"],
        kind="stable",
        na_position="last",
    ).reset_index(drop=True)


def assign_batches(frame: pd.DataFrame, loci_per_batch: int) -> pd.DataFrame:
    if loci_per_batch <= 0:
        raise ValueError("loci_per_batch must be positive")
    frame = frame.copy()
    frame["batch_id"] = [
        "b{:0{width}d}".format(index // loci_per_batch, width=BATCH_DIGITS)
        for index in range(len(frame))
    ]
    return frame


def figure_basename(comparison: str, region_id, rank_within_region) -> str:
    return "{}_region_{}_locus_{}".format(comparison, region_id, rank_within_region)


def figure_paths(directory: Path, comparison: str, region_id, rank, formats) -> dict:
    base = figure_basename(comparison, region_id, rank)
    return {fmt: str((directory / f"{base}.{fmt}").resolve()) for fmt in formats}


def write_atomic(frame: pd.DataFrame, path: Path, columns) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name("." + path.name + ".tmp")
    try:
        frame.loc[:, list(columns)].to_csv(temporary, sep="\t", index=False)
        temporary.replace(path)
    except BaseException:
        temporary.unlink(missing_ok=True)
        raise
