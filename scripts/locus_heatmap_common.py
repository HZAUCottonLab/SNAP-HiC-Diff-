"""Shared identity, path and schema helpers for the locus heatmap rules.

The locus identity deliberately reuses `plot_is_change_loci.locus_manifest_id`
so the diagnostic rule and this rule can never disagree about which locus a
figure belongs to.
"""

from pathlib import Path
import json

import pandas as pd

from plot_is_change_loci import locus_manifest_id


BATCH_COLUMNS = (
    "batch_id", "locus_id", "comparison", "region_id", "chrom",
    "event_start", "event_end", "summit", "is_change_type",
    "rank_within_region", "point_state", "point_source", "point_bp", "evidence_tier",
    "png", "pdf",
)

MANIFEST_COLUMNS = (
    "batch_id", "locus_id", "comparison", "region_id", "chrom",
    "event_start", "event_end", "plot_start", "plot_end", "status",
    "gap_scale", "png", "pdf",
    "config_sha256", "boundaries_a_sha256", "boundaries_b_sha256",
    "provenance_sha256", "track_inputs_sha256", "layout_version", "status_detail",
)

INPUT_COLUMNS = (
    "comparison", "region_id", "chrom", "event_start", "event_end", "summit",
    "is_change_type", "confidence_tier", "rank_within_region",
    "point_state", "point_source", "point_bp", "evidence_tier",
)

# The order of this tuple is load-bearing, not cosmetic: `state_round_slots`
# deals loci round-robin in exactly this order, so it fixes every batch id that
# `batches.tsv` records. Reordering it rewrites the deal, moves loci between
# batches, and orphans figures that prune would then delete. (Which state a
# locus gets — "strengthened" vs "weakened" for a boundary in both samples — is
# decided upstream by the classifier, never by this order.)
POINT_STATES = (
    "strengthened_in_B",
    "weakened_in_B",
    "lost_in_B",
    "gained_in_B",
    "shifted_in_B",
    "boundary_in_both",
    "not_at_boundary",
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
    require_known_states(frame, path)


def require_known_states(frame: pd.DataFrame, path=None) -> None:
    """Reject any `point_state` the classifier could not have produced.

    A table written by the previous annotation method carries no `point_state`
    at all and is caught as a missing column; one that carries a value outside
    `POINT_STATES` is a different contract and must not be silently batched as
    if it were this one. Matching is exact: a padded or renamed value is an
    error to be fixed upstream, never coerced here.

    `shifted_in_B` and `boundary_in_both` do not occur in the current dataset
    but are part of the vocabulary, so they are accepted like any other.
    """
    if "point_state" not in frame.columns:
        raise ValueError("missing point_state column")
    observed = frame["point_state"]
    unknown = sorted(set(observed.dropna().astype(str)) - set(POINT_STATES))
    blank = int(observed.isna().sum())
    if blank:
        unknown.append("<blank>")
    if unknown:
        where = "" if path is None else " in {}".format(path)
        raise ValueError(
            "unknown point_state: {}{}".format(", ".join(unknown), where)
        )


def sort_loci(frame: pd.DataFrame) -> pd.DataFrame:
    """Deterministic order, so equal inputs always produce equal batch ids."""
    return frame.sort_values(
        ["chrom", "event_start", "event_end", "region_id", "rank_within_region", "locus_id"],
        kind="stable",
        na_position="last",
    ).reset_index(drop=True)


def state_round_slots(states) -> list:
    """Deal-order position for every row, round-robin across the states present.

    Each round takes one locus from every state present, in `POINT_STATES`
    order. A frame whose loci all share one state therefore degenerates to the
    frame's own order, so existing contiguous batch boundaries survive.

    Only the states present are dealt: `POINT_STATES` is the full accepted
    vocabulary, not a guarantee that every state occurs in a given dataset.
    """
    seen = set(states)
    present = [state for state in POINT_STATES if state in seen]
    rank = {state: index for index, state in enumerate(present)}
    width = len(present)
    dealt = {state: 0 for state in present}
    slots = []
    for state in states:
        position = dealt[state]
        dealt[state] += 1
        slots.append(position * width + rank[state])
    return slots


def assign_batches(frame: pd.DataFrame, loci_per_batch: int) -> pd.DataFrame:
    if loci_per_batch <= 0:
        raise ValueError("loci_per_batch must be positive")
    frame = frame.copy()
    require_known_states(frame)
    if frame.empty:
        frame["batch_id"] = pd.Series(dtype="object")
        return frame
    slots = pd.Series(state_round_slots(frame["point_state"].tolist()), index=frame.index)
    # A state that runs dry leaves unused slot numbers, so the raw deal order
    # has holes. Rank it densely first: the deal order is preserved, every
    # batch but the last fills to `loci_per_batch`, and the id sequence stays
    # `b0000..b00NN` with no gaps. When every state is the same size the slots
    # are already gapless and this changes nothing.
    deal = slots.rank(method="first").astype(int) - 1
    frame["batch_id"] = [
        "b{:0{width}d}".format(value // loci_per_batch, width=BATCH_DIGITS)
        for value in deal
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


def write_json_if_changed(path: Path, payload: dict) -> bool:
    """Atomically publish canonical JSON, preserving mtime for equal content."""
    text = json.dumps(payload, sort_keys=True, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    path = Path(path)
    if path.exists() and path.read_text(encoding="utf-8") == text:
        return False
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name("." + path.name + ".tmp")
    try:
        temporary.write_text(text, encoding="utf-8")
        temporary.replace(path)
    except BaseException:
        temporary.unlink(missing_ok=True)
        raise
    return True


def plain_output_path(path, root):
    """Keep lexical paths inside root, rejecting links before any resolution."""
    import os
    path, root = Path(path), Path(root)
    if '..' in path.parts:
        raise ValueError(f'output path contains traversal: {path}')
    path = Path(os.path.abspath(path))
    root = Path(os.path.abspath(root))
    if not path.is_relative_to(root):
        raise ValueError(f'output path escapes output root: {path}')
    current = root
    if current.is_symlink():
        raise ValueError(f'symlink output root: {current}')
    if current.exists() and not current.is_dir():
        raise ValueError(f'output root is not a directory: {current}')
    for part in path.relative_to(root).parts:
        current = current / part
        if current.is_symlink():
            raise ValueError(f'symlink output path: {current}')
        if current.exists():
            if current != path and not current.is_dir():
                raise ValueError(f'output path parent is not a directory: {current}')
            if current == path and not current.is_file():
                raise ValueError(f'output path is not a regular file: {current}')
    return path


def output_paths(locus, formats, output_root=None):
    """Validate requested scalar destinations before rendering or auditing."""
    result = {}
    for fmt in formats:
        value = locus.get(fmt)
        if value is None or pd.isna(value) or not str(value).strip():
            raise ValueError(f"locus {locus['locus_id']} missing {fmt} output path")
        path = Path(str(value).strip())
        if path.suffix.lower() != '.' + fmt:
            raise ValueError(f"locus {locus['locus_id']} {fmt} output path has wrong suffix: {path}")
        if output_root is not None:
            plain_output_path(path, output_root)
        result[fmt] = str(path)
    return result


def reject_output_symlinks(root):
    """Check every entry, including non-images and dangling/directory links."""
    import os
    root = Path(root)
    plain_output_path(root, root)
    for directory, directories, files in os.walk(root, followlinks=False):
        for name in directories + files:
            path = Path(directory) / name
            if path.is_symlink():
                raise ValueError(f'symlink in output root: {path}')
