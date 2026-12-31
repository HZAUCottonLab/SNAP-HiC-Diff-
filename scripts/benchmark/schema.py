"""Unified call tables: track projection, duplicate collapse, validation and run outcomes.

Every adapter returns native calls; only this module turns them into files, so all
tools share one grid, one tie-break order and one missing-value convention.
"""
import os
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd

from benchmark.contract import load_contract

TRACK_BP = {"unified_20kb": 20000, "native_4kb": 4000}
WEAKENED, STRENGTHENED, UNRESOLVED = "weakened_in_B", "strengthened_in_B", "unresolved"
CLASS_DIRECTION = {"lost_in_B": WEAKENED, WEAKENED: WEAKENED,
                   "gained_in_B": STRENGTHENED, STRENGTHENED: STRENGTHENED}
CELL_KEY = ["tool", "comparison", "split", "track"]
OUTCOME_COLUMNS = CELL_KEY + ["outcome", "exit_code", "wall_seconds", "cpu_seconds", "peak_rss_gb",
                              "tool_version", "command", "log_path", "reason"]


class SchemaError(ValueError):
    """A table breaks the contract; the message names the rule."""


def _spec(kind):
    return load_contract()["output_schema"][f"{kind}_calls"]


def columns(kind):
    return [column["name"] for column in _spec(kind)["columns"]]


def file_name(tool, comparison, split, track, suffix):
    return f"{tool}.{comparison}.{split}.{track}.{suffix}"


def _best_first(frame):
    """Locked order: score, raw p, tie statistic, |delta_bs| (NA last), coordinate, parent id.

    ``tie_statistic`` is an optional native column (larger = more differential) for tools whose
    p-values underflow to 0; without it such ties would favour the first chromosome.
    """
    order = frame.assign(
        _score=-frame["score"], _p=frame["pvalue"].astype(float),
        _tie=-frame["tie_statistic"].astype(float) if "tie_statistic" in frame else np.nan,
        _delta=-frame["delta_bs"].astype(float).abs() if "delta_bs" in frame else np.nan,
        _id=frame["parent_id" if "parent_id" in frame else "domain_id"].fillna("").astype(str),
    )
    position = ["chrom", "point_bp"] if "point_bp" in frame else ["chrom", "start", "end"]
    return order.sort_values(["_score", "_p", "_tie", "_delta", *position, "_id"], kind="stable",
                             na_position="last").drop(columns=["_score", "_p", "_tie", "_delta", "_id"])


def _finish(frame, kind):
    frame = frame.assign(rank=np.arange(1, len(frame) + 1))
    for spec in _spec(kind)["columns"]:
        name = spec["name"]
        if name not in frame:
            frame[name] = np.nan if spec["type"] == "float" else None
        if spec["type"] == "float":
            frame[name] = frame[name].astype(float)
        elif spec["type"] == "int":
            frame[name] = frame[name].astype("int64")
        elif spec["type"] == "bool":
            frame[name] = frame[name].astype(bool)
        else:
            frame[name] = frame[name].astype(object)
    return frame[columns(kind)].sort_values(["chrom", "start", "end", "rank"]).reset_index(drop=True)


def boundary_table(native, chrom_sizes, *, tool, tool_version, comparison, split, track):
    """Project native calls to one track, keep the best call per bin, then rank.

    ``native`` needs chrom, point_bp, score, information_resolution, native_unit and
    called_default; the other schema columns default to missing or unresolved.
    """
    frame = native.copy()
    defaults = {"direction": UNRESOLVED, "change_class": UNRESOLVED, "derived": False,
                "parent_id": None, "pvalue": np.nan, "qvalue": np.nan,
                "bs_a": np.nan, "bs_b": np.nan, "delta_bs": np.nan}
    for name, value in defaults.items():
        if name not in frame:
            frame[name] = value
    size = TRACK_BP[track]
    length = frame["chrom"].map(chrom_sizes)
    if length.isna().any():
        raise SchemaError("a call lies on an unknown chromosome")
    if ((frame["point_bp"] < 0) | (frame["point_bp"] > length)).any():
        raise SchemaError("a call lies outside its chromosome")
    # An interval may end exactly at the chromosome end; that endpoint belongs to the last bin.
    inside = np.minimum(frame["point_bp"], length - 1).astype("int64")
    frame["start"] = inside // size * size
    frame["end"] = np.minimum(frame["start"] + size, length).astype("int64")
    frame = _best_first(frame).drop_duplicates(["chrom", "start"])
    if track == "unified_20kb":
        frame["point_bp"] = frame["start"] + size // 2
    frame = frame.assign(tool=tool, tool_version=tool_version, comparison=comparison, split=split, track=track)
    return validate_boundary(_finish(frame, "boundary"))


def domain_table(native, *, tool, tool_version, comparison, split, track="unified_20kb"):
    """Rank domain calls; one row per interval, the best one when an interval was tested twice."""
    frame = native.copy()
    for name, value in {"direction": UNRESOLVED, "derived": False, "pvalue": np.nan, "qvalue": np.nan}.items():
        if name not in frame:
            frame[name] = value
    frame = _best_first(frame).drop_duplicates("domain_id")
    frame = frame.assign(tool=tool, tool_version=tool_version, comparison=comparison, split=split, track=track)
    return validate_domain(_finish(frame, "domain"))


def domain_endpoints(domains):
    """Both endpoints of every domain; the bin collapse later keeps the best score of a shared endpoint."""
    keep = domains.drop(columns=["start", "end"]).assign(
        parent_id=domains["domain_id"], derived=True, native_unit="domain_interval")
    return pd.concat([keep.assign(point_bp=domains[side]) for side in ("start", "end")], ignore_index=True)


def boundaries_to_domains(boundaries, domains, tolerance=None):
    """Derived domain calls: a domain takes the best call within tolerance of either endpoint."""
    if tolerance is None:
        tolerance = load_contract()["output_schema"]["matching"]["primary_tolerance_bp"]
    rows = []
    calls = {chrom: group for chrom, group in boundaries.groupby("chrom")}
    for domain in domains.itertuples():
        group = calls.get(domain.chrom)
        if group is None:
            continue
        near = np.minimum((group["point_bp"] - domain.start).abs(), (group["point_bp"] - domain.end).abs())
        hit = group[near <= tolerance]
        if hit.empty:
            continue
        best = hit.loc[hit["rank"].idxmin()]
        rows.append({"domain_id": domain.domain_id, "chrom": domain.chrom, "start": domain.start,
                     "end": domain.end, "domain_source": domain.domain_source, "derived": True,
                     **{name: best[name] for name in ("information_resolution", "direction", "score",
                                                      "pvalue", "qvalue", "called_default")}})
    return pd.DataFrame(rows, columns=["domain_id", "chrom", "start", "end", "domain_source", "derived",
                                       "information_resolution", "direction", "score", "pvalue", "qvalue",
                                       "called_default"])


def _require(condition, message):
    if not condition:
        raise SchemaError(message)


def _validate(frame, kind):
    spec = _spec(kind)
    _require(list(frame.columns) == columns(kind), f"{kind} columns differ from the contract")
    for column in spec["columns"]:
        name, values = column["name"], frame[column["name"]]
        optional = column.get("nullable") or name == "parent_id"
        _require(optional or not values.isna().any(), f"{name} has missing values")
        if "allowed" in column:
            wrong = set(values.dropna()) - set(column["allowed"])
            _require(not wrong, f"{name} has invalid values: {sorted(wrong)}")
        if column["type"] == "int":
            _require(pd.api.types.is_integer_dtype(values) or frame.empty, f"{name} is not integer")
        if column["type"] == "bool":
            _require(pd.api.types.is_bool_dtype(values) or frame.empty, f"{name} is not boolean")
    _require(not frame.duplicated(spec["unique_key"]).any(), f"duplicate {kind} unique_key")
    if frame.empty:
        return frame
    for name in CELL_KEY:
        _require(frame[name].nunique() == 1, f"a file holds one {name}")
    _require(np.isfinite(frame["score"]).all(), "score must be finite")
    ranked = frame.sort_values("rank")
    _require(ranked["rank"].tolist() == list(range(1, len(frame) + 1)), "rank must be 1..N without gaps")
    _require((ranked["score"].diff().dropna() <= 0).all(), "rank does not follow score")
    _require((frame["start"] >= 0).all() and (frame["end"] > frame["start"]).all(), "invalid interval")
    for name in ("pvalue", "qvalue"):
        values = frame[name].dropna()
        _require(values.between(0, 1).all(), f"{name} outside [0, 1]")
    ordered = frame.sort_values(["chrom", "start", "end", "rank"]).index
    _require(ordered.equals(frame.index), "rows are not sorted by chrom, start, end, rank")
    return frame


def validate_boundary(frame):
    _validate(frame, "boundary")
    if frame.empty:
        return frame
    size = TRACK_BP[frame["track"].iloc[0]]
    _require((frame["start"] % size == 0).all(), "start is off the track grid")
    _require((frame["end"] - frame["start"] <= size).all(), "bin is wider than the track")
    _require(frame["information_resolution"].isin([4000, 20000]).all(), "unknown information_resolution")
    if frame["track"].iloc[0] == "unified_20kb":
        _require((frame["point_bp"] == frame["start"] + size // 2).all(), "unified point_bp is not the bin centre")
    else:
        allowed = load_contract()["resolution_tracks"]["native_4kb"]["tools"]
        _require(frame["tool"].iloc[0] in allowed, "tool has no native_4kb track")
        _require((frame["information_resolution"] == 4000).all(), "native_4kb calls carry 4000 bp information")
    expected = frame["change_class"].map(CLASS_DIRECTION)
    _require((expected.isna() | expected.eq(frame["direction"])).all(), "change_class contradicts direction")
    _require((~frame["derived"] | frame["parent_id"].notna()).all(), "derived call without parent_id")
    return frame


def validate_domain(frame):
    return _validate(frame, "domain")


def write_table(frame, path):
    """Atomic TSV write, so a killed run never leaves half a table."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    handle, name = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.", suffix=".tmp")
    os.close(handle)
    try:
        frame.to_csv(name, sep="\t", index=False, na_rep="NA", header=not str(path).endswith(".bed"))
        os.replace(name, path)
    finally:
        Path(name).unlink(missing_ok=True)
    return path


def read_table(path, kind=None):
    """Read a harness table. The split called "null" must not turn into a missing value."""
    frame = pd.read_csv(path, sep="\t", keep_default_na=False, na_values=["NA"])
    if kind is None:
        return frame
    for column in _spec(kind)["columns"]:
        if frame.empty and column["type"] == "bool":
            frame[column["name"]] = frame[column["name"]].astype(bool)
    return {"boundary": validate_boundary, "domain": validate_domain}[kind](frame)


def read_bed(path):
    frame = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"],
                        comment="#", dtype={0: str})
    return frame.astype({"start": "int64", "end": "int64"})


def project_evaluable(units, chrom_sizes, track):
    """Units a tool could have called, as distinct bins of the track."""
    size = TRACK_BP[track]
    start = units["start"].to_numpy() // size * size
    frame = pd.DataFrame({"chrom": units["chrom"].to_numpy(), "start": start}).drop_duplicates()
    frame["end"] = np.minimum(frame["start"] + size, frame["chrom"].map(chrom_sizes)).astype("int64")
    return frame.sort_values(["chrom", "start"]).reset_index(drop=True)


# ── outcomes ─────────────────────────────────────────────────────────────────

def record_outcome(path, record):
    """Append one cell outcome. A failed cell must say why, and a cell is recorded once."""
    allowed = load_contract()["resolution_tracks"]["native_4kb"]["competitor_stress_test"]["outcome_values"]
    _require(set(record) == set(OUTCOME_COLUMNS), "outcome record has wrong fields")
    _require(record["outcome"] in allowed, f"invalid outcome {record['outcome']}")
    _require(record["outcome"] == "success" or record["reason"], "a failed cell needs a reason")
    path = Path(path)
    old = read_table(path) if path.exists() else pd.DataFrame(columns=OUTCOME_COLUMNS)
    clean = {key: " ".join(str(value).split()) if isinstance(value, str) else value for key, value in record.items()}
    rows = old.to_dict("records") + [clean]
    frame = pd.DataFrame(rows, columns=OUTCOME_COLUMNS)
    _require(not frame.duplicated(CELL_KEY).any(), "this cell already has an outcome")
    return write_table(frame, path)


def missing_cells(expected, outcomes):
    """Expected (tool, comparison, split, track) cells that have no recorded outcome."""
    done = set(map(tuple, outcomes[CELL_KEY].astype(str).to_numpy()))
    return [cell for cell in map(tuple, expected) if cell not in done]
