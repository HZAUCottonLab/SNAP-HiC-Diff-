"""Validate the locus_heatmap configuration block."""

from collections.abc import Mapping, Sequence
import csv
from dataclasses import dataclass
from math import isfinite
from pathlib import Path
from typing import Any
import warnings


def _invalid(message: str) -> ValueError:
    return ValueError(f"ERROR[LOCUS_HEATMAP_CONFIG_INVALID] {message}")


def _required(raw: Mapping[str, Any], name: str) -> Any:
    try:
        return raw[name]
    except KeyError as error:
        raise _invalid(f"missing={name}") from error


def _mapping(value: Any, name: str) -> Mapping[str, Any]:
    if not isinstance(value, Mapping):
        raise _invalid(f"{name} must be a mapping")
    return value


def _sequence(value: Any, name: str) -> tuple[Any, ...]:
    if isinstance(value, (str, bytes)) or not isinstance(value, Sequence):
        raise _invalid(f"{name} must be a sequence")
    return tuple(value)


def _positive_int(value: Any, name: str) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value <= 0:
        raise _invalid(f"{name} must be a positive integer")
    return value


def _positive_float(value: Any, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise _invalid(f"{name} must be finite and positive")
    try:
        result = float(value)
    except OverflowError as error:
        raise _invalid(f"{name} must be finite and positive") from error
    if not isfinite(result) or result <= 0:
        raise _invalid(f"{name} must be finite and positive")
    return result


def parse_drop_percent(value: Any) -> float:
    name = 'drop_lowest_delta_is_percent'
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise _invalid(f'{name} must be a finite number from 0 to 100')
    try:
        result = float(value)
    except OverflowError as error:
        raise _invalid(f'{name} must be a finite number from 0 to 100') from error
    if not isfinite(result) or not 0 <= result <= 100:
        raise _invalid(f'{name} must be a finite number from 0 to 100')
    return result


def _percentiles(value: Any, name: str) -> tuple[float, float]:
    raw = _sequence(value, name)
    if len(raw) != 2:
        raise _invalid(f"{name} must contain exactly two values")
    low, high = (_positive_float(item, name) for item in raw)
    if not 0 <= low < high <= 100:
        raise _invalid(f"{name} must satisfy 0 <= low < high <= 100")
    return low, high


PANEL_NAMES = ("raw", "iced", "ln_oe", "gap_filled", "zscore", "gaussian", "delta")
REQUIRED_PANELS = PANEL_NAMES
FORMATS = ("png", "pdf")


@dataclass(frozen=True)
class LocusHeatmapSettings:
    enabled: bool
    loci_per_batch: int
    context_bp: int
    resolution: int
    panels: tuple[str, ...]
    colour_percentiles: tuple[float, float]
    delta_percentiles: tuple[float, float]
    dpi: int
    formats: tuple[str, ...]
    gap_scale: str
    max_bins: int
    max_fill_gap_bins: int = 2
    is_window_bp: int = 32000
    layout_version: str = 'tracks_v2'
    drop_lowest_delta_is_percent: float = 20.0
    aggregate_half_width_bp: int = 200000

    @property
    def aggregate_half_bins(self):
        return self.aggregate_half_width_bp // self.resolution


def parse_locus_heatmap_settings(
    config: Mapping[str, Any], resolution: int
) -> LocusHeatmapSettings:
    config = _mapping(config, "config")
    raw = _mapping(_required(config, "locus_heatmap"), "locus_heatmap")

    enabled = _required(raw, "enabled")
    if not isinstance(enabled, bool):
        raise _invalid("enabled must be a boolean")

    panels = _sequence(_required(raw, "panels"), "panels")
    unknown = set(panels).difference(PANEL_NAMES)
    if unknown:
        raise _invalid("panels contains unknown entries: " + ", ".join(sorted(unknown)))
    missing = set(REQUIRED_PANELS).difference(panels)
    if missing:
        raise _invalid("panels must list every required panel: " + ", ".join(sorted(missing)))
    if len(set(panels)) != len(panels):
        raise _invalid("panels must not contain duplicates")

    formats = _sequence(_required(raw, "formats"), "formats")
    if not formats:
        raise _invalid("formats must not be empty")
    unknown_formats = set(formats).difference(FORMATS)
    if unknown_formats:
        raise _invalid("formats contains unknown entries: " + ", ".join(sorted(unknown_formats)))
    if len(set(formats)) != len(formats):
        raise _invalid("formats must not contain duplicates")

    configured_resolution = _positive_int(_required(raw, "resolution"), "resolution")
    if configured_resolution != resolution:
        raise _invalid(
            "resolution must equal the pipeline resolution "
            f"{resolution}, got {configured_resolution}"
        )

    context = _positive_int(_required(raw, "context_bp"), "context_bp")
    if context % configured_resolution:
        raise _invalid("context_bp must align to the 4 kb grid")

    gap_scale = _required(raw, "gap_scale")
    if not isinstance(gap_scale, str) or not gap_scale.strip():
        raise _invalid("gap_scale must be a non-empty string")

    max_fill = raw.get('max_fill_gap_bins', 2)
    if isinstance(max_fill, bool) or not isinstance(max_fill, int) or max_fill < 0:
        raise _invalid('max_fill_gap_bins must be a nonnegative integer')
    is_window = _positive_int(raw.get('is_window_bp', 32000), 'is_window_bp')
    if is_window % configured_resolution:
        raise _invalid('is_window_bp must align to resolution')
    half_width = _positive_int(raw.get('aggregate_half_width_bp', 200000), 'aggregate_half_width_bp')
    if half_width % configured_resolution:
        raise _invalid('aggregate_half_width_bp must be divisible by resolution')
    layout_version = raw.get('layout_version', 'tracks_v2')
    if layout_version != 'tracks_v2':
        raise _invalid('unsupported layout_version')

    return LocusHeatmapSettings(
        enabled=enabled,
        loci_per_batch=_positive_int(_required(raw, "loci_per_batch"), "loci_per_batch"),
        context_bp=context,
        resolution=configured_resolution,
        panels=tuple(panels),
        colour_percentiles=_percentiles(
            _required(raw, "colour_percentiles"), "colour_percentiles"
        ),
        delta_percentiles=_percentiles(
            _required(raw, "delta_percentiles"), "delta_percentiles"
        ),
        dpi=_positive_int(_required(raw, "dpi"), "dpi"),
        formats=tuple(formats),
        gap_scale=gap_scale,
        max_bins=_positive_int(_required(raw, "max_bins"), "max_bins"),
        max_fill_gap_bins=max_fill,
        is_window_bp=is_window,
        aggregate_half_width_bp=half_width,
        layout_version=layout_version,
        drop_lowest_delta_is_percent=parse_drop_percent(raw.get('drop_lowest_delta_is_percent', 20.0)),
    )


def _label(value, key):
    if not isinstance(value, str) or not value.strip() or not value.isprintable():
        raise _invalid(f"{key} must be a nonempty single-line string")
    return value.strip()


def _manifest_labels(path, samples):
    """Read text IDs literally, including leading zeroes and names such as NA."""
    if not path or not Path(path).is_file():
        return {}
    result = {}
    seen = set()
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames or []
        if not {"short_name", "name"}.intersection(columns):
            return {}
        if "sample_id" not in columns:
            raise _invalid(f"missing sample_id in {path}")
        for row in reader:
            sid = row["sample_id"]
            if sid not in samples:
                continue
            if sid in seen:
                raise _invalid(f"duplicate sample_id {sid} in {path}")
            seen.add(sid)
            for field in ("short_name", "name"):
                value = row.get(field)
                if value and value.strip():
                    result[sid] = _label(value, f"{path} {sid} {field}")
                    break
    return result


def display_labels(config, comparison, sample_a, sample_b, *, pair=None, manifest=None):
    """Resolve each side independently. Never use the comparison name as an ID."""
    pair = pair or {}
    samples = (sample_a, sample_b)
    labels = {}
    for i, field in enumerate(("short_name_a", "short_name_b")):
        if field in pair:
            labels[i] = _label(pair[field], f"{comparison}.{field}")
    if len(labels) < 2:
        aliases = _mapping(config["locus_heatmap"].get("labels", {}), "locus_heatmap.labels")
        if comparison in aliases:
            key = f"locus_heatmap.labels.{comparison}"
            values = _sequence(aliases[comparison], key)
            if len(values) != 2:
                raise _invalid(f"{key} requires two labels in A, B order")
            for i, value in enumerate(values):
                if i not in labels:
                    labels[i] = _label(value, key)
    if len(labels) < 2:
        missing = {sid for i, sid in enumerate(samples) if i not in labels}
        names = _manifest_labels(manifest or config.get("manifest"), missing)
        for i, sid in enumerate(samples):
            if i not in labels:
                if sid not in names:
                    warnings.warn(f"No short label for {comparison}, using sample ID {sid}",
                                  stacklevel=2)
                labels[i] = _label(names.get(sid, sid), comparison)
    if labels[0] == labels[1]:
        raise _invalid(f"{comparison} needs distinct labels")
    return labels[0], labels[1]
