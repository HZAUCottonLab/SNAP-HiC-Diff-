"""Associate IS-change loci with endpoint-supported TAD-boundary events."""

from collections import OrderedDict

import pandas as pd

from is_boundary_io import ANNOTATION_COLUMNS
from interval_lookup import OrderedIntervalIndex


SIMPLE_POSITION_STATES = {"conserved", "gained_in_B", "lost_in_B", "shifted"}
_SUMMARY_COLUMNS = (
    "confidence_tier", "position_state", "strength_state", "is_consistency_state",
    "evidence_tier", "n_loci", "denominator", "fraction",
)
_STATE_ORDERS = {
    "confidence_tier": ("primary", "single_band_preliminary"),
    "position_state": (
        "conserved", "gained_in_B", "lost_in_B", "shifted", "complex", "ambiguous",
        "no_boundary_association",
    ),
    "strength_state": (
        "strengthened_in_B", "weakened_in_B", "stable_strength",
        "discordant_or_unevaluable", "not_applicable",
    ),
    "is_consistency_state": (
        "direction_concordant", "bidirectional_shift_support", "partial_shift_support",
        "discordant", "unevaluable", "not_applicable",
    ),
    "evidence_tier": ("high", "moderate", "low", "not_applicable"),
}


def locus_anchor(locus, base_bin_bp):
    if locus.is_change_type == "broad_shift":
        return int(locus.event_start), int(locus.event_end)
    return int(locus.summit), int(locus.summit) + base_bin_bp


def _interval_overlap(start_a, end_a, start_b, end_b):
    return max(start_a, start_b) < min(end_a, end_b)


class _ChromIntervalLookup:
    def __init__(self, frame, endpoints=(('start', 'end'),), skip_missing=False):
        self.frame, self.endpoints, self.skip_missing = frame, endpoints, skip_missing
        self.by_chrom = OrderedDict()

    def rows(self, chrom, start, end):
        if self.frame is None or self.frame.empty:
            return []
        key = chrom if pd.notna(chrom) else None
        if key not in self.by_chrom:
            records = tuple(self.frame[self.frame['chrom'].eq(chrom)].itertuples(index=False))
            intervals = []
            for position, row in enumerate(records):
                for first, last in self.endpoints:
                    low, high = getattr(row, first), getattr(row, last)
                    if self.skip_missing and (pd.isna(low) or pd.isna(high)):
                        continue
                    intervals.append((int(low), int(high), position))
            self.by_chrom[key] = (records, OrderedIntervalIndex(intervals))
            while len(self.by_chrom) > 2:
                self.by_chrom.popitem(last=False)
        self.by_chrom.move_to_end(key)
        records, index = self.by_chrom[key]
        return [records[position] for position in index.query(start, end)]


def associated_event_ids(locus, events, base_bin_bp, *, index=None):
    """Return event IDs whose A or B endpoint overlaps the locus anchor."""
    anchor_start, anchor_end = locus_anchor(locus, base_bin_bp)
    if index is not None:
        return [event.boundary_event_id for event in index.rows(locus.chrom, anchor_start, anchor_end)]
    identifiers = []
    for event in events.itertuples(index=False):
        supports = []
        if pd.notna(event.a_start) and pd.notna(event.a_end):
            supports.append((int(event.a_start), int(event.a_end)))
        if pd.notna(event.b_start) and pd.notna(event.b_end):
            supports.append((int(event.b_start), int(event.b_end)))
        if any(_interval_overlap(anchor_start, anchor_end, start, end) for start, end in supports):
            identifiers.append(event.boundary_event_id)
    return identifiers


def _event_intervals(event):
    return tuple(
        (int(start), int(end))
        for start, end in (
            (event.a_start, event.a_end), (event.b_start, event.b_end)
        )
        if pd.notna(start) and pd.notna(end)
    )


def _events_colocated(left, right):
    return any(
        _interval_overlap(left_start, left_end, right_start, right_end)
        for left_start, left_end in _event_intervals(left)
        for right_start, right_end in _event_intervals(right)
    )


def _colocated_coverage_ambiguity(ids, event_by_id):
    """Consolidate only co-located coverage failures into one annotation."""
    candidates = [event_by_id[event_id] for event_id in ids]
    prefix = "unevaluable_boundary_coverage:"
    if not candidates or not all(
        event.position_state == "ambiguous"
        and str(event.ambiguity_reason).startswith(prefix)
        for event in candidates
    ):
        return None
    selected = min(candidates, key=lambda event: event.boundary_event_id)
    if not all(event is selected or _events_colocated(selected, event) for event in candidates):
        return None
    details = sorted({str(event.ambiguity_reason)[len(prefix):] for event in candidates})
    return selected, prefix + ",".join(details)


def resolution_count(value):
    if pd.isna(value) or str(value).strip() == "":
        return 0
    return len({int(item) for item in str(value).split(",")})


def direction_support_band_count(value):
    bands = set()
    for role in str(value).split(";"):
        parts = role.split(":", 1)
        for band in parts[-1].split(","):
            if band and band != "nan":
                bands.add(band)
    return len(bands)


def evidence_tier(row):
    if row.position_state in {"complex", "ambiguous"}:
        return "not_applicable"
    if row.confidence_tier == "single_band_preliminary":
        return "low"
    if row.jitter_source != "empirical_q95":
        return "low"
    support_a = row.signal_support_a == "both" or resolution_count(row.resolution_support_a) >= 2
    support_b = row.signal_support_b == "both" or resolution_count(row.resolution_support_b) >= 2
    present_support = {
        "conserved": support_a and support_b,
        "shifted": support_a and support_b,
        "lost_in_B": support_a,
        "gained_in_B": support_b,
        "no_boundary_association": True,
    }[row.position_state]
    if not present_support:
        return "low"
    direction_ok = row.is_consistency_state in {
        "direction_concordant", "bidirectional_shift_support", "not_applicable"
    }
    if row.is_consistency_state != "not_applicable" and direction_support_band_count(row.strength_support_bands) < 2:
        return "low"
    strength_stable = (
        row.position_state == "no_boundary_association"
        or (pd.notna(row.strength_state_stable) and bool(row.strength_state_stable))
    )
    if row.position_state_stable and strength_stable and direction_ok:
        return "high"
    return "moderate"


def _event_order(events):
    return events.sort_values(
        ["chrom", "event_span_start", "event_span_end", "boundary_event_id"],
        kind="stable", na_position="last",
    )


def _locus_scales(locus):
    """Return the IS scales that support one locus, or an empty tuple."""
    value = getattr(locus, "support_scales", None)
    if value is None or pd.isna(value) or not str(value).strip():
        return ()
    return tuple(sorted({int(item) for item in str(value).split(",") if item.strip()}))


def _evaluable_scale_bands(locus, masked, base_bin_bp, is_change_settings, *, overlapping=None):
    """Bands whose scales are not masked at the locus anchor.

    A mask row applies only to its own ``scale_bp``.  Rows without a scale
    (legacy tables) apply to every scale, which reproduces the previous
    all-or-nothing behaviour.
    """
    scales = _locus_scales(locus)
    if not scales or is_change_settings is None:
        return None
    start, end = locus_anchor(locus, base_bin_bp)
    if overlapping is None:
        rows = masked[masked["chrom"].eq(locus.chrom)]
        overlapping = [
            row for row in rows.itertuples(index=False)
            if _interval_overlap(start, end, int(row.start), int(row.end))
        ]
    if not overlapping:
        return None
    masked_scales = set()
    applies_to_all = False
    for row in overlapping:
        scale = getattr(row, "scale_bp", None)
        if scale is None or pd.isna(scale):
            applies_to_all = True
        else:
            masked_scales.add(int(scale))
    if applies_to_all:
        return None
    evaluable = [scale for scale in scales if scale not in masked_scales]
    bands = [
        band
        for band, band_scales in is_change_settings.scale_bands.items()
        if any(scale in band_scales for scale in evaluable)
    ]
    return bands, tuple(sorted({str(row.reason) for row in overlapping}))


def _mask_reasons(locus, masked, base_bin_bp, is_change_settings=None, *, overlapping=None):
    if masked.empty:
        return ()
    start, end = locus_anchor(locus, base_bin_bp)
    if overlapping is None:
        rows = masked[masked["chrom"].eq(locus.chrom)]
        overlapping = [
            row for row in rows.itertuples(index=False)
            if _interval_overlap(start, end, int(row.start), int(row.end))
        ]
    if not overlapping:
        return ()
    if is_change_settings is not None:
        evaluable = _evaluable_scale_bands(
            locus, masked, base_bin_bp, is_change_settings, overlapping=overlapping
        )
        if evaluable is not None:
            bands, reasons = evaluable
            if len(bands) >= is_change_settings.min_primary_scale_bands:
                # Enough scales survive the mask; the locus stays evaluable.
                return ()
            return tuple(sorted(reasons))
    return tuple(sorted({str(row.reason) for row in overlapping}))


def _tad_coverage_reasons(locus, tad_unevaluable, base_bin_bp, *, overlapping=None):
    if tad_unevaluable is None or tad_unevaluable.empty:
        return ()
    start, end = locus_anchor(locus, base_bin_bp)
    if overlapping is None:
        rows = tad_unevaluable[tad_unevaluable["chrom"].eq(locus.chrom)]
        overlapping = [row for row in rows.itertuples(index=False)
                       if _interval_overlap(start, end, int(row.start), int(row.end))]
    return tuple(sorted({
        f"{row.sample}:{row.reason}" for row in overlapping
    }))


def _blank_event():
    return {
        "boundary_event_id": "", "position_substate": "", "boundary_a_id": "",
        "boundary_b_id": "", "shift_bp": float("nan"), "signal_support_a": "",
        "signal_support_b": "", "resolution_support_a": "", "resolution_support_b": "",
        "jitter_threshold_bp": float("nan"), "max_shift_bp": float("nan"),
        "jitter_source": "empirical_q95", "position_state_stable": True,
    }


def _blank_strength(position_state):
    return {
        "strength_state": "discordant_or_unevaluable" if position_state == "conserved" else "not_applicable",
        "strength_support_bands": "",
        "is_consistency_state": "not_applicable" if position_state == "conserved" else "unevaluable",
        "strength_state_stable": False,
    }


def _event_values(event):
    return {
        key: getattr(event, key)
        for key in _blank_event()
        if key in event._fields
    }


def annotate_loci(loci, events, strength_summary, masked, settings, tad_unevaluable=None,
                  is_change_settings=None):
    """Annotate each locus once; shifted corridors are never association targets."""
    result_columns = [*loci.columns, *ANNOTATION_COLUMNS]
    if loci.empty:
        return pd.DataFrame(columns=result_columns)

    ordered = _event_order(events)
    event_by_id = {
        event.boundary_event_id: event for event in ordered.itertuples(index=False)
    }
    strengths = {
        row.boundary_event_id: row
        for row in strength_summary.itertuples(index=False)
    }
    event_index = _ChromIntervalLookup(ordered, (('a_start', 'a_end'), ('b_start', 'b_end')), skip_missing=True)
    mask_index = _ChromIntervalLookup(masked)
    coverage_index = _ChromIntervalLookup(tad_unevaluable)
    rows = []
    for locus in loci.itertuples(index=False):
        start, end = locus_anchor(locus, settings.base_bin_bp)
        overlapping = mask_index.rows(locus.chrom, start, end)
        ids = associated_event_ids(locus, ordered, settings.base_bin_bp, index=event_index)
        raw_mask_reasons = _mask_reasons(locus, masked, settings.base_bin_bp, overlapping=overlapping)
        mask_reasons = _mask_reasons(
            locus, masked, settings.base_bin_bp, is_change_settings, overlapping=overlapping
        )
        tad_coverage_reasons = _tad_coverage_reasons(
            locus, tad_unevaluable, settings.base_bin_bp,
            overlapping=coverage_index.rows(locus.chrom, start, end)
        )
        coverage_selection = _colocated_coverage_ambiguity(ids, event_by_id) if ids else None
        coverage_event, coverage_reason = coverage_selection or (None, "")
        selected_ids = [coverage_event.boundary_event_id] if coverage_event else ids
        event = coverage_event or (event_by_id[ids[0]] if len(ids) == 1 else None)
        summary = strengths.get(event.boundary_event_id) if event is not None else None
        values = _blank_event()
        if event is not None:
            values.update(_event_values(event))

        if mask_reasons:
            position_state, reason = "ambiguous", f"mask_overlap:{','.join(mask_reasons)}"
        elif not ids and tad_coverage_reasons:
            position_state, reason = "ambiguous", f"tad_coverage:{','.join(tad_coverage_reasons)}"
        elif not ids:
            position_state, reason = "no_boundary_association", "no_overlapping_boundary_event"
        elif len(selected_ids) > 1:
            position_state, reason = "complex", "multiple_boundary_events"
        elif event.position_state == "complex":
            position_state, reason = "complex", "complex_boundary_event"
        elif event.position_state == "ambiguous":
            position_state, reason = "ambiguous", (
                coverage_reason or event.ambiguity_reason or "ambiguous_boundary_event"
            )
        else:
            position_state, reason = event.position_state, "unique_boundary_event"
        if event is None or position_state in {"complex", "ambiguous"}:
            strength = _blank_strength(position_state)
        else:
            strength = _blank_strength(position_state) if summary is None else {
                key: getattr(summary, key)
                for key in (
                    "strength_state", "strength_support_bands", "is_consistency_state",
                    "strength_state_stable",
                )
            }
        annotation = {
            **values,
            **strength,
            "boundary_event_id": ",".join(selected_ids),
            "position_state": position_state,
            "evidence_tier": "",
            "n_boundary_candidates": len(selected_ids),
            "annotation_reason": reason,
            "mask_overlap_reasons": ",".join(raw_mask_reasons),
        }
        tier_row = pd.Series({
            **locus._asdict(), **annotation,
            "jitter_source": values["jitter_source"],
            "position_state_stable": values["position_state_stable"],
        })
        annotation["evidence_tier"] = evidence_tier(tier_row)
        rows.append({**locus._asdict(), **{key: annotation[key] for key in ANNOTATION_COLUMNS}})
    return pd.DataFrame(rows, columns=result_columns)


def summarize_annotations(primary, preliminary):
    combined = pd.concat((primary, preliminary), ignore_index=True)
    if combined.empty:
        return pd.DataFrame(columns=_SUMMARY_COLUMNS)
    groups = [
        "confidence_tier", "position_state", "strength_state", "is_consistency_state",
        "evidence_tier",
    ]
    counts = combined.groupby(groups, dropna=False, sort=False).size().rename("n_loci").reset_index()
    denominators = combined.groupby("confidence_tier", dropna=False).size().rename("denominator")
    counts = counts.join(denominators, on="confidence_tier")
    counts["fraction"] = counts["n_loci"] / counts["denominator"]
    for column, order in _STATE_ORDERS.items():
        counts[column] = pd.Categorical(counts[column], categories=order, ordered=True)
    return counts.sort_values(groups, kind="stable").loc[:, _SUMMARY_COLUMNS].reset_index(drop=True)


def annotation_qc(primary, preliminary, events, strength_long, strength_summary):
    """Return concise evaluability and sensitivity diagnostics for annotation outputs."""
    loci = pd.concat((primary, preliminary), ignore_index=True)
    blocking_mask = loci["annotation_reason"].str.startswith("mask_overlap:", na=False)
    # New producer output retains raw overlap evidence even after scale rescue.
    # Legacy tables lack that evidence, so retain their existing QC semantics.
    mask_overlap = (loci["mask_overlap_reasons"].fillna("").ne("")
                    if "mask_overlap_reasons" in loci else blocking_mask)
    ambiguous_mask = blocking_mask & loci["position_state"].eq("ambiguous")
    rows = [
        # ``masked_loci`` counts loci whose state actually became ambiguous
        # because every supporting scale was masked.  The raw number of loci
        # that overlap any mask is reported separately: with scale-aware masks
        # most of those keep enough evaluable scales and stay decided.
        {"metric": "masked_loci", "value": int(ambiguous_mask.sum()), "detail": ""},
        {"metric": "mask_overlapping_loci", "value": int(mask_overlap.sum()), "detail": ""},
        {"metric": "mask_rescued_loci", "value": int((mask_overlap & ~ambiguous_mask).sum()), "detail": ""},
        {"metric": "unevaluable_strength_scales", "value": int(strength_long["robust_z"].isna().sum()), "detail": ""},
        {"metric": "fallback_jitter_events", "value": int(events["jitter_source"].eq("fallback_max_tad_resolution").sum()), "detail": ""},
        {"metric": "position_label_changes_across_shift_thresholds", "value": int((~events["position_state_stable"].astype(bool)).sum()), "detail": ""},
        {"metric": "strength_label_changes_across_z_thresholds", "value": int((~strength_summary["strength_state_stable"].astype(bool)).sum()), "detail": ""},
    ]
    mask_counts = {}
    for reason in loci.loc[ambiguous_mask, "annotation_reason"]:
        for item in str(reason).split(":", 1)[1].split(","):
            mask_counts[item] = mask_counts.get(item, 0) + 1
    for reason, count in sorted(mask_counts.items()):
        rows.append({"metric": "masked_loci_reason", "value": count, "detail": reason})
    for count, total in loci["n_boundary_candidates"].value_counts(sort=False).sort_index().items():
        rows.append({"metric": "candidate_multiplicity", "value": int(total), "detail": str(int(count))})
    return pd.DataFrame(rows, columns=("metric", "value", "detail"))
