#!/usr/bin/env python3
"""Read-only additive paired resource report; run aggregation on compute nodes.

Index interfaces intentionally name explicit inputs, never scan result trees:
observations: {"files": ["absolute.jsonl", ...]}
scheduler: {"outer_job_id": "ID", "outer_job": "raw-djob.json"}
timings: {"files": ["R1.json", "N1.json", ...]}
The timing index may include "preflight_records": [{"arm": "N", "repeat": 1,
"receipt": "absolute/paired/N1/resume-checks/NONCE.json"}, ...]. The original
timing JSONs stay unchanged; receipt seconds are disclosed inside primary wall.
"""
import argparse
from collections import Counter
from datetime import datetime
import json
import math
import platform
from pathlib import Path
import statistics

from observe_tad_resources import (IO_KEYS, MAX_LINE, MAX_PROCESSES, allocation_identity,
    digest, open_new_output, read_json, scheduler_job, validate_descriptor, CONTEXT_KEYS, reference_cpus)

PASS = {"EXACT_PASS", "NUMERIC_TOLERANCE_PASS"}
EXPECTED = {(arm, repeat) for arm in ("R", "N") for repeat in (1, 2, 3)}
ORDER = [("R", 1), ("N", 1), ("N", 2), ("R", 2), ("R", 3), ("N", 3)]
BASE_REPORT_MAX_BYTES = 1024 * 1024 * 1024


def load_base_report(path, max_bytes=BASE_REPORT_MAX_BYTES):
    """Named full-science report only; JSON object memory needs compute resources.

    Full diagnostics are retained for the frozen gate. Small receipts continue to
    use read_json's8MiB bound. json.load may use several times file size in RAM;
    allocate the reporting job accordingly. No compact substitute approval.
    """
    if isinstance(max_bytes, bool) or not isinstance(max_bytes, int) or max_bytes < 1:
        raise ValueError("invalid explicit full-report byte ceiling")
    with Path(path).open(encoding="utf-8") as handle:
        import os
        if os.fstat(handle.fileno()).st_size > max_bytes:
            raise ValueError("full report exceeds explicit byte ceiling; increase only in reviewed compute job")
        payload = json.load(handle)
    if not isinstance(payload, dict):
        raise ValueError("frozen full report must be an object")
    return payload


def _local_file_metadata(path):
    """Same-process stability snapshot; device numbers are local to each host."""
    stat = Path(path).stat()
    return {"size": stat.st_size, "mtime_ns": stat.st_mtime_ns, "ctime_ns": stat.st_ctime_ns,
            "device": stat.st_dev, "inode": stat.st_ino}


def file_metadata(path):
    """Persisted shared-file identity; retain inode, size and both timestamps."""
    metadata = _local_file_metadata(path)
    del metadata["device"]
    return metadata


def bound_full_evidence(path):
    before = _local_file_metadata(path)
    sha = digest(path)
    after = _local_file_metadata(path)
    if before != after:
        raise ValueError("full evidence changed during compute-side hash")
    del after["device"]
    return {"path": str(Path(path).resolve()), "sha256": sha, "metadata": after}


def require_controlled_receipt(supplement, experiment_hash, execution_identity):
    """Login checks only a small receipt and named file metadata, never full JSON."""
    receipt = supplement.get("controlled_admission_receipt")
    if (not isinstance(receipt, dict) or receipt.get("schema_version") != 1 or
        receipt.get("experiment_sha256") != experiment_hash or receipt.get("execution_identity") != execution_identity or
        receipt.get("approved", {}).get("execution_identity") != execution_identity or
        receipt.get("approved", {}).get("experiment_sha256") != experiment_hash or
        receipt.get("approved", {}).get("status") not in PASS or
        receipt.get("approved", {}).get("instrumentation_complete") is not True or
        receipt.get("gate", {}).get("paired_valid") is not True or
        receipt.get("full_controlled_report", {}).get("sha256") != supplement.get("frozen_base_report_sha256") or
        receipt.get("full_controlled_report", {}).get("path") != supplement.get("frozen_base_report")):
        raise ValueError("missing/conflicting compute full-science/controlled-pair receipt")
    for key in ("full_science_approval", "full_controlled_report"):
        row = receipt[key]
        if not row.get("sha256") or file_metadata(row["path"]) != row["metadata"]:
            raise ValueError("full frozen evidence metadata changed since compute verification: " + key)
    return receipt


def read_controlled_evidence(supplement, experiment_hash, execution_identity, max_bytes=BASE_REPORT_MAX_BYTES):
    receipt = require_controlled_receipt(supplement, experiment_hash, execution_identity)
    before = {key: _local_file_metadata(receipt[key]["path"])
              for key in ("full_science_approval", "full_controlled_report")}
    base = load_base_report(receipt["full_controlled_report"]["path"], max_bytes)
    approved = load_base_report(receipt["full_science_approval"]["path"], max_bytes)
    for key in ("full_science_approval", "full_controlled_report"):
        if bound_full_evidence(receipt[key]["path"]) != receipt[key]:
            raise ValueError("full evidence bytes changed after controlled receipt")
    gate = scientific_gate(base, experiment_hash, base.get("runs", []))
    if base.get("comparison") != approved or gate != receipt["gate"] or gate["paired_valid"] is not True:
        raise ValueError("full comparison/controlled pair gate differs from compute receipt")
    for key in ("full_science_approval", "full_controlled_report"):
        if _local_file_metadata(receipt[key]["path"]) != before[key]:
            raise ValueError("full evidence changed during controlled compute read/gate/hash")
    return base


def number(value):
    return not isinstance(value, bool) and isinstance(value, (int, float)) and math.isfinite(value)


def union_intervals(intervals, lower, upper):
    if not number(lower) or not number(upper) or upper < lower:
        raise ValueError("invalid clipping bounds")
    clipped = sorted((max(start, lower), min(end, upper)) for start, end in intervals
                     if number(start) and number(end) and start < end and end > lower and start < upper)
    merged = []
    for start, end in clipped:
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
        else:
            merged.append((start, end))
    return merged


def interval_seconds(intervals):
    return sum(end - start for start, end in intervals)


def utc_seconds(value):
    if not isinstance(value, str):
        raise ValueError("missing scheduler UTC timestamp")
    parsed = datetime.fromisoformat(value.replace("Z", "+00:00"))
    if parsed.tzinfo is None or parsed.utcoffset().total_seconds() != 0:
        raise ValueError("scheduler timestamp lacks UTC offset")
    return parsed.timestamp()


def scheduler_record(payload, job_id, host):
    job = scheduler_job(payload, job_id)
    identity = allocation_identity(job, host, job_id, reference_cpus(), completed=True)
    submitted, start, end = [utc_seconds(job[key]) for key in ("createTime", "startTime", "endTime")]
    if not submitted <= start <= end:
        raise ValueError("invalid scheduler lifecycle")
    usage = job["totalResUsage"]
    cpu_values = [float(usage[key]) for key in ("userCpuTimeTotal", "systemCpuTimeTotal")]
    if any(not math.isfinite(value) or value < 0 for value in cpu_values):
        raise ValueError("invalid scheduler CPU usage")
    return dict(identity, submitted=submitted, start=start, end=end,
                queue_seconds=start - submitted, occupancy_seconds=end - start,
                allocated_core_hours=identity["allocated_cpus"] * (end - start) / 3600,
                requested_core_hours=identity["requested_cpus"] * (end - start) / 3600,
                cpu_seconds=sum(cpu_values), raw_coreHours_uninterpreted=usage.get("coreHours"),
                cpu_semantics="scheduler userCpuTimeTotal + systemCpuTimeTotal; site accounting semantics apply")


def scientific_gate(base, experiment_sha256, timing_rows):
    verification = base.get("comparison") or {}
    prior = (verification.get("status") in PASS and verification.get("instrumentation_complete") is True and
             verification.get("experiment_sha256") == experiment_sha256 and
             verification.get("execution_identity") is not None)
    comparisons = base.get("paired_comparisons", [])
    pairs = (len(comparisons) == 3 and {row.get("repeat") for row in comparisons} == {1, 2, 3} and
        all(row.get("status") in PASS and row.get("persistent_coverage_complete") is True and
            row.get("execution_identity") == verification.get("execution_identity") and
            row.get("experiment_sha256") == experiment_sha256 for row in comparisons))
    identifiers = [(row.get("arm"), row.get("repeat")) for row in timing_rows]
    timings = len(identifiers) == 6 and set(identifiers) == EXPECTED
    base_timings = base.get("runs", [])
    key = lambda row: (str(row.get("arm")), str(row.get("repeat")))
    timing_join = (timings and len(base_timings) == 6 and
                   sorted(timing_rows, key=key) == sorted(base_timings, key=key))
    failures = any(row.get("command") in {"verify", "paired"} for row in base.get("failures", []))
    return {"prior_instrumented_science_valid": prior, "all_three_pair_comparisons_valid": pairs,
            "six_timing_rows_present": timings, "timings_match_frozen_base_report": timing_join,
            "paired_valid": bool(prior and pairs and timing_join and
                not failures and base.get("paired_valid") is True),
            "base_performance_status": base.get("performance_status"),
            "base_VALID_semantics": "narrow frozen timing/science gate, not complete Task7"}


def indexed_paths(index_path, key="files"):
    index_path = Path(index_path)
    values = read_json(index_path)[key]
    if not isinstance(values, list) or len(values) > 100:
        raise ValueError("invalid/beyond-bound input index")
    paths = [Path(value) if Path(value).is_absolute() else index_path.parent / value for value in values]
    if len(set(map(lambda path: str(path.resolve()), paths))) != len(paths):
        raise ValueError("duplicate evidence path")
    return paths


def new_summary(bounds=None):
    return {"peak_sampled_tree_rss_bytes": None, "peak_sampled_tree_pss_bytes": None,
            "frames": 0, "incomplete_frames": 0, "cpu_progress_worker_peak": 0,
            "spawned_worker_count_observed": 0, "worker_identities": set(), "progress_workers": set(),
            "last_seen_cpu_seconds_lower_bound": 0., "io_raw_last_seen_by_identity": [],
            "global_incomplete_frames": 0, "global_incomplete_intervals": 0,
            "unclassified_in_arm_frames": 0,
            "io_missing_processes": 0, "cpu_delta_seconds": 0., "covered": [], "parallel": [],
            "unknown": [], "stages": {}, "bounds": bounds, "first_frame_epoch": None, "last_frame_epoch": None}


def frame_groups(frame):
    groups = {}
    for process in frame.get("processes", []):
        category = process.get("classification") or {}
        key = (category.get("arm"), category.get("repeat"))
        if key in EXPECTED:
            groups.setdefault(key, []).append(process)
    return groups


def record_issue(counts, category):
    """Bound categories at 64; retain occurrence totals during streaming."""
    if category not in counts and len(counts) >= 63:
        category = "other_issue_categories"
    counts[category] += 1


def accumulate_observations(path, summaries, expected_sha, *, max_gap_factor=2.5):
    """Stream frames. Retain bounded identities, never the complete JSONL in RAM."""
    header, finish, previous = None, None, None
    seen_ids, final_ids = set(), set()
    issues, unknown_frames, losses = Counter(), 0, 0
    first_epoch, last_epoch = None, None
    with Path(path).open(encoding="utf-8") as handle:
        while True:
            line = handle.readline(MAX_LINE + 2)
            if not line:
                break
            if len(line) > MAX_LINE + 1 or not line.endswith("\n"):
                record_issue(issues, "oversized_or_incomplete_jsonl_record")
                break
            try:
                row = json.loads(line)
            except ValueError:
                record_issue(issues, "malformed_jsonl_record")
                break
            kind = row.get("type")
            if kind == "ready":
                continue
            if kind == "header":
                if header is not None:
                    record_issue(issues, "duplicate_header")
                header = row
                if row.get("experiment_sha256") != expected_sha:
                    record_issue(issues, "experiment_sha_mismatch")
                if not row.get("boot_id") or not row.get("observer_source_sha256") or not row.get("root_start_ticks"):
                    record_issue(issues, "missing_observer_identity")
                continue
            if kind == "finish":
                if finish is not None:
                    record_issue(issues, "duplicate_finish")
                finish = row
                continue
            if header is None:
                record_issue(issues, "record_before_header")
                continue
            ticks = header.get("clock_ticks_per_second")
            if not number(ticks) or ticks <= 0:
                record_issue(issues, "invalid_clock_ticks")
                continue
            if kind == "last_seen":
                process = row["process"]
                ident = process["identity"]
                if ident in final_ids or ident not in seen_ids:
                    record_issue(issues, "duplicate_or_unobserved_last_seen")
                    continue
                final_ids.add(ident)
                category = process.get("classification") or {}
                key = (category.get("arm"), category.get("repeat"))
                if key not in EXPECTED:
                    continue
                summary = summaries[key]
                summary["last_seen_cpu_seconds_lower_bound"] += (process["utime_ticks"] + process["stime_ticks"]) / ticks
                io = process.get("io")
                if io is None or any(io.get(field) is None for field in IO_KEYS):
                    summary["io_missing_processes"] += 1
                summary["io_raw_last_seen_by_identity"].append({"identity": ident,
                    "parent_identity": process.get("parent_identity"),
                    "raw_proc_io": io, "semantics": "includes waited-for children; non-additive"})
                continue
            if kind != "frame":
                record_issue(issues, "unknown_record_kind")
                continue
            if finish is not None:
                record_issue(issues, "frame_after_finish")
            epoch, mono = row.get("epoch"), row.get("monotonic")
            if not number(epoch) or not number(mono):
                record_issue(issues, "invalid_frame_clock")
                previous = None
                continue
            first_epoch = epoch if first_epoch is None else first_epoch
            last_epoch = epoch
            processes = row.get("processes", [])
            identities = [process["identity"] for process in processes]
            if len(set(identities)) != len(identities) or header.get("observer_pid") in [p["pid"] for p in processes]:
                record_issue(issues, "duplicate_identity_or_observer_in_science_tree")
            seen_ids.update(identities)
            if len(seen_ids) > MAX_PROCESSES:
                raise ValueError("bounded observed identity capacity exceeded")
            losses += len(row.get("losses", []))
            unknown_frames += int(any((process.get("classification") or {}).get("arm") not in {"R", "N"}
                                      for process in processes))
            groups = frame_groups(row)
            old_groups = frame_groups(previous) if previous else {}
            old_processes = {p["identity"]: p for p in previous.get("processes", [])} if previous else {}
            dt = mono - previous["monotonic"] if previous else None
            de = epoch - previous["epoch"] if previous else None
            valid_dt = dt is not None and dt > 0 and de > 0 and abs(dt - de) <= max(.1, dt * .05)
            valid_gap = valid_dt and dt <= header["interval_seconds"] * max_gap_factor
            valid_slice = valid_gap and row.get("complete") is True and previous.get("complete") is True
            if previous and not valid_dt:
                record_issue(issues, "epoch_monotonic_clock_mismatch_or_nonmonotonic")
            if previous and valid_dt and not valid_gap:
                record_issue(issues, "sampling_gap")
            # Attribute global observation failure by timestamps, independently of
            # argv labels. An outer controller alone cannot prove arm coverage.
            for arm_key, summary in summaries.items():
                bounds = summary.get("bounds")
                if bounds is None:
                    continue
                inside = bounds[0] <= epoch <= bounds[1]
                overlap = previous is not None and previous["epoch"] < bounds[1] and epoch > bounds[0]
                if inside and row.get("complete") is not True:
                    summary["global_incomplete_frames"] += 1
                if overlap and (row.get("complete") is not True or previous.get("complete") is not True):
                    summary["global_incomplete_intervals"] += 1
                if bounds[0] < epoch < bounds[1] and arm_key not in groups:
                    summary["unclassified_in_arm_frames"] += 1
            for key, processes in groups.items():
                summary = summaries[key]
                bounds = summary.get("bounds")
                within_arm = (not bounds or previous is not None and
                              previous["epoch"] >= bounds[0] and epoch <= bounds[1])
                valid_group_slice = valid_slice and within_arm and key in old_groups
                summary["frames"] += 1
                summary["incomplete_frames"] += int(row.get("complete") is not True)
                summary["first_frame_epoch"] = epoch if summary["first_frame_epoch"] is None else summary["first_frame_epoch"]
                summary["last_frame_epoch"] = epoch
                for field, target in (("rss_bytes", "peak_sampled_tree_rss_bytes"), ("pss_bytes", "peak_sampled_tree_pss_bytes")):
                    values = [process.get(field) for process in processes]
                    if values and all(number(value) and value >= 0 for value in values):
                        total = sum(values)
                        summary[target] = total if summary[target] is None else max(summary[target], total)
                progress, delta_cpu, stage_progress = [], 0., {}
                for process in processes:
                    category = process.get("classification") or {}
                    if category.get("role") == "worker":
                        summary["worker_identities"].add(process["identity"])
                    old = old_processes.get(process["identity"])
                    old_category = (old or {}).get("classification") or {}
                    delta = None if old is None else (process["utime_ticks"] + process["stime_ticks"] -
                                                      old["utime_ticks"] - old["stime_ticks"])
                    same = (old_category.get("arm"), old_category.get("repeat")) == key
                    if delta is not None and delta < 0:
                        record_issue(issues, "cpu_counter_regression")
                    if valid_group_slice and same and delta is not None and delta >= 0:
                        delta_cpu += delta / ticks
                        stage = category.get("stage")
                        if stage and old_category.get("stage") == stage:
                            if stage not in summary["stages"] and len(summary["stages"]) >= 64:
                                raise ValueError("bounded stage capacity exceeded")
                            target = summary["stages"].setdefault(stage, {"covered": [], "parallel": [],
                                "cpu_delta_seconds": 0., "workers": set()})
                            target["covered"].append((previous["epoch"], epoch))
                            target["cpu_delta_seconds"] += delta / ticks
                            if category.get("role") == "worker":
                                target["workers"].add(process["identity"])
                        if category.get("role") == "worker" and delta > 0 and old_category.get("role") == "worker":
                            progress.append(process["identity"])
                            stage_progress[stage] = stage_progress.get(stage, 0) + 1
                summary["progress_workers"].update(progress)
                summary["cpu_progress_worker_peak"] = max(summary["cpu_progress_worker_peak"], len(progress))
                if valid_group_slice:
                    summary["covered"].append((previous["epoch"], epoch))
                    summary["cpu_delta_seconds"] += delta_cpu
                    if len(progress) >= 2:
                        summary["parallel"].append((previous["epoch"], epoch))
                    for stage, count in stage_progress.items():
                        if stage and count >= 2:
                            summary["stages"][stage]["parallel"].append((previous["epoch"], epoch))
                elif previous and valid_dt:
                    summary["unknown"].append((previous["epoch"], epoch))
            # ponytail: merge interval lists periodically; memory bounded by disjoint gaps,
            # with an explicit ceiling rather than retaining all frames.
            for summary in summaries.values():
                for key in ("covered", "parallel", "unknown"):
                    if len(summary[key]) >= 1024:
                        summary[key] = union_intervals(summary[key], -1e20, 1e20)
                        if len(summary[key]) >= MAX_PROCESSES:
                            raise ValueError("too many disjoint intervals")
                for stage in summary["stages"].values():
                    for key in ("covered", "parallel"):
                        if len(stage[key]) >= 1024:
                            stage[key] = union_intervals(stage[key], -1e20, 1e20)
                            if len(stage[key]) >= MAX_PROCESSES:
                                raise ValueError("too many disjoint stage intervals")
            previous = row
    if header is None:
        record_issue(issues, "missing_header")
    if finish is None or finish.get("stop") != "tree_finished":
        record_issue(issues, "missing_or_incomplete_finish")
    if seen_ids != final_ids:
        record_issue(issues, "missing_last_seen_records")
    return {"path": str(Path(path).resolve()), "sha256": digest(path), "header": header,
            "finish": finish, "issues": sorted(issues), "issue_counts": dict(issues),
            "issue_occurrences_total": sum(issues.values()), "issue_category_limit": 64,
            "unknown_classification_frames": unknown_frames,
            "loss_observations": losses, "first_frame_epoch": first_epoch, "last_frame_epoch": last_epoch}


def summarize_arm(summary, timing, allocated_cpus):
    start, end = timing["start"], timing["end"]
    wall = end - start
    covered = union_intervals(summary["covered"], start, end)
    parallel = union_intervals(summary["parallel"], start, end)
    covered_seconds, parallel_seconds = interval_seconds(covered), interval_seconds(parallel)
    unknown_seconds = max(0., wall - covered_seconds)
    stages = {}
    for name, stage in summary["stages"].items():
        intervals = union_intervals(stage["covered"], start, end)
        stage_wall = interval_seconds(intervals)
        stages[name] = {"sampled_covered_wall_seconds": stage_wall,
            "sampled_intervals_epoch": intervals, "cpu_delta_seconds_observed": stage["cpu_delta_seconds"],
            "average_observed_cores": stage["cpu_delta_seconds"] / stage_wall if stage_wall else None,
            "spawned_worker_count_observed": len(stage["workers"]),
            "parallel_cpu_progress_interval_union_seconds": interval_seconds(union_intervals(stage["parallel"], start, end))}
    result = {key: value for key, value in summary.items() if key not in
              {"worker_identities", "progress_workers", "covered", "parallel", "unknown", "stages", "bounds"}}
    stage_union = union_intervals([interval for stage in stages.values() for interval in stage["sampled_intervals_epoch"]], start, end)
    result.update(arm=timing["arm"], repeat=timing["repeat"], stages=stages,
        spawned_worker_count_observed=len(summary["worker_identities"]),
        cpu_progress_worker_count_observed=len(summary["progress_workers"]),
        primary_wall_seconds=timing["wall_seconds"], epoch_boundary_wall_seconds=wall,
        sampled_covered_wall_seconds=covered_seconds, sampled_covered_intervals_epoch=covered,
        sampled_parallel_interval_union_seconds=parallel_seconds, sampled_parallel_intervals_epoch=parallel,
        parallel_fraction_denominator="whole primary arm epoch boundary wall including N resume-check",
        sampled_parallel_wall_fraction=parallel_seconds / wall if wall > 0 else None,
        unobserved_or_gap_wall_seconds=unknown_seconds,
        gap_only_fraction_upper=(parallel_seconds + unknown_seconds) / wall if wall > 0 else None,
        true_parallel_fraction_bounds=[0., 1.],
        parallel_semantics="two workers advanced own CPU in a sampling interval; not proof of simultaneous execution",
        average_observed_cores=summary["cpu_delta_seconds"] / covered_seconds if covered_seconds > 0 else None,
        allocated_arm_core_hours=None if allocated_cpus is None else allocated_cpus * wall / 3600,
        requested_arm_core_hours=None,
        sampled_classified_stage_union_seconds=interval_seconds(stage_union),
        stage_unknown_wall_seconds=max(0., wall - interval_seconds(stage_union)),
        exact_stage_lifecycles_and_critical_path=None,
        gnu_cpu_seconds=timing.get("cpu_seconds"), gnu_wall_seconds=timing.get("gnu_time_wall_seconds"),
        gnu_peak_rss_kb_per_process_accounting=timing.get("peak_rss_kb"),
        gnu_filesystem_input_operations=timing.get("filesystem_inputs"),
        gnu_filesystem_output_operations=timing.get("filesystem_outputs"),
        preflight_seconds=timing.get("preflight_seconds"),
        preflight_receipt=timing.get("preflight_receipt"),
        preflight_semantics="workflow integrity overhead inside primary N end-to-end time; never subtracted",
        io_semantics="raw /proc/PID/io includes waited-for children; identities overlap and cannot be summed or called arm lower bounds. Storage/logical/call/cancellation counters preserved per identity; arm totals unknown",
        arm_storage_and_logical_io_totals=None,
        own_process_io_totals=None,
        rss_semantics="sampled simultaneous classified tree sum; shared pages double counted; peaks may be missed",
        pss_semantics="optional sampled proportional memory sum; missing PSS remains unknown",
        stage_semantics="observed argv/ancestry intervals; original inline prepare/finalize and broad-driver subparts unresolved")
    if not summary["frames"]:
        result["last_seen_cpu_seconds_lower_bound"] = None
        result["cpu_delta_seconds"] = None
        for key in ("sampled_covered_wall_seconds", "sampled_parallel_interval_union_seconds",
                    "sampled_parallel_wall_fraction", "spawned_worker_count_observed",
                    "cpu_progress_worker_count_observed", "cpu_progress_worker_peak"):
            result[key] = None
        result["io_coverage"] = "MISSING"
    elif summary["io_missing_processes"]:
        result["io_coverage"] = "PARTIAL_NON_ADDITIVE_RAW_COUNTERS"
    else:
        result["io_coverage"] = "NON_ADDITIVE_RAW_COUNTERS_ONLY"
    return result


def build_report(experiment, base_report, observations_index, scheduler_index, timings_index,
                 base_report_max_bytes=BASE_REPORT_MAX_BYTES):
    sha = digest(experiment)
    base_metadata_before_read = _local_file_metadata(base_report)
    base = load_base_report(base_report, base_report_max_bytes)
    timings = [read_json(path) for path in indexed_paths(timings_index)]
    science = scientific_gate(base, sha, timings)
    admission_receipt = None
    comparison_path = Path(experiment).parent / "comparison.json"
    if science["paired_valid"] and comparison_path.is_file():
        comparison_metadata_before_read = _local_file_metadata(comparison_path)
        actual = load_base_report(comparison_path, base_report_max_bytes)
        if actual != base.get("comparison"):
            raise ValueError("frozen full base report differs from actual full scientific approval")
        admission_receipt = {"schema_version": 1, "experiment_sha256": sha,
            "execution_identity": actual["execution_identity"], "approved": {key: actual.get(key) for key in
                ("status", "instrumentation_complete", "experiment_sha256", "execution_identity")},
            "gate": science, "full_science_approval": bound_full_evidence(comparison_path),
            "full_controlled_report": bound_full_evidence(base_report)}
        if (_local_file_metadata(comparison_path) != comparison_metadata_before_read or
            _local_file_metadata(base_report) != base_metadata_before_read):
            raise ValueError("full evidence changed during compute read/gate/hash")
        del actual
    coverage_issues, valid_timings = [], []
    if not science["timings_match_frozen_base_report"]:
        coverage_issues.append("timing_inputs_do_not_match_frozen_base_report")
    receipts = read_json(timings_index).get("preflight_records", [])
    if not isinstance(receipts, list) or len(receipts) > 3:
        raise ValueError("invalid preflight receipt index")
    preflight_seen = set()
    for record in receipts:
        try:
            repeat = record["repeat"]
            if record.get("arm") != "N" or repeat not in {1, 2, 3} or repeat in preflight_seen:
                raise ValueError("invalid/duplicate N preflight identity")
            preflight_seen.add(repeat)
            path = Path(record["receipt"])
            if not path.is_absolute():
                path = Path(timings_index).parent / path
            receipt = read_json(path)
            run_root = Path(experiment).resolve().parent / "paired" / f"N{repeat}"
            manifest = Path(experiment).resolve().parent / f"paired-N{repeat}.json"
            if (Path(receipt["run_root"]).resolve() != run_root or Path(receipt["manifest"]).resolve() != manifest or
                path.resolve().parent != run_root / "resume-checks" or path.name != str(receipt["nonce"]) + ".json" or
                not number(receipt.get("preflight_seconds")) or receipt["preflight_seconds"] < 0):
                raise ValueError("preflight receipt identity/path/duration mismatch")
            matches = [row for row in timings if row.get("arm") == "N" and row.get("repeat") == repeat]
            if len(matches) != 1 or receipt["preflight_seconds"] > matches[0].get("wall_seconds", -1):
                raise ValueError("preflight outside primary arm wall")
            matches[0].update(preflight_seconds=receipt["preflight_seconds"],
                preflight_receipt={"path": str(path.resolve()), "sha256": digest(path)})
        except (OSError, ValueError, KeyError, TypeError) as error:
            coverage_issues.append("preflight_evidence_error:" + str(error))
    for row in timings:
        if (row.get("arm"), row.get("repeat")) not in EXPECTED or not all(number(row.get(key)) for key in ("start", "end", "wall_seconds")):
            coverage_issues.append("invalid_timing_row")
            continue
        if row["end"] <= row["start"] or abs(row["wall_seconds"] - (row["end"] - row["start"])) > .1:
            coverage_issues.append("invalid_timing_clock_or_wall")
            continue
        if row["arm"] == "N" and row.get("preflight_receipt") is None:
            row["preflight_seconds"] = None
            coverage_issues.append(f"missing_N_resume_check_receipt:N{row['repeat']}")
        valid_timings.append(row)
    if [(row["arm"], row["repeat"]) for row in sorted(valid_timings, key=lambda row: row["start"])] != ORDER:
        coverage_issues.append("missing_or_wrong_six_run_order")
    if any(left["end"] > right["start"] for left, right in zip(sorted(valid_timings, key=lambda row: row["start"]), sorted(valid_timings, key=lambda row: row["start"])[1:])):
        coverage_issues.append("arms_overlap")
    timing_bounds = {(row["arm"], row["repeat"]): (row["start"], row["end"]) for row in valid_timings}
    summaries = {key: new_summary(timing_bounds.get(key)) for key in EXPECTED}
    observation_records = []
    for path in indexed_paths(observations_index):
        try:
            observation_records.append(accumulate_observations(path, summaries, sha))
        except (OSError, ValueError, KeyError, TypeError) as error:
            coverage_issues.append("observation_error:" + str(error))
    if len(observation_records) != 1:
        # Controlled paired run intentionally uses one tree observer, avoiding double counts.
        coverage_issues.append("controlled_pair_requires_one_complete_observer_file")
    headers = [row["header"] for row in observation_records if row.get("header")]
    coverage_issues.extend(issue for row in observation_records for issue in row["issues"])
    scheduler = None
    try:
        index = read_json(scheduler_index)
        raw_path = Path(index["outer_job"])
        if not raw_path.is_absolute():
            raw_path = Path(scheduler_index).parent / raw_path
        hosts = {row.get("node") for row in valid_timings}
        if len(hosts) != 1 or None in hosts:
            raise ValueError("timing node mismatch/missing")
        host = next(iter(hosts))
        scheduler = scheduler_record(read_json(raw_path), index["outer_job_id"], host)
        scheduler["raw_evidence_path"] = str(raw_path.resolve())
        scheduler["raw_evidence_sha256"] = digest(raw_path)
        if not headers or any(header.get("host") != host or
            header.get("scheduler", {}).get("job_id") != scheduler["job_id"] or
            header.get("scheduler", {}).get("allocated_cpus") != scheduler["allocated_cpus"] or
            header.get("scheduler", {}).get("requested_cpus") != scheduler["requested_cpus"] for header in headers):
            raise ValueError("observer node/allocation/job mismatch")
        if any(row["start"] < scheduler["start"] or row["end"] > scheduler["end"] for row in valid_timings):
            raise ValueError("timings outside actual allocation lifecycle")
    except (OSError, ValueError, KeyError, TypeError) as error:
        coverage_issues.append("scheduler_evidence_error:" + str(error))
        scheduler = None
    allocated = scheduler["allocated_cpus"] if scheduler else None
    arm_rows = []
    for row in sorted(valid_timings, key=lambda row: (row["arm"], row["repeat"])):
        key = (row["arm"], row["repeat"])
        summary = summaries[key]
        arm_row = summarize_arm(summary, row, allocated)
        if scheduler:
            arm_row["requested_arm_core_hours"] = scheduler["requested_cpus"] * (row["end"] - row["start"]) / 3600
        if summary["frames"] < 2 or summary["incomplete_frames"]:
            coverage_issues.append(f"insufficient_or_incomplete_frames:{row['arm']}{row['repeat']}")
        if summary["global_incomplete_frames"] or summary["global_incomplete_intervals"]:
            coverage_issues.append(f"global_frame_failure_overlaps_arm:{row['arm']}{row['repeat']}")
        if summary["unclassified_in_arm_frames"]:
            coverage_issues.append(f"classification_loss_inside_arm:{row['arm']}{row['repeat']}")
        intervals = arm_row["sampled_covered_intervals_epoch"]
        interval = (observation_records[0].get("header") or {}).get("interval_seconds") if observation_records else None
        if (not intervals or len(intervals) != 1 or not number(interval) or interval <= 0 or
            intervals[0][0] - row["start"] > interval * 1.25 or row["end"] - intervals[-1][1] > interval * 1.25):
            coverage_issues.append(f"insufficient_contiguous_arm_coverage:{row['arm']}{row['repeat']}")
        if arm_row["peak_sampled_tree_rss_bytes"] is None or summary["io_missing_processes"]:
            coverage_issues.append(f"missing_memory_or_io:{row['arm']}{row['repeat']}")
        if not observation_records or any(record.get("first_frame_epoch") is None or
            record["first_frame_epoch"] > row["start"] or record["last_frame_epoch"] < row["end"] for record in observation_records):
            coverage_issues.append(f"observer_does_not_cover_arm_boundaries:{row['arm']}{row['repeat']}")
        arm_rows.append(arm_row)
    # Persist the union only: stage slices overlap across chromosomes, never sum stage walls.
    overall = {}
    for arm in ("R", "N"):
        rows = [row for row in arm_rows if row["arm"] == arm]
        overall[arm] = {"all_three_runs": rows, "primary_wall_seconds": [row["primary_wall_seconds"] for row in rows],
            "median_primary_wall_seconds": statistics.median(row["primary_wall_seconds"] for row in rows) if rows else None,
            "allocated_arm_core_hours": [row["allocated_arm_core_hours"] for row in rows],
            "gnu_cpu_seconds": [row["gnu_cpu_seconds"] for row in rows]}
    if scheduler:
        union = union_intervals([(row["start"], row["end"]) for row in valid_timings], scheduler["start"], scheduler["end"])
        scheduler["primary_arms_occupied_wall_seconds"] = interval_seconds(union)
        scheduler["non_arm_allocation_overhead_seconds"] = scheduler["occupancy_seconds"] - interval_seconds(union)
        scheduler["whole_job_queue_semantics"] = "one shared paired allocation; no individual arm queue"
        scheduler["non_arm_overhead_semantics"] = "all allocation occupancy outside arm intervals, including observer/setup/hash/report gaps; not observer-only"
    report = {"schema_version": 1, "experiment_sha256": sha, "reporter_source_sha256": digest(__file__),
        "execution_identity": (base.get("comparison") or {}).get("execution_identity"),
        "controlled_admission_receipt": admission_receipt,
        "frozen_base_report": str(Path(base_report).resolve()),
        "frozen_base_report_sha256": digest(base_report), "science_gate": science,
        "sampled_resource_coverage_valid": bool(science["six_timing_rows_present"] and not coverage_issues),
        "coverage_issues": sorted(set(coverage_issues)), "paired": overall, "outer_scheduler": scheduler,
        "observation_records": observation_records, "task7_complete": False,
        "remaining_requirements": ["full scientific/test acceptance and all six paired runs remain required",
            "independent real-cluster three-pair timing/science evidence and remote co-located observer attachment",
            "exact worker lifecycles/stage boundaries/critical path need reviewed lifecycle evidence",
            "full mcool/balanced/production acceptance under Task9"],
        "preflight_disclosure": "N mandatory resume-check remains in primary wall; absent preflight_seconds is unknown",
        "gnu_semantics": "user+system accounting includes reaped descendant accounting; never add sampled CPU to it; %I/%O are filesystem operations, not bytes",
        "observer_overhead_semantics": "own CPU/wall and main-thread-only IO separately recorded; full-process own IO unknown; raw process IO can include reaped workload; observer excluded from science samples within existing20 allocation",
        "sampling_limitations": ["never-seen workers and final counter losses unknown", "RSS shared-page double count; PSS optional",
            "CPU-progress polling does not prove simultaneous execution", "inline R prep/finalization and broad-driver subparts unknown"]}
    if science["paired_valid"] and len(valid_timings) == 6 and {(row["arm"], row["repeat"]) for row in valid_timings} == EXPECTED:
        r, n = [overall[arm]["median_primary_wall_seconds"] for arm in ("R", "N")]
        if n and r:
            report["median_primary_wall_ratio_R_over_N"] = r / n
            report["ratio_scope"] = "science-gated primary timing; resource completeness separately gated"
        if scheduler:
            medians = [statistics.median(overall[arm]["allocated_arm_core_hours"]) for arm in ("R", "N")]
            report["median_allocated_arm_cost_ratio_R_over_N"] = medians[0] / medians[1]
    return report


def require_paired_valid(report):
    """Optional external orchestration guard; frozen cluster code is untouched."""
    if report.get("science_gate", {}).get("paired_valid") is not True:
        raise ValueError("real cluster timing requires prior accepted controlled paired comparisons")


def index_rows(path, key):
    rows = read_json(path).get(key)
    if not isinstance(rows, list) or len(rows) > 20000:
        raise ValueError("invalid/bounded explicit index rows: " + key)
    return rows


def named_path(value, index):
    path = Path(value)
    return path if path.is_absolute() else Path(index).parent / path


def terminal_scheduler_record(payload, job_id):
    """Keep actual/requested costs even for a known unsuccessful allocation."""
    from observe_tad_resources import execution_nodes
    job = scheduler_job(payload, job_id)
    if str(job.get("jobId")) != str(job_id) or job.get("queue") != "arm" or job.get("state") not in {
        "SUCCEEDED", "FAILED", "CANCELED", "CANCELLED", "ENDED"}:
        raise ValueError("unknown/nonterminal/wrong scheduler identity")
    groups = job["resGroups"]
    if not groups or any(group.get("replica", 1) != 1 for group in groups):
        raise ValueError("unsupported scheduler replica")
    def cpu(value):
        if isinstance(value, bool) or int(value) != float(value) or int(value) < 1:
            raise ValueError("invalid scheduler CPU")
        return int(value)
    requested = sum(cpu(group["resReq"]["cpu"]) for group in groups)
    allocated = sum(cpu(group["resAlloc"]["cpu"]) for group in groups)
    usage_nodes = execution_nodes([row["execNode"] for group in groups for row in group.get("nodeResUsages", [])])
    task_nodes = execution_nodes(job.get("taskExecNodes"))
    if usage_nodes and task_nodes is not None and usage_nodes != task_nodes:
        raise ValueError("scheduler node sources disagree")
    nodes = sorted(usage_nodes if usage_nodes else task_nodes or [])
    if len(nodes) != 1 or ("taskExecNodesCount" in job and cpu(job["taskExecNodesCount"]) != 1):
        raise ValueError("scheduler single-node evidence missing/conflicting")
    submitted, start, end = [utc_seconds(job[key]) for key in ("createTime", "startTime", "endTime")]
    if not submitted <= start <= end:
        raise ValueError("invalid scheduler lifecycle")
    usage = job["totalResUsage"]
    cpu_seconds = sum(float(usage[key]) for key in ("userCpuTimeTotal", "systemCpuTimeTotal"))
    if not math.isfinite(cpu_seconds) or cpu_seconds < 0:
        raise ValueError("invalid scheduler CPU usage")
    return {"job_id": str(job_id), "state": job["state"], "queue": job["queue"], "nodes": nodes,
        "submitted_script": job.get("cmd"), "execution_cwd": job.get("execPath"), "user": job.get("user"),
        "job_name": job.get("jobName"),
        "requested_cpus": requested, "allocated_cpus": allocated, "submitted": submitted, "start": start, "end": end,
        "queue_seconds": start - submitted, "occupancy_seconds": end - start,
        "requested_core_hours": requested * (end - start) / 3600,
        "allocated_core_hours": allocated * (end - start) / 3600, "cpu_seconds": cpu_seconds,
        "raw_coreHours_uninterpreted": usage.get("coreHours"),
        "scheduler_timestamp_resolution_seconds": max(1 if "." not in job[key] else
            10 ** -len(job[key].split(".", 1)[1].split("+", 1)[0].rstrip("Z")) for key in ("createTime", "startTime", "endTime"))}


def validate_allocation_envelope(stream, actual, descriptor, binding):
    ready = stream["ready"]
    admission = scheduler_job(read_json(ready["allocation_record"]), binding["job_id"])
    identity = {"job_id": str(admission["jobId"]), "queue": admission.get("queue"),
        "submitted_script": admission.get("cmd"), "execution_cwd": admission.get("execPath"),
        "user": admission.get("user"), "job_name": admission.get("jobName"),
        "submitted": utc_seconds(admission["createTime"]), "start": utc_seconds(admission["startTime"])}
    if any(identity[key] != actual.get(key) for key in identity):
        raise ValueError("admission/terminal immutable scheduler identity or start conflict")
    if actual["submitted_script"] != binding.get("submitted_wrapper", binding["reviewed_wrapper"]) or actual["execution_cwd"] != descriptor["cwd"]:
        raise ValueError("terminal allocation executes another bound script/cwd")
    envelope = stream["envelope"]
    tolerance = 2 * actual["scheduler_timestamp_resolution_seconds"]
    if envelope is None or envelope["duration_lower_seconds"] > actual["occupancy_seconds"] + tolerance:
        raise ValueError("child envelope exceeds physical allocation occupancy plus scheduler timestamp uncertainty")
    stream["allocation_envelope_binding"] = {"duration_compatible": True,
        "scheduler_endpoint_uncertainty_seconds": tolerance,
        "immutable_admission_terminal_identity_valid": True, "absolute_placement_validated": False,
        "absolute_placement_uncertainty": "no verified scheduler-to-host UTC offset; duration uses local monotonic and scheduler occupancy"}


def progress_intervals(samples, lower, upper):
    # cpu_progress is the delta ENDING at the right sample. The left sample's
    # prior work cannot charge the following idle interval.
    intervals = [(left["monotonic"], right["monotonic"]) for left, right in zip(samples, samples[1:])
                 if right["cpu_progress_workers"] > 1 and right.get("delta_interval_valid", True)]
    return union_intervals(intervals, lower, upper)


def read_cluster_stream(path, descriptor, binding, descriptor_hash, binding_hash):
    """Stream bounded JSONL; identities qualified by admitted host + boot."""
    ready = launch = wait = finish = closure = None
    root_identity = None
    previous, last_seen, samples, stage_intervals, issues = None, {}, [], {}, []
    seen_identities, sampling_losses = set(), []
    counts = Counter()
    def issue(value):
        counts[value] += 1
        if value not in issues and len(issues) < 64:
            issues.append(value)
    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            if len(line) > MAX_LINE:
                raise ValueError("oversized cluster observation line")
            row = json.loads(line)
            kind = row.get("type")
            if closure is not None:
                issue("record_after_closure")
            if kind == "ready":
                if ready is not None:
                    issue("duplicate_ready")
                ready = row
                if (row.get("schema_version") != 2 or row.get("descriptor_sha256") != descriptor_hash or
                    row.get("binding_sha256") != binding_hash or row.get("observation_id") != descriptor["observation_id"] or
                    row.get("experiment_sha256") != descriptor["experiment_sha256"] or
                    row.get("jobscript_sha256") != descriptor["jobscript_sha256"] or
                    row.get("observer_source_sha256") != descriptor["observer_source_sha256"] or
                    not row.get("host") or not row.get("boot_id") or
                    row.get("scheduler", {}).get("job_id") != binding["job_id"] or
                    row.get("scheduler", {}).get("requested_cpus") != descriptor["requested_cpus"] or
                    row.get("scheduler", {}).get("allocated_cpus") != descriptor["requested_cpus"]):
                    issue("ready_descriptor_binding_allocation_conflict")
                admission = read_json(row["allocation_record"])
                if digest(row["allocation_record"]) != row["allocation_record_sha256"]:
                    issue("admission_raw_hash_conflict")
                try:
                    own_job = scheduler_job(admission, binding["job_id"])
                    if own_job.get("cmd") != binding.get("submitted_wrapper", binding["reviewed_wrapper"]) or own_job.get("execPath") != descriptor["cwd"]:
                        issue("admission_wrong_submitted_script_or_cwd")
                    allocation_identity(own_job, row["host"], binding["job_id"],
                                        descriptor["requested_cpus"], require_requested=True)
                except (ValueError, KeyError, TypeError):
                    issue("admission_raw_identity_conflict")
                if not number(row.get("interval_seconds")) or not .01 <= row["interval_seconds"] <= 30 or not number(row.get("clock_ticks_per_second")):
                    issue("invalid_sampling_settings")
                if row.get("allocation_query", {}).get("argv") != ["djob", "-J", "-ll", binding["job_id"]]:
                    issue("missing_exact_own_job_admission_query")
            elif kind == "child_launch":
                if ready is None:
                    issue("science_launch_before_admission")
                if launch is not None:
                    issue("duplicate_science_launch")
                launch = row
                if row.get("command") != descriptor["child_argv"] or row.get("cwd") != descriptor["cwd"]:
                    issue("original_child_boundary_conflict")
            elif kind == "root_identity":
                if root_identity is not None:
                    issue("duplicate_root_identity")
                root_identity = (row["pid"], row["start_ticks"])
                if launch is None or root_identity[0] != launch["pid"]:
                    issue("root_launch_identity_conflict")
            elif kind == "frame":
                if ready is None or launch is None or root_identity is None:
                    issue("sample_before_admission_launch_identity")
                    continue
                if not row.get("complete"):
                    issue("incomplete_frame")
                if not all(number(row.get(key)) for key in ("epoch", "monotonic")):
                    issue("invalid_sample_clock")
                    continue
                delta_interval_valid = False
                if previous:
                    dm = row["monotonic"] - previous["monotonic"]
                    de = row["epoch"] - previous["epoch"]
                    if dm <= 0 or abs(dm - de) > .1:
                        issue("local_clock_jump_or_nonmonotonic")
                    if dm > ready["interval_seconds"] * 3:
                        issue("sampling_gap")
                    delta_interval_valid = 0 < dm <= ready["interval_seconds"] * 3 and abs(dm - de) <= .1
                    if dm > 0:
                        for stage in {p.get("classification", {}).get("stage") for p in previous.get("processes", [])} - {None}:
                            stage_intervals.setdefault(stage, []).append((previous["monotonic"], row["monotonic"]))
                previous = row
                processes = row.get("processes", [])
                if not isinstance(processes, list) or len(processes) > MAX_PROCESSES:
                    raise ValueError("invalid bounded cluster frame")
                rss = pss = 0
                pss_known, progress, uncertain = True, 0, 0
                roles = Counter()
                for process in processes:
                    seen_identities.add((process["pid"], process["start_ticks"]))
                    if len(seen_identities) > MAX_PROCESSES:
                        raise ValueError("sampled identity capacity exceeded")
                    classification = process.get("classification", {})
                    if any(classification.get(key) != descriptor.get(key) for key in ("arm", "repeat", "rule", "chromosome", "batch")) or classification.get("job_id") != binding["job_id"]:
                        issue("process_context_conflict")
                    role = classification.get("role")
                    roles[role] += 1
                    if role in {None, "unknown", "conflict", "uncertain-worker"}:
                        uncertain += 1
                        issue("unexplained_classification")
                    if process["pid"] == ready.get("observer_pid"):
                        issue("observer_in_science_tree")
                    if role == "worker" and process.get("cpu_progress"):
                        progress += 1
                    if not number(process.get("rss_bytes")) or process["rss_bytes"] < 0:
                        issue("missing_sampled_memory")
                    else:
                        rss += process["rss_bytes"]
                    if process.get("pss_bytes") is None:
                        pss_known = False
                    else:
                        pss += process["pss_bytes"]
                samples.append({"monotonic": row["monotonic"], "epoch": row["epoch"], "rss_bytes": rss,
                    "delta_interval_valid": delta_interval_valid,
                    "pss_bytes": pss if pss_known else None, "cpu_progress_workers": progress,
                    "uncertain_workers": uncertain, "roles": dict(roles)})
                if len(samples) > 200000:
                    raise ValueError("explicit cluster sample capacity exceeded")
            elif kind == "last_seen":
                process = row["process"]
                key = (process["pid"], process["start_ticks"])
                if key in last_seen:
                    issue("duplicate_last_seen_identity")
                last_seen[key] = process
                if len(last_seen) > MAX_PROCESSES:
                    raise ValueError("cluster identity capacity exceeded")
            elif kind == "child_wait":
                if launch is None:
                    issue("child_wait_before_launch")
                if wait is not None:
                    issue("duplicate_child_wait")
                wait = row
            elif kind == "finish":
                if wait is None:
                    issue("finish_before_child_wait")
                if finish is not None:
                    issue("duplicate_finish")
                finish = row
            elif kind == "closure":
                if finish is None:
                    issue("closure_before_finish")
                closure = row
            elif kind == "sampling_loss":
                sampling_losses.append(row)
            elif kind in {"collector_failure", "admission_failure"}:
                issue(kind)
            else:
                issue("unknown_stream_record")
    if not all(value is not None for value in (ready, launch, wait, finish, closure)):
        issue("missing_mandatory_stream_lifecycle")
    if closure and (closure.get("resource_complete") is not True or closure.get("child_returncode") != 0):
        issue("incomplete_or_failed_child_closure")
    if finish and finish.get("stop") != "tree_finished":
        issue("incomplete_finish")
    if seen_identities != set(last_seen):
        issue("missing_or_extra_last_seen_identity")
    if root_identity is None and not any(row.get("reason") == "short_child_identity_unavailable" for row in sampling_losses):
        issue("root_identity_missing_without_disclosed_short_child_loss")
    envelope = None
    if launch and wait:
        before, after, ended = launch["before"], launch["after"], wait["wait_return"]
        if not all(number(clock.get(key)) for clock in (before, after, ended) for key in ("epoch", "monotonic")):
            issue("invalid_child_envelope")
        elif not before["monotonic"] <= after["monotonic"] <= ended["monotonic"]:
            issue("invalid_child_envelope_order")
        else:
            if wait.get("returncode") != 0 or closure and closure.get("child_returncode") != wait.get("returncode"):
                issue("child_wait_closure_status_conflict")
            if abs((ended["epoch"] - before["epoch"]) - (ended["monotonic"] - before["monotonic"])) > .1:
                issue("child_envelope_clock_jump")
            envelope = {"launch_before": before, "launch_after": after, "wait_return": ended,
                "launch_uncertainty_seconds": after["monotonic"] - before["monotonic"],
                "duration_lower_seconds": ended["monotonic"] - after["monotonic"],
                "duration_upper_seconds": ended["monotonic"] - before["monotonic"],
                "includes": "immutable stage jobscript execution plus launch/wait uncertainty; excludes admission/setup/teardown"}
            if samples and ready:
                if samples[0]["monotonic"] - after["monotonic"] > ready["interval_seconds"] * 3:
                    issue("opening_sample_coverage_gap")
                if ended["monotonic"] - samples[-1]["monotonic"] > ready["interval_seconds"] * 3:
                    issue("closing_sample_coverage_gap")
            if not samples and not sampling_losses:
                issue("missing_sampling_without_disclosed_loss")
            for stage, intervals in stage_intervals.items():
                stage_intervals[stage] = union_intervals(intervals, before["monotonic"], ended["monotonic"])
    if not samples:
        # The envelope survives a short-lived missed child, but RSS/CPU remains
        # unknown. This is disclosed sampled uncertainty, not a missing stream.
        samples = []
    host, boot = (ready or {}).get("host"), (ready or {}).get("boot_id")
    raw_io = [{"identity": [host, boot, pid, ticks], "raw_proc_io": process.get("io")}
              for (pid, ticks), process in last_seen.items()]
    own_cpu = sum(process["utime_ticks"] + process["stime_ticks"] for process in last_seen.values())
    science_cpu = sum(process["utime_ticks"] + process["stime_ticks"] for process in last_seen.values()
                      if process.get("classification", {}).get("role") in {"serial-science", "driver", "worker"})
    result = {"job_id": binding["job_id"], "host": host, "boot_id": boot, "issues": issues,
        "raw_stream_path": str(Path(path).resolve()), "raw_stream_sha256": digest(path),
        "issue_counts": dict(counts), "valid": not counts, "ready": ready, "envelope": envelope,
        "samples": samples, "last_seen_identity_count": len(last_seen),
        "last_seen_cpu_seconds_lower_bound": own_cpu / ready["clock_ticks_per_second"] if ready and last_seen else None,
        "last_seen_science_cpu_seconds_lower_bound": science_cpu / ready["clock_ticks_per_second"] if ready and last_seen else None,
        "sampling_losses": sampling_losses + (finish or {}).get("sampling_losses", []),
        "peak_sampled_tree_rss_bytes": max((s["rss_bytes"] for s in samples), default=None),
        "peak_sampled_tree_pss_bytes": max((s["pss_bytes"] for s in samples if s["pss_bytes"] is not None), default=None),
        "io_raw_last_seen_by_identity": raw_io, "whole_science_byte_io": None,
        "stage_sampled_intervals_monotonic": stage_intervals,
        "observer_overhead": (finish or {}).get("observer_overhead"),
        "science_cpu_semantics": "owned tree CPU lower bound includes dispatch/controller/serial rows; role evidence separated in samples",
        "uncertainty": ["never-seen children and missed final CPU increments unknown", "non-additive raw IO; whole science bytes unknown",
            "sampled RSS double-counts shared pages and can miss peaks", "progressing workers do not prove exact simultaneous execution"]}
    result["sampled_progressing_worker_parallel_intervals_monotonic"] = progress_intervals(samples,
        envelope["launch_before"]["monotonic"], envelope["wait_return"]["monotonic"]) if envelope else []
    result["sampled_progressing_worker_parallel_union_seconds"] = interval_seconds(
        result["sampled_progressing_worker_parallel_intervals_monotonic"]) if samples else None
    return result


def scheduling_critical_path(jobs, target_job_id):
    """Latest-finished dependency chain in scheduler clock; preserve tied chains."""
    by_id = {row["job_id"]: row for row in jobs}
    if len(by_id) != len(jobs) or target_job_id not in by_id:
        raise ValueError("duplicate/missing stage DAG target")
    active, cache = set(), {}
    edges = []
    def visit(job_id):
        if job_id in active or job_id not in by_id:
            raise ValueError("cyclic/missing stage DAG dependency")
        if job_id in cache:
            return cache[job_id]
        active.add(job_id)
        row = by_id[job_id]
        dependencies = row.get("dependencies", [])
        if len(set(dependencies)) != len(dependencies):
            raise ValueError("duplicate stage DAG edge")
        for parent_id in dependencies:
            visit(parent_id)
        precision = row.get("scheduler_timestamp_resolution_seconds", 1)
        if dependencies:
            latest = max(by_id[parent]["end"] for parent in dependencies)
            selected = [parent for parent in dependencies if latest - by_id[parent]["end"] <= precision]
            if row["start"] + precision < latest:
                raise ValueError("stage started before required dependency completed")
            chains = [chain + [job_id] for parent in selected for chain in cache[parent]]
            for parent in selected:
                edges.append({"parent": parent, "child": job_id,
                    "dependency_wait_seconds": max(0, row["start"] - by_id[parent]["end"]),
                    "queue_seconds": row["start"] - row["submitted"],
                    "submit_after_dependency_seconds": row["submitted"] - by_id[parent]["end"]})
        else:
            chains = [[job_id]]
        if len(chains) > 128:
            raise ValueError("critical path ties exceed explicit capacity; retain DAG for review")
        cache[job_id] = chains
        active.remove(job_id)
        return chains
    chains = visit(target_job_id)
    return {"terminal_job_id": target_job_id, "chains": chains, "edges": edges,
        "semantics": "actual stage scheduling chain selected by latest dependency completion; queue/wait overlap, never sum them",
        "uncertainty": "scheduler timestamp resolution applies; child envelopes use host-local clock; not internal scientific function path"}


def same_host_memory(observations):
    """Latest sample within one interval; align only the same host+boot clock."""
    groups = {}
    for observation in observations:
        groups.setdefault((observation["host"], observation["boot_id"]), []).append(observation)
    result = []
    for (host, boot), rows in groups.items():
        # Iterating sample timestamps prevents independent peaks from being added.
        events = sorted((sample["monotonic"], index, sample) for index, row in enumerate(rows) for sample in row["samples"])
        current, peak, complete_samples = {}, None, 0
        for timestamp, index, sample in events:
            current[index] = sample
            active = [j for j, row in enumerate(rows) if row["envelope"] and
                      row["envelope"]["launch_before"]["monotonic"] <= timestamp <= row["envelope"]["wait_return"]["monotonic"]]
            values = [current[j]["rss_bytes"] for j in active if j in current and
                      timestamp - current[j]["monotonic"] <= rows[j]["ready"]["interval_seconds"] * 1.25]
            if active and len(values) == len(active):
                total = sum(values)
                peak = total if peak is None else max(peak, total)
                complete_samples += 1
        result.append({"host": host, "boot_id": boot, "peak_estimated_coincident_rss_bytes": peak,
            "complete_estimate_samples": complete_samples,
            "semantics": "same-host monotonic latest samples, age <=1.25 sample intervals; shared pages double-counted; not instantaneous peak"})
    return result


def cluster_science_gate(base, sha, controlled):
    prior = base.get("comparison") or {}
    paired = scientific_gate(controlled, sha, controlled.get("runs", []))
    comparisons = base.get("cluster_comparisons", [])
    identifiers = [(row.get("arm"), row.get("repeat")) for row in base.get("cluster_runs", [])]
    cluster = (base.get("cluster_valid") is True and len(identifiers) == 6 and set(identifiers) == EXPECTED and
        len(comparisons) == 3 and {row.get("repeat") for row in comparisons} == {1, 2, 3} and
        all(row.get("status") in PASS and row.get("persistent_coverage_complete") is True and
            row.get("execution_identity") == prior.get("execution_identity") for row in comparisons) and
        not any(row.get("command") in {"cluster", "verify"} for row in base.get("failures", [])))
    full = (prior.get("status") in PASS and prior.get("instrumentation_complete") is True and
            prior.get("experiment_sha256") == sha and prior.get("execution_identity") is not None)
    same = controlled.get("comparison", {}).get("execution_identity") == prior.get("execution_identity")
    return {"prior_instrumented_science_valid": full, "controlled_all_three_pairs_valid": bool(paired["paired_valid"] and same),
            "cluster_all_three_pairs_valid": cluster, "scientific_execution_identity": prior.get("execution_identity"),
            "valid": bool(full and paired["paired_valid"] and same and cluster)}


def build_cluster_report(experiment, base_report, observations_index, scheduler_index,
                         base_report_max_bytes=BASE_REPORT_MAX_BYTES):
    from tad_staged_cluster import concurrency_timeline
    import hashlib
    sha = digest(experiment)
    manifest = read_json(experiment)
    index = read_json(observations_index)
    base = load_base_report(base_report, base_report_max_bytes)
    controlled_path = named_path(index["controlled_report"], observations_index)
    controlled_supplement = read_json(controlled_path)
    if digest(controlled_path) != index["controlled_report_sha256"]:
        raise ValueError("controlled report changed after admission guard")
    controlled = read_controlled_evidence(controlled_supplement, sha,
        (base.get("comparison") or {}).get("execution_identity"), base_report_max_bytes)
    science = cluster_science_gate(base, sha, controlled)
    arms = index_rows(observations_index, "arms")
    issues, scheduler_by_id, arm_results, all_observations = [], {}, [], []
    def problem(value):
        if value not in issues:
            issues.append(value)
    for name, path in (("scripts/observe_tad_resources.py", Path(__file__).with_name("observe_tad_resources.py")),
                       ("scripts/report_tad_resources.py", Path(__file__)),
                       ("scripts/tad_staged_cluster.py", Path(__file__).with_name("tad_staged_cluster.py"))):
        if manifest.get("execution_hashes", {}).get(name) != digest(path):
            problem("unfrozen_or_changed_executed_resource_source:" + name)
    arm_keys = [(row.get("arm"), row.get("repeat")) for row in arms]
    if len(arm_keys) != 6 or set(arm_keys) != EXPECTED:
        problem("six_arm_index_missing_or_duplicate")
    scheduler_entries = index_rows(scheduler_index, "jobs")
    scheduler_ids = [str(row["job_id"]) for row in scheduler_entries]
    if len(set(scheduler_ids)) != len(scheduler_ids):
        problem("duplicate_scheduler_index_jobs")
    scheduler_join_valid = len(set(scheduler_ids)) == len(scheduler_ids)
    for entry in scheduler_entries:
        job_id = str(entry["job_id"])
        try:
            path = named_path(entry["path"], scheduler_index)
            row = terminal_scheduler_record(read_json(path), job_id)
            row.update(role=entry["role"], raw_evidence=str(path), raw_sha256=digest(path))
            scheduler_by_id[job_id] = row
            if row["state"] != "SUCCEEDED":
                problem("unsuccessful_scheduler_job:" + job_id)
        except (OSError, ValueError, KeyError, TypeError) as error:
            scheduler_join_valid = False
            problem("scheduler_job_error:" + job_id + ":" + str(error))
    # Include preflight/validation/comparison/report jobs for the actual global20
    # cap; every all-job ledger entry must have exactly one terminal scheduler row.
    all_job_path = named_path(index["all_job_timeline"], observations_index)
    global_ledger = read_json(all_job_path)["jobs"]
    ledger_ids = [str(row["job_id"]) for row in global_ledger]
    if len(set(ledger_ids)) != len(ledger_ids) or set(ledger_ids) != set(scheduler_ids):
        scheduler_join_valid = False
        problem("global_ledger_scheduler_join_missing_duplicate_or_extra")
    for row in global_ledger:
        actual = scheduler_by_id.get(str(row["job_id"]))
        if actual is None or any(row.get(key) != actual.get(key) for key in ("start", "end", "requested_cpus", "allocated_cpus", "role")):
            scheduler_join_valid = False
            problem("global_ledger_scheduler_conflict:" + str(row["job_id"]))
    # Independent durable submission witnesses prevent both generated summary
    # lists from omitting the same interrupted preflight/other allocation.
    try:
        from tad_staged_cluster import worker_ledger
        control_root = named_path(index["control_root"], observations_index)
        if control_root != Path(experiment).parent / "cluster-control":
            raise ValueError("durable submission control root identity conflict")
        markers = sorted(control_root.glob("*/job.json"))
        if len(markers) > 20000:
            raise ValueError("durable marker index capacity exceeded")
        durable_ids = [str(read_json(path)["job_id"]) for path in markers]
        for arm in arms:
            if arm.get("arm") == "N":
                durable_ids.extend(row[0] for row in worker_ledger(named_path(arm["submission_ledger"], observations_index)))
        if len(durable_ids) != len(set(durable_ids)) or set(durable_ids) != set(ledger_ids):
            raise ValueError("durable allocation witnesses disagree with complete global ledger")
    except (OSError, ValueError, KeyError, TypeError) as error:
        scheduler_join_valid = False
        problem("durable_allocation_join_error:" + str(error))
    timeline = None
    try:
        timeline = concurrency_timeline(list(scheduler_by_id.values()))
        timeline["partial"] = not scheduler_join_valid
    except ValueError as error:
        problem("global20_violation:" + str(error))
    streams, descriptors, observed_jobs = set(), set(), set()
    sampling_settings = set()
    for arm in arms:
        arm_key = (arm["arm"], arm["repeat"])
        label = f"{arm_key[0]}{arm_key[1]}"
        try:
            resources = read_json(named_path(arm["resources"], observations_index))
            if (resources.get("arm"), resources.get("repeat")) != arm_key:
                raise ValueError("arm resource identity conflict")
            resource_ids = [str(row["job_id"]) for row in resources["jobs"]]
            entries = arm["jobs"]
            entry_ids = [str(row["job_id"]) for row in entries]
            if len(set(resource_ids)) != len(resource_ids) or len(set(entry_ids)) != len(entry_ids) or set(resource_ids) != set(entry_ids):
                raise ValueError("every-arm-job stream join missing/duplicate/extra")
            base_rows = [row for row in base.get("cluster_runs", []) if (row.get("arm"), row.get("repeat")) == arm_key]
            # report_experiment adds only these3 computed fields to resources.
            if len(base_rows) != 1 or any(base_rows[0].get(key) != resources.get(key) for key in resources):
                raise ValueError("arm resources disagree with frozen base report")
            ledger = []
            if arm_key[0] == "N":
                ledger_path = named_path(arm["submission_ledger"], observations_index)
                with ledger_path.open(encoding="utf-8") as handle:
                    for line in handle:
                        if len(line) > MAX_LINE or len(ledger) >= 20000:
                            raise ValueError("adapter ledger exceeds explicit bounds")
                        if line.strip():
                            row = line.rstrip("\n").split("\t")
                            if len(row) != 4:
                                raise ValueError("malformed adapter ledger")
                            ledger.append(row)
                worker_ids = [row[0] for row in ledger]
                if len(set(worker_ids)) != len(worker_ids) or set(worker_ids) != set(resource_ids) - {resources["root_job_id"]}:
                    raise ValueError("adapter ledger does not join every worker")
            outputs, jobs, observations, controller = {}, [], [], None
            for entry in entries:
                job_id = str(entry["job_id"])
                if job_id in observed_jobs or entry["stream"] in streams or entry["descriptor"] in descriptors:
                    raise ValueError("duplicate job/stream/descriptor identity across arms")
                observed_jobs.add(job_id)
                streams.add(entry["stream"])
                descriptors.add(entry["descriptor"])
                descriptor_path = named_path(entry["descriptor"], observations_index)
                binding_path = named_path(entry["binding"], observations_index)
                descriptor, binding = read_json(descriptor_path), read_json(binding_path)
                validate_descriptor(descriptor, descriptor["child_argv"])
                body = dict(descriptor)
                observation_id = body.pop("observation_id")
                if hashlib.sha256(json.dumps(body, sort_keys=True).encode()).hexdigest() != observation_id:
                    raise ValueError("observation identity is not its immutable descriptor identity")
                if ((descriptor["arm"], descriptor["repeat"]) != arm_key or descriptor["experiment_sha256"] != sha or
                    descriptor["observer_source_sha256"] != manifest["execution_hashes"].get("scripts/observe_tad_resources.py") or
                    binding["job_id"] != job_id or binding["observation_id"] != observation_id or
                    binding["descriptor_sha256"] != digest(descriptor_path) or entry["observation_id"] != observation_id or
                    digest(binding["reviewed_wrapper"]) != binding["reviewed_wrapper_sha256"]):
                    raise ValueError("frozen experiment/observer/descriptor/binding identity conflict")
                clone_path = named_path(arm["arm_manifest"], observations_index)
                clone = read_json(clone_path)
                if Path(descriptor["arm_manifest"]) != clone_path or any(clone.get(key) != value for key, value in manifest.items()
                    if key not in {"run_root", "experiment_path", "validation_trace"}):
                    raise ValueError("arm clone scientific identity changed")
                if Path(clone["run_root"]) != Path(experiment).parent / "cluster" / label:
                    raise ValueError("arm clone is outside this frozen experiment's exact cluster output")
                if descriptor.get("prepared_manifest") and digest(descriptor["prepared_manifest"]) != descriptor["prepared_manifest_sha256"]:
                    raise ValueError("prepared attribution manifest changed")
                actual = scheduler_by_id[job_id]
                resource_rows = [row for row in resources["jobs"] if str(row["job_id"]) == job_id]
                if len(resource_rows) != 1 or any(resource_rows[0].get(key) != actual.get(key) for key in
                    ("start", "end", "requested_cpus", "allocated_cpus")):
                    raise ValueError("arm resource ledger differs from authentic scheduler lifecycle/allocation")
                if actual["requested_cpus"] != descriptor["requested_cpus"] or actual["allocated_cpus"] != descriptor["requested_cpus"]:
                    raise ValueError("reviewed request/actual allocation mismatch")
                if descriptor["role"] == "stage-controller":
                    matches = [row for row in ledger if row[0] == job_id]
                    if len(matches) != 1 or matches[0][1:3] != [str(descriptor["requested_cpus"]), descriptor["rule"]] or binding["submitted_wrapper"] != matches[0][3] or digest(matches[0][3]) != binding["submitted_wrapper_sha256"]:
                        raise ValueError("adapter ledger/wrapper binding conflict")
                    props = descriptor["properties"]
                    lines = Path(descriptor["jobscript"]).read_text().splitlines()
                    recorded = [json.loads(line[len("# properties = "):]) for line in lines if line.startswith("# properties = ")]
                    if recorded != [props] or props["output"] != descriptor["outputs"] or props["input"] != descriptor["inputs"]:
                        raise ValueError("immutable Snakemake properties/input/output conflict")
                    for output in descriptor["outputs"]:
                        if output in outputs:
                            raise ValueError("multiple stage jobs own the same output")
                        outputs[output] = job_id
                elif job_id == resources["root_job_id"]:
                    if controller is not None:
                        raise ValueError("duplicate root observer")
                    controller = descriptor
                else:
                    raise ValueError("unexpected non-root/non-worker allocation")
                stream = read_cluster_stream(named_path(entry["stream"], observations_index), descriptor, binding,
                                             digest(descriptor_path), digest(binding_path))
                if stream["host"] != actual["nodes"][0]:
                    raise ValueError("stream host differs from scheduler allocation")
                validate_allocation_envelope(stream, actual, descriptor, binding)
                sampling_settings.add((stream["ready"]["interval_seconds"], stream["ready"]["pss_requested"]))
                if not stream["valid"]:
                    for issue in stream["issues"]:
                        problem("observer:" + job_id + ":" + issue)
                observations.append(stream)
                jobs.append(dict(actual, descriptor=descriptor, stream=stream, stage=descriptor["stage"],
                                 role=descriptor["role"], dependencies=[]))
            if controller is None:
                raise ValueError("missing admitted root/controller stream")
            for job in jobs:
                descriptor = job["descriptor"]
                if descriptor["role"] == "stage-controller":
                    parent = read_json(descriptor["parent_binding"])
                    if parent["job_id"] != resources["root_job_id"] or parent["job_id"] != descriptor["parent_job_id"] or parent["observation_id"] != descriptor["parent_observation_id"]:
                        raise ValueError("worker parent/controller binding conflict")
                    job["dependencies"] = sorted({outputs[path] for path in descriptor["inputs"] if path in outputs})
            stages = [job for job in jobs if job["role"] == "stage-controller"]
            critical = None
            if arm_key[0] == "N":
                collect = [job for job in stages if job["stage"] == "collect"]
                if len(collect) != 1:
                    raise ValueError("missing/duplicate terminal collect stage")
                critical = scheduling_critical_path(stages, collect[0]["job_id"])
                # Full instrumented verification binds known science paths;
                # here resumed/skipped stages are never invented as observed jobs.
                run_root = Path(read_json(arm["arm_manifest"])["run_root"])
                for job in stages:
                    for input_path in job["descriptor"]["inputs"]:
                        if run_root in Path(input_path).parents and input_path not in outputs:
                            raise ValueError("unobserved upstream stage inside measured arm")
                critical["controller_allocation_job_id"] = resources["root_job_id"]
                critical["controller_start_before_first_stage_seconds"] = min(job["start"] for job in stages) - scheduler_by_id[resources["root_job_id"]]["start"]
                critical["controller_end_after_collect_seconds"] = scheduler_by_id[resources["root_job_id"]]["end"] - collect[0]["end"]
            else:
                critical = {"chains": [[resources["root_job_id"]]], "semantics": "measured original end-to-end driver envelope; broad original subparts remain sampled"}
            bounds = (min(job["start"] for job in jobs), max(job["end"] for job in jobs))
            local_stages = []
            for job in jobs:
                envelope = job["stream"]["envelope"]
                local_stages.append({"job_id": job["job_id"], "role": job["role"], "stage": job["stage"],
                    "submitted": job["submitted"], "start": job["start"], "end": job["end"],
                    "chromosome": job["descriptor"]["chromosome"], "batch": job["descriptor"]["batch"],
                    "host": job["stream"]["host"], "boot_id": job["stream"]["boot_id"], "child_envelope": envelope,
                    "dependencies": job["dependencies"], "queue_seconds": job["queue_seconds"],
                    "allocated_core_hours": job["allocated_core_hours"], "requested_core_hours": job["requested_core_hours"],
                    "allocation_minus_child_envelope_seconds_estimate": None if envelope is None else
                        job["occupancy_seconds"] - envelope["duration_upper_seconds"],
                    "envelope_overhead_semantics": "duration subtraction estimate only: admission/setup/teardown and scheduler timestamp rounding included"})
            arm_results.append({"arm": arm_key[0], "repeat": arm_key[1], "jobs": local_stages,
                "scheduler_interval_union": union_intervals([(job["start"], job["end"]) for job in jobs], *bounds),
                "requested_core_hours": sum(job["requested_core_hours"] for job in jobs),
                "allocated_core_hours": sum(job["allocated_core_hours"] for job in jobs),
                "scheduler_whole_job_cpu_seconds": sum(job["cpu_seconds"] for job in jobs),
                "same_host_memory_estimates": same_host_memory(observations), "critical_path": critical,
                "global_simultaneous_peak_memory_bytes": None,
                "cross_host_parallel_wall_seconds": None,
                "cross_host_clock_uncertainty": "no measured inter-host skew bound; synchronized memory/parallel wall unknown",
                "io_whole_arm_bytes": None})
            all_observations.extend(observations)
        except (OSError, ValueError, KeyError, TypeError) as error:
            problem("arm_join_error:" + label + ":" + str(error))
    required_timed_ids = {str(job["job_id"]) for arm in arms for job in arm.get("jobs", [])}
    if observed_jobs != required_timed_ids or len(arm_results) != 6:
        problem("incomplete_remote_allocation_coverage")
    if len(sampling_settings) != 1:
        problem("unequal_or_missing_sampling_settings")
    process_owners = {}
    for observation in all_observations:
        for row in observation["io_raw_last_seen_by_identity"]:
            identity = tuple(row["identity"])
            if identity in process_owners and process_owners[identity] != observation["job_id"]:
                problem("same_host_boot_pid_start_identity_observed_by_multiple_jobs")
            process_owners[identity] = observation["job_id"]
    if len(arm_results) == 6:
        starts = {f"{row['arm']}{row['repeat']}": min(job["start"] for job in row["jobs"]) for row in arm_results}
        if sorted(starts, key=starts.get) != [f"{arm}{repeat}" for arm, repeat in ORDER]:
            problem("wrong_actual_six_arm_order")
        for left in arm_results:
            for right in arm_results:
                if (left["arm"], left["repeat"]) >= (right["arm"], right["repeat"]):
                    continue
                left_bounds = (min(job["start"] for job in left["jobs"]), max(scheduler_by_id[job["job_id"]]["end"] for job in left["jobs"]))
                right_bounds = (min(job["start"] for job in right["jobs"]), max(scheduler_by_id[job["job_id"]]["end"] for job in right["jobs"]))
                if max(left_bounds[0], right_bounds[0]) < min(left_bounds[1], right_bounds[1]):
                    problem("timed_arms_overlap")
    accepted = {}
    # These explicit parent-owned compute receipts are optional inputs but
    # mandatory completion gates. No fixture/test result implies science pass.
    for kind in ("full_suite", "remote_integration", "independent_review"):
        accepted[kind] = False
        path = index.get("validation_evidence", {}).get(kind)
        if path:
            try:
                receipt = read_json(named_path(path, observations_index))
                accepted[kind] = (receipt.get("status") == "PASS" and receipt.get("evidence_kind") == "actual" and
                    receipt.get("experiment_sha256") == sha and receipt.get("execution_hashes") == manifest.get("execution_hashes"))
            except (OSError, ValueError, KeyError, TypeError):
                pass
    matrix = dict(accepted, full_science=science["prior_instrumented_science_valid"],
        controlled_three_pairs=science["controlled_all_three_pairs_valid"], cluster_three_pairs=science["cluster_all_three_pairs_valid"],
        every_allocation_observed=not issues, global20=bool(timeline is not None and scheduler_join_valid),
        stage_dag_and_envelopes=len(arm_results) == 6 and all(row["critical_path"] is not None for row in arm_results))
    return {"schema_version": 2, "mode": "cluster", "experiment_sha256": sha,
        "frozen_base_report": str(Path(base_report).resolve()), "frozen_base_report_sha256": digest(base_report),
        "frozen_controlled_report": str(controlled_path), "frozen_controlled_report_sha256": digest(controlled_path),
        "reporter_source_sha256": digest(__file__), "science_gate": science, "acceptance_matrix": matrix,
        "sampled_resource_coverage_valid": not issues, "coverage_issues": issues,
        "task7_complete": all(matrix.values()), "arms": arm_results,
        "scheduler_jobs": list(scheduler_by_id.values()), "global20_timeline": timeline,
        "observation_records": all_observations,
        "io_semantics": "raw non-additive per-identity IO; complete science bytes unknown does not alone fail sampled coverage",
        "CPU_semantics": "scheduler whole job CPU includes observers; never add observer or sampled CPU to scheduler totals",
        "full_report_read_policy": {"max_bytes": base_report_max_bytes, "small_sidecar_max_bytes": MAX_LINE,
            "memory": "stdlib JSON retains full scientific gate/diagnostics; reserve several times named file size on compute"}}


def main(argv=None):
    import sys
    argv = list(sys.argv[1:] if argv is None else argv)
    cluster_mode = bool(argv and argv[0] == "cluster")
    if cluster_mode:
        argv = argv[1:]
    parser = argparse.ArgumentParser(description=__doc__)
    flags = ["experiment", "base-report", "observations", "scheduler-records", "output"]
    if not cluster_mode:
        flags.append("timings")
    for flag in flags:
        parser.add_argument("--" + flag, required=True, type=Path)
    parser.add_argument("--base-report-max-bytes", type=int, default=BASE_REPORT_MAX_BYTES)
    args = parser.parse_args(argv)
    if platform.node().lower().startswith(("cli-", "login")):
        raise ValueError("report aggregation requires a reviewed compute allocation")
    report = build_cluster_report(args.experiment, args.base_report, args.observations, args.scheduler_records,
        args.base_report_max_bytes) if cluster_mode else build_report(args.experiment, args.base_report,
        args.observations, args.scheduler_records, args.timings, args.base_report_max_bytes)
    with open_new_output(args.output) as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
        handle.write("\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
