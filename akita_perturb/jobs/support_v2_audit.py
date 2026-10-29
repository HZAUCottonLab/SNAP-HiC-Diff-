"""Acceptance of the fixed support_v2 benchmark; run only on a compute node.

This validates existing outputs and never changes cohort, truth or detectors.
The final receipt covers numerical/file acceptance; visual inspection is separate.
"""
import argparse
from datetime import datetime, timezone
import hashlib
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "akita_perturb/scripts"))
sys.path.insert(0, str(REPO / "scripts"))
from evaluate import DETECTORS, KNN_SCORE_COLUMNS, SCORED_CLASSES, truth_index
from prepare_meltron_intervals import SCALE_COLUMNS, benjamini_hochberg
from window_scale_config import build_window_scales

ROOT = REPO / "akita_perturb/results/support_v2"
REPORTS = ROOT / "reports"
SCALES = ("w25", "w50", "w75", "w100", "w125")
EXPECTED = {"ctcf_delete": 26, "ctcf_insert": 300, "random_delete": 300,
            "identity": 300, "random_insert": 300}
TABLES = ("table1_class_scale.csv", "table2_effect_auroc.csv", "table3_calibration.csv",
          "table4_null_fpr.csv", "candidate_union_scores.csv", "candidate_union_null_fpr.csv")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def inside(path):
    path = Path(path)
    path = path if path.is_absolute() else REPO / path
    assert path.resolve().is_relative_to(ROOT.resolve()), f"outside support_v2: {path}"
    return path


def read(path):
    return json.loads(inside(path).read_text())


def save(name, values):
    values = dict(timestamp=datetime.now(timezone.utc).isoformat(), status="passed", **values)
    (REPORTS / name).write_text(json.dumps(values, indent=2, allow_nan=False) + "\n")
    print(json.dumps(values, indent=2, allow_nan=False), flush=True)


def preflight():
    index = pd.read_csv(ROOT / "index.tsv", sep="\t")
    assert len(index) == 2452 and index.locus_id.nunique() == 300
    assert not index.sample_id.duplicated().any()
    assert index.groupby(["locus_id", "perturbation"]).arm.apply(sorted).map(
        lambda arms: arms == ["ctrl", "pert"]).all()
    ctrl = index[index.arm.eq("ctrl")]
    assert ctrl.groupby("perturbation").size().to_dict() == EXPECTED
    for uri in index.cool_uri:
        assert inside(uri).is_file(), uri
    recovery = read(ROOT / "recovery_receipt.json")
    recovery_hash = sha(ROOT / "recovery_receipt.json")
    assert recovery["status"] == "recovered" and not recovery["minimal_fresh_inference_sample_ids"]
    assert Path(recovery["destination"]).resolve() == ROOT.resolve()
    assert recovery["n_samples"] == 2452 and recovery["n_comparisons"] == 1226
    assert recovery["generated_index_sha256"] == sha(ROOT / "index.tsv")
    config = yaml.safe_load((ROOT / "config/bench.yaml").read_text())
    assert inside(config["outdir"]).resolve() == (ROOT / "runs").resolve()
    assert inside(config["manifest"]).resolve() == (ROOT / "manifest_bench.tsv").resolve()
    assert inside(config["window_compare"]["pairs_file"]).is_file()
    settings = build_window_scales(config)
    assert set(settings) == set(SCALES) and config["resolution"] == 4096
    for scale, value in settings.items():
        assert inside(value["background_file"]).resolve() == (
            ROOT / f"results/background/background_{scale}.tsv").resolve()
    counts = read(REPORTS / "counts_geometry_audit.json")
    assert counts["status"] == "passed" and counts["n_files"] == counts["n_valid"] == 2452
    assert counts["identity_pairs"] == 300 and not counts["identity_failures"]
    assert counts["unsupported_nonzero_counts"] == 0 and counts["source_hashes_unchanged"]
    assert counts["recovery_receipt_sha256"] == recovery_hash
    assert set(counts["sample_matrix_hashes"]) == set(index.sample_id)
    fidelity = read(REPORTS / "roundtrip_acceptance.json")
    assert fidelity["original_raw_pearson_gate_pass"] and fidelity["absolute"]["pearson"] >= .85
    assert fidelity["absolute"]["pass"] and fidelity["pair"]["pass"]
    for record in fidelity["original_pilot"]["sources"]:
        assert sha(inside(record["reference"])) == record["reference_sha256"]
    truth = read(REPORTS / "truth_audit.json")
    assert truth["status"] == "passed" and truth["source_recovery_sha256"] == recovery_hash
    assert truth["n_files"] == 626 and truth["n_files_by_class"] == {
        cls: EXPECTED[cls] for cls in SCORED_CLASSES}
    expected_truth = {(r.locus_id, r.perturbation) for r in ctrl.itertuples()
                      if r.perturbation in SCORED_CLASSES}
    truth_paths = truth_index(str(ROOT / "truth"))
    assert set(truth_paths) == expected_truth
    assert {(r["locus_id"], r["perturbation"]) for r in truth["files"]} == expected_truth
    for record in truth["files"]:
        assert sha(inside(truth_paths[(record["locus_id"], record["perturbation"])])) == record["sha256"]
    # Never substitute pilot20_metrics_audit.json for this full-cohort receipt.
    metrics = read(REPORTS / "metrics_audit.json")
    assert metrics["status"] == "passed" and metrics["scope"] == "full300"
    assert (metrics["loci"], metrics["samples"], metrics["comparisons"],
            metrics["original_count_hashes_verified"]) == (300, 2452, 1226, 2452)
    windows = {}
    for scale, value in settings.items():
        size, step = value["window_size_bp"], value["step_size_bp"]
        windows[scale] = [("chr1", start, min(start + size, 1048576))
                          for start in range(0, 1048576, step)
                          if (min(start + size, 1048576) - start) // 4096 >= (size // 4096) // 2]
        stat = metrics["scales"][scale]
        n = len(windows[scale])
        assert stat["files"] == 1226 and stat["rows"] == 1226 * n
        assert stat["windows_per_locus"] == n and stat["identity_rows"] == 300 * n
        assert stat["identity_nonfinite"] == 0
    return ctrl, windows, recovery_hash


def exact_interval_rows(observed, expected, columns, name):
    """Require one row per expected ID and its exact identity/coordinates."""
    assert set(columns) <= set(observed), f"{name}: missing identity columns"
    assert not observed[columns].isna().any().any(), f"{name}: missing identity values"
    assert not observed.ID.duplicated().any(), f"{name}: duplicate IDs"
    assert set(observed.ID) == set(expected.ID), f"{name}: incomplete/extra IDs"
    if len(expected):
        pd.testing.assert_frame_equal(
            observed[columns].sort_values("ID").reset_index(drop=True),
            expected[columns].sort_values("ID").reset_index(drop=True),
            check_dtype=False, check_exact=True, obj=str(name))


def meltron_coverage(knn, prefix, settings, min_significant):
    """Mirror production eligibility and account for every supplied interval.

    Existing FDR columns take precedence, just as in the production preparer.
    No score threshold is applied: complete NA-score rows are valid evidence.
    """
    frame = knn.copy()
    for column in SCALE_COLUMNS:
        assert frame[column].eq(settings[column]).all(), (prefix, column)
    assert not frame[["chrom", "window_id"]].duplicated().any(), prefix
    pvalues = [c for c in frame if "_empirical_pvalue" in c]
    for column in pvalues:
        fdr = column.replace("_pvalue", "_FDR")
        if fdr not in frame:
            frame[fdr] = benjamini_hochberg(frame[column].values)
    fdrs = [c.replace("_pvalue", "_FDR") for c in pvalues]
    frame["n_significant"] = (frame[fdrs] < .05).sum(axis=1)
    expected = frame[frame.n_significant.ge(min_significant)].copy()
    expected["ID"] = ("r" + expected.resolution_bp.astype(str)
                      + "_w" + expected.window_bins.astype(str)
                      + "_" + expected.chrom.astype(str) + "_" + expected.window_id.astype(str))
    assert not expected.ID.isna().any() and not expected.ID.duplicated().any(), prefix
    # The preparer preserves canonical coordinates when they already exist.
    canonical = {"start", "end"} <= set(expected)
    expected["interval_start"] = expected["start" if canonical else "window_start"]
    expected["interval_end"] = expected["end" if canonical else "window_end"]
    source = [*SCALE_COLUMNS, "window_start", "window_end", "window_id"]
    map_columns = ["ID", "chrom", "interval_start", "interval_end", *source, "n_significant"]
    interval_map = pd.read_csv(f"{prefix}_interval_map.tsv", sep="\t")
    exact_interval_rows(interval_map, expected, map_columns, f"{prefix}: interval_map")
    inputs = expected[["chrom", "interval_start", "interval_end", "ID"]].rename(
        columns={"interval_start": "start", "interval_end": "end"})
    intervals = pd.read_csv(f"{prefix}_intervals.tsv", sep="\t")
    assert list(intervals) == ["chrom", "start", "end", "ID"], prefix
    exact_interval_rows(intervals, inputs, list(inputs), f"{prefix}: intervals")
    # Meltron.R:91-92 floors start, and floors end then adds one resolution bin.
    vendor = inputs.copy()
    resolution = settings["resolution_bp"]
    vendor["start"] = vendor.start // resolution * resolution
    vendor["end"] = vendor.end // resolution * resolution + resolution
    totals = dict(eligible=len(expected), interval_map=len(interval_map), intervals=len(intervals))
    for direction in ("decondensation", "condensation"):
        result = pd.read_csv(f"{prefix}_{direction}.tsv", sep="\t")
        exact_interval_rows(result, vendor, list(vendor), f"{prefix}: {direction}")
        totals[direction] = len(result)
    merged_expected = vendor.merge(expected[["ID", *source, "n_significant"]],
                                   on="ID", validate="one_to_one").rename(
                                       columns={"n_significant": "n_significant_metrics"})
    merged = pd.read_csv(f"{prefix}_meltron_merged.tsv", sep="\t")
    exact_interval_rows(merged, merged_expected, list(merged_expected), f"{prefix}: merged")
    totals["merged"] = len(merged)
    return totals


def downstream(ctrl, windows, recovery_hash):
    config = yaml.safe_load((ROOT / "config/bench.yaml").read_text())
    settings = build_window_scales(config)
    coverage = {scale: dict.fromkeys(("eligible", "interval_map", "intervals",
                "decondensation", "condensation", "merged"), 0) for scale in SCALES}
    totals = {scale: {metric: dict(n_windows=0, n_p_lt_005=0, minimum=1.0)
                      for metric in KNN_SCORE_COLUMNS} for scale in SCALES}
    eligible = ctrl[ctrl.perturbation.ne("random_insert")]
    keys = ["chrom", "window_start", "window_end"]
    for row in eligible.itertuples():
        comparison = f"{row.locus_id}__{row.perturbation}__ctrl_vs_pert"
        for scale in SCALES:
            directory = ROOT / "runs/window_scales/r4096" / scale
            path = inside(directory / "knn_empirical_pvalue" / comparison / f"{comparison}_knn_enriched.tsv")
            frame = pd.read_csv(path, sep="\t")
            assert not frame.duplicated(keys).any(), path
            assert list(frame.sort_values("window_start")[keys].itertuples(index=False, name=None)) == windows[scale], path
            # Same strict coordinates as evaluator, including identity controls.
            source = pd.read_csv(directory / "window_compare" / comparison / f"{comparison}_window_pair_metrics.tsv", sep="\t")
            joined = frame[keys].merge(source[keys], on=keys, how="outer", validate="one_to_one", indicator=True)
            assert joined._merge.eq("both").all(), path
            for metric in KNN_SCORE_COLUMNS:
                p = pd.to_numeric(frame[f"{metric}_empirical_pvalue"], errors="raise").to_numpy(dtype=float)
                assert np.isfinite(p).all() and ((p >= 0) & (p <= 1)).all(), (path, metric)
                if row.perturbation == "identity":
                    stat = totals[scale][metric]
                    stat["n_windows"] += len(p)
                    stat["n_p_lt_005"] += int((p < .05).sum())
                    stat["minimum"] = min(stat["minimum"], float(p.min()))
            prefix = inside(directory / "meltron" / comparison / comparison)
            observed = meltron_coverage(frame, prefix, settings[scale], config["meltron"]["min_significant"])
            for key, value in observed.items():
                coverage[scale][key] += value
        union = inside(ROOT / "runs/multiscale/r4096" / comparison / "candidate_union.tsv")
        assert {"chrom", "region_start", "region_end"} <= set(pd.read_csv(union, sep="\t")), union
    for scale in SCALES:
        for stat in totals[scale].values():
            stat["rate_p_lt_005"] = stat["n_p_lt_005"] / stat["n_windows"]
    save("downstream_audit.json", dict(source_recovery_sha256=recovery_hash, scope="full300",
         knn_files=4630, meltron_files=4630, candidate_unions=926,
         meltron_interval_coverage={key: sum(row[key] for row in coverage.values())
                                    for key in next(iter(coverage.values()))},
         meltron_interval_coverage_by_scale=coverage,
         all_five_knn_metrics_finite_in_0_1_and_complete_coordinates=True,
         identity_knn_observations=totals))


def cells(frame, columns, expected):
    assert not frame.duplicated(columns).any(), columns
    assert set(frame[columns].itertuples(index=False, name=None)) == set(expected), columns


def auroc_coverage(table, grouped):
    """Require complete denominators only where AUROC has both labels."""
    mandatory = ("MSE", "SSIM", "Spearman", "NCC")
    undefined = []
    for scale, cls in product(SCALES, SCORED_CLASSES):
        labelled = grouped.loc[(scale, cls, "MSE")]
        selected = table[table.scale.eq(scale) & table.perturbation.eq(cls)]
        if labelled.n_hits in (0, labelled.n_windows):
            assert selected[selected.metric.isin(mandatory)].empty, (scale, cls)
            undefined.append(dict(scale=scale, perturbation=cls,
                                  n_windows=int(labelled.n_windows), n_hits=int(labelled.n_hits),
                                  reason="no_positives" if labelled.n_hits == 0 else "no_negatives"))
            continue
        for metric in mandatory:
            rows = selected[selected.metric.eq(metric)]
            assert len(rows) and rows.n_pos.sum() == labelled.n_hits, (scale, cls, metric)
            assert rows.n_neg.eq(labelled.n_windows - labelled.n_hits).all(), (scale, cls, metric)
    return undefined


def scores(windows, recovery_hash):
    names = [spec["label"] for spec in DETECTORS]
    sizes = {scale: len(coords) for scale, coords in windows.items()}
    frames = [pd.read_csv(inside(ROOT / "scores" / name)) for name in TABLES]
    t1, t2, t3, t4, union, null = frames
    cells(t1, ["perturbation", "scale", "detector"], product(SCORED_CLASSES, SCALES, names))
    assert t1.status.eq("complete").all() and t1.n_loci.eq(t1.perturbation.map(EXPECTED)).all()
    assert t1.n_loci_expected.eq(t1.n_loci).all()
    for frame in (t1, union):
        for column in ("precision", "recall", "f1"):
            assert frame[column].dropna().between(0, 1).all(), column
    assert t3.status.eq("scored").all()
    assert not t3.duplicated(["scale", "perturbation", "metric", "bin_lo", "bin_hi"]).any()
    assert t3.n_windows.gt(0).all() and t3.n_hits.between(0, t3.n_windows).all()
    assert np.allclose(t3.observed_hit_rate, t3.n_hits / t3.n_windows)
    grouped = t3.groupby(["scale", "perturbation", "metric"])[["n_windows", "n_hits"]].sum()
    assert set(grouped.index) == set(product(SCALES, SCORED_CLASSES, KNN_SCORE_COLUMNS))
    for (scale, cls, metric), row in grouped.iterrows():
        assert row.n_windows == EXPECTED[cls] * sizes[scale]
    assert not t2.duplicated(["scale", "perturbation", "effect_bin", "metric"]).any()
    assert t2.auroc.between(0, 1).all() and t2.n_unbinned.eq(0).all()
    undefined = auroc_coverage(t2, grouped)
    cells(t4, ["scale", "detector"], product(SCALES, names))
    assert t4.perturbation.eq("identity").all()
    assert t4.n_windows.eq(t4.scale.map(sizes) * 300).all()
    assert t4.n_flagged.between(0, t4.n_windows).all()
    assert np.allclose(t4.fpr, t4.n_flagged / t4.n_windows)
    cells(union, ["perturbation"], [(cls,) for cls in SCORED_CLASSES])
    assert union.status.eq("complete").all() and union.n_loci.eq(union.perturbation.map(EXPECTED)).all()
    assert union.n_loci_expected.eq(union.n_loci).all()
    assert len(null) == 1 and null.iloc[0].perturbation == "identity"
    row = null.iloc[0]
    assert row.n_loci == row.n_loci_expected == 300 and row.status == "complete" and row.fpr_unit == "locus"
    assert 0 <= row.n_loci_flagged <= 300 and np.isclose(row.fpr, row.n_loci_flagged / 300)
    return dict(source_recovery_sha256=recovery_hash, scope="full300", expected_loci=EXPECTED,
                windows_per_locus=sizes, table_rows=dict(zip(TABLES, map(len, frames))),
                undefined_auroc_coverage=undefined,
                identity_detector_observations=json.loads(t4.to_json(orient="records")),
                identity_union_observations=json.loads(null.to_json(orient="records")),
                raw_pearson_gate_minimum=.85)


def figure_acceptance():
    """Bind the exact score snapshots to the four expected rendered artifacts."""
    manifest = read(ROOT / "scores/figures/plot_manifest.json")
    assert set(manifest["inputs"]) == set(TABLES[:3]), "unexpected plot inputs"
    for name in TABLES[:3]:
        item = manifest["inputs"][name]
        path = inside(item["path"])
        assert path.resolve() == (ROOT / "scores" / name).resolve(), f"wrong score input path: {name}"
        assert item.get("sha256") == sha(path), f"score input digest mismatch: {name}"
    hashes = {}
    for kind, stem in (("effect_auroc", "effect_auroc_MSE"),
                       ("knn_enrichment", "knn_MSE_enrichment")):
        item = manifest[kind]
        assert item["status"] == "rendered" and len(item["figures"]) == 2, kind
        expected = {(ROOT / "scores/figures" / f"{stem}.{ext}").resolve()
                    for ext in ("png", "pdf")}
        assert {inside(p).resolve() for p in item["figures"]} == expected, f"wrong figure paths: {kind}"
        assert set(item.get("figure_sha256", {})) == set(item["figures"]), f"missing figure digests: {kind}"
        for name in item["figures"]:
            path = inside(name)
            assert path.is_file() and path.stat().st_size > 0, path
            digest = sha(path)
            assert item["figure_sha256"][name] == digest, f"figure digest mismatch: {name}"
            hashes[str(path.resolve().relative_to(ROOT.resolve()))] = digest
    return hashes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("preflight", "downstream", "scores", "final"))
    args = parser.parse_args()
    ctrl, windows, recovery_hash = preflight()
    if args.stage == "preflight":
        print("[ok] support_v2 full300 count/fidelity/truth/metrics preconditions")
    elif args.stage == "downstream":
        downstream(ctrl, windows, recovery_hash)
    else:
        audit = scores(windows, recovery_hash)
        if args.stage == "final":
            downstream_receipt = read(REPORTS / "downstream_audit.json")
            assert downstream_receipt["status"] == "passed" and downstream_receipt["source_recovery_sha256"] == recovery_hash
            assert downstream_receipt["scope"] == "full300"
            coverage = downstream_receipt["meltron_interval_coverage"]
            assert set(coverage) == {"eligible", "interval_map", "intervals", "decondensation", "condensation", "merged"}
            assert all(value == coverage["eligible"] for value in coverage.values())
            figure_hashes = figure_acceptance()
            paths = [ROOT / "recovery_receipt.json", ROOT / "index.tsv", ROOT / "config/bench.yaml",
                     ROOT / "config/bench_pairs.yaml", ROOT / "manifest_bench.tsv"]
            paths += [REPORTS / name for name in ("counts_geometry_audit.json", "roundtrip_acceptance.json",
                      "truth_audit.json", "metrics_audit.json", "downstream_audit.json")]
            paths += [ROOT / "scores" / name for name in TABLES]
            paths += [ROOT / "scores/figures/plot_manifest.json"]
            audit.update(input_output_sha256={**{str(p.relative_to(ROOT)): sha(p) for p in paths}, **figure_hashes},
                         both_curves_exported_png_pdf=True, visual_review="pending_parent_inspection")
        save("final_score_audit.json" if args.stage == "final" else "score_tables_audit.json", audit)


if __name__ == "__main__":
    main()
