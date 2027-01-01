"""Adapter logic on hand-made tool output; the real programs run in test_smoke_cli.py."""
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

import cooler
import numpy as np
import pandas as pd
import pytest

import boundary_strength_state as strength
import ebmg_v32_caller as v32
from benchmark import schema
from benchmark.adapters import (
    base, chess_adapter, diffdomain_adapter, hicdifferentialtad_adapter, is_tracks, neutral_tads, snap_adapter,
    tadcompare_adapter,
)
from benchmark.runner import ToolFailure
from synthetic_maps import bin_table


def bed(*rows):
    return pd.DataFrame(rows, columns=["chrom", "start", "end"]).astype({"chrom": str, "start": int, "end": int})


# ── shared rules ─────────────────────────────────────────────────────────────

def test_change_class_needs_direction_and_border_state_to_agree():
    weak, strong, none = schema.WEAKENED, schema.STRENGTHENED, schema.UNRESOLVED
    result = base.change_class([weak, weak, strong, strong, none, weak], [1, 1, 0, 1, 1, 0], [0, 1, 1, 0, 0, 1])
    assert result.tolist() == ["lost_in_B", weak, "gained_in_B", strong, none, weak]


def test_positive_delta_insulation_is_weakened():
    assert base.sign_direction([0.1, -0.1, 0.0, np.nan]).tolist() == [
        "weakened_in_B", "strengthened_in_B", "unresolved", "unresolved"]


def test_union_keeps_nested_domains_and_their_source():
    a, b = bed(("chr1", 0, 100), ("chr1", 100, 200)), bed(("chr1", 0, 200), ("chr1", 0, 100))
    result = neutral_tads.union(a, b).set_index("domain_id")["domain_source"].to_dict()
    assert result == {"chr1:0-100": "both", "chr1:0-200": "B", "chr1:100-200": "A"}


def test_neutral_parameters_are_the_contract_unless_overridden():
    assert neutral_tads.settings() == {"minDepth": 60000, "maxDepth": 200000, "step": 20000,
                                       "correctForMultipleTesting": "fdr", "thresholdComparisons": 0.05, "delta": 0.01}
    assert neutral_tads.settings({"minDepth": 30000, "step": None})["minDepth"] == 30000
    with pytest.raises(ValueError, match="unknown"):
        neutral_tads.settings({"depth": 1})


# ── DiffDomain ───────────────────────────────────────────────────────────────

def test_diffdomain_parser_and_scores(tmp_path):
    path = tmp_path / "out.tsv"
    path.write_text("#dvsd\tTrue\n#--sep\t\"\t\"\n"
                    "chr1\t0\t400000\tchr1:0-400000\t30.1\t0.0\t20\n"
                    "chr1\t0\t800000\tchr1:0-800000\t0.5\t0.02\t40\n"
                    "chr1\t400000\t800000\tchr1:400000-800000\t\t\t20\n")
    union = neutral_tads.union(bed(("chr1", 0, 400000), ("chr1", 400000, 800000)), bed(("chr1", 0, 800000)))
    table = diffdomain_adapter.scored(diffdomain_adapter.parse(path), union)
    assert table["domain_id"].tolist() == ["chr1:0-400000", "chr1:0-800000"]  # no p-value: not evaluated
    assert table["qvalue"].tolist() == [0.0, 0.02]  # BH over the two evaluated domains
    assert np.isfinite(table["score"]).all() and table["score"].iloc[0] > 300
    assert table["called_default"].all()


def test_diffdomain_ties_at_p_zero_follow_the_statistic_not_the_chromosome():
    """Both p-values underflow to 0; chr2 has the larger Tracy-Widom statistic and must rank first."""
    union = neutral_tads.union(bed(("chr1", 0, 400000), ("chr2", 0, 400000), ("chr3", 0, 400000)), bed())
    raw = union[["chrom", "start", "end"]].assign(region="x", statistic=[20.0, 95.0, 1.0], pvalue=[0.0, 0.0, 0.1], n_bins=20)
    table = diffdomain_adapter.scored(raw, union)
    assert table["score"].iloc[0] == table["score"].iloc[1]
    cell = dict(tool="DiffDomain", tool_version="1", comparison="c", split="null", track="unified_20kb")
    domains = schema.domain_table(table, **cell).sort_values("rank")
    assert domains["chrom"].tolist() == ["chr2", "chr1", "chr3"]
    sizes = dict.fromkeys(["chr1", "chr2", "chr3"], 1_000_000)
    borders = schema.boundary_table(schema.domain_endpoints(table), sizes, **cell).sort_values("rank")
    assert borders["chrom"].tolist() == ["chr2", "chr2", "chr1", "chr1", "chr3", "chr3"]


# ── direction of a domain ────────────────────────────────────────────────────

def test_domain_direction_is_the_change_of_its_contrast(prepared, tmp_path, monkeypatch):
    """B lost the border at 1.6 Mb; 1.2 and 2.1 Mb are unchanged, so their delta IS is only noise."""
    context = base.Context(prepared / "A.mcool", prepared / "B.mcool", "c", "null", tmp_path / "out")
    monkeypatch.setattr(base, "common_direction", lambda context, chroms, points: (
        [schema.WEAKENED if point == 1_600_000 else schema.STRENGTHENED for point in points], 0.0))
    a = bed(("chr1", 1_200_000, 1_600_000), ("chr1", 1_600_000, 2_100_000))
    b = bed(("chr1", 1_200_000, 2_100_000))
    tads = {"A": a, "B": b, "union": neutral_tads.union(a, b)}
    domains = tads["union"].assign(score=1.0, pvalue=0.01, qvalue=0.01, called_default=True,
                                   information_resolution=20000)
    result = neutral_tads.domain_result(context, tads, domains, "1", {})
    direction = result.domains.set_index("domain_id")["direction"]
    # One lost and one noisy border: the endpoints disagree, but the domain clearly lost contrast.
    assert direction["chr1:1200000-1600000"] == direction["chr1:1600000-2100000"] == schema.WEAKENED
    # The merged interval became one domain in B, so its own contrast rose.
    assert direction["chr1:1200000-2100000"] == schema.STRENGTHENED
    # Border calls stay at the endpoints with the direction of each endpoint; 1.6 Mb is not added to the merged domain.
    borders = result.boundaries["unified_20kb"]
    merged = borders[borders["parent_id"].eq("chr1:1200000-2100000")]
    assert sorted(merged["point_bp"]) == [1_200_000, 2_100_000]
    assert borders.loc[borders["point_bp"].eq(1_600_000), "direction"].eq(schema.WEAKENED).all()
    assert merged["direction"].eq(schema.STRENGTHENED).all()


# ── hicDifferentialTAD ───────────────────────────────────────────────────────

def test_hicdifferentialtad_rejected_rows_are_the_differential_ones(tmp_path):
    row = "chr1\t{}\t{}\tID\t-1\t.\t{}\t{}\t{}\t{}\t{}\t{}\n"
    (tmp_path / "x_rejected.diff_tad").write_text(
        "# H0 rejected\n" + row.format(0, 100, "nan", 0.0, 0.3, "nan", 60.0, 1.0364334))
    (tmp_path / "x_accepted.diff_tad").write_text(
        "# H0 accepted\n" + row.format(100, 200, 0.5, "nan", 0.9, 0.6744898, "nan", 0.1256613))
    table = hicdifferentialtad_adapter.scored(hicdifferentialtad_adapter.parse(tmp_path / "x"))
    assert table["called_default"].tolist() == [True, False]
    # W = 60 has p = 0 as a double; log p from W keeps it finite and exact
    assert table["score"].iloc[0] == pytest.approx(783.3, abs=0.5)
    assert table["score"].iloc[1] == 0 and table["pvalue"].iloc[1] == 1  # 3 * 0.5 is capped at 1


# ── TADCompare ───────────────────────────────────────────────────────────────

def test_tadcompare_sign_class_and_threshold():
    scores = pd.DataFrame({
        "chrom": "chr1", "Boundary": [100000, 200000, 300000, 400000, 500000],
        "TAD_Score1": [5.0, 0.1, 3.0, 0.2, 4.0], "TAD_Score2": [0.3, 5.0, 2.0, 0.1, 4.0],
        "Gap_Score": [6.0, -6.0, 1.0, 9.0, np.nan]})
    calls = tadcompare_adapter.classify(scores)
    assert calls["point_bp"].tolist() == [100000, 200000, 300000]  # no boundary at 400 kb, no score at 500 kb
    assert calls["change_class"].tolist() == ["lost_in_B", "gained_in_B", "weakened_in_B"]
    assert calls["called_default"].tolist() == [True, True, False]


# ── CHESS ────────────────────────────────────────────────────────────────────

def test_chess_thresholds_come_from_the_reference_comparison():
    windows = pd.DataFrame({"chrom": "chr1", "start": np.arange(4) * 100, "end": np.arange(4) * 100 + 100,
                            "ID": range(4), "point_bp": np.arange(4) * 100 + 50})
    output = pd.DataFrame({"ID": range(4), "SN": [9, 9, 1, np.nan], "ssim": [0.1, 0.8, 0.1, np.nan]})
    reference = pd.DataFrame({"ID": range(101), "SN": np.linspace(0, 5, 101), "ssim": np.linspace(0.3, 1, 101)})
    table, calls, limits = chess_adapter.scored(output, windows, {"null": reference})
    assert limits == pytest.approx({"sn_min": 4.5, "ssim_max": 0.37})
    assert len(table) == 3 and calls["ID"].tolist() == [0, 1]
    assert calls["called_default"].tolist() == [True, False] and calls["score"].tolist() == [0.9, pytest.approx(0.2)]
    with pytest.raises(ToolFailure, match="no comparable window"):
        chess_adapter.scored(output.iloc[3:], windows, {"null": reference})


def test_chess_never_takes_thresholds_from_itself():
    output = pd.DataFrame({"ID": range(3), "SN": [1.0, 2.0, np.nan], "ssim": [0.1, 0.8, np.nan]})
    with pytest.raises(ToolFailure, match="external null pairs"):
        chess_adapter.thresholds(output, {})
    with pytest.raises(ToolFailure, match="this comparison itself"):
        chess_adapter.thresholds(output, {"own": output.copy()})
    with pytest.raises(ToolFailure, match="no comparable window"):
        chess_adapter.thresholds(output, {"empty": output.iloc[2:]})


def test_chess_thresholds_are_the_median_over_null_pairs():
    output = pd.DataFrame({"ID": [0], "SN": [1.0], "ssim": [0.5]})
    pairs = {str(k): pd.DataFrame({"ID": [0, 1], "SN": [k, k], "ssim": [k / 10, k / 10]}) for k in (1.0, 2.0, 9.0)}
    assert chess_adapter.thresholds(output, pairs) == pytest.approx((2.0, 0.2))


# ── SNAP-HiC-Diff ────────────────────────────────────────────────────────────

def loci(**changes):
    rows = pd.DataFrame({
        "comparison": "c", "region_id": 1, "chrom": "chr1", "summit": [400000, 800000, np.nan, 1200000, 1600000, 2000000],
        "is_change_type": ["mixed", "pulse", "broad_shift", "pulse", "pulse", "pulse"],
        "confidence_tier": ["primary"] * 5 + ["preliminary"], "bs_a": [0.5, 0.02, np.nan, 0.01, np.nan, 0.5],
        "bs_b": [0.01, 0.4, np.nan, 0.05, np.nan, 0.1], "delta_bs": [-0.49, 0.38, np.nan, 0.04, np.nan, -0.4],
        "direction_evaluable": [True, True, False, True, False, True],
        "boundary_state": ["lost_in_B", "gained_in_B", "not_at_boundary", "not_at_boundary", "not_at_boundary",
                           "weakened_in_B"]})
    return rows.assign(**changes)


def test_snap_filter_accounts_for_every_locus():
    calls, counts = snap_adapter.select(loci(), 0.1, 0.05)
    assert calls["direction"].tolist() == ["weakened_in_B", "strengthened_in_B"]
    assert calls["score"].tolist() == [0.49, 0.38] and calls["point_bp"].tolist() == [402000, 802000]
    assert counts == {"loci": 6, "not_primary": 1, "broad_shift": 1, "not_evaluable": 1, "not_at_boundary": 1, "calls": 2}


def test_snap_weak_change_at_a_boundary_is_kept():
    """drop_lowest_delta_is_percent = 0: a boundary with a small change stays, ranked low and unresolved."""
    table = loci().iloc[:1].assign(bs_a=0.5, bs_b=0.51, delta_bs=0.01, boundary_state="boundary_in_both")
    calls, _ = snap_adapter.select(table, 0.1, 0.05)
    assert calls[["change_class", "direction"]].values.tolist() == [["boundary_in_both", "unresolved"]]


def test_snap_rejects_tables_of_the_old_classifier():
    with pytest.raises(ValueError, match="missing"):
        snap_adapter.select(loci().drop(columns="delta_bs"), 0.1, 0.05)
    with pytest.raises(ValueError, match="classifier v2"):
        snap_adapter.select(loci(boundary_state="weakened_in_B"), 0.1, 0.05)


def v3_loci(**changes):
    """Two boundary calls whose order differs between |delta_bs|, the 1D score and the gated score."""
    table = loci().assign(is_change_type=["ebmg_peak", "ebmg_peak", "broad_shift", "ebmg_peak", "ebmg_peak", "ebmg_peak"],
                          z_1d=[4.0, 6.0, np.nan, 2.0, 2.0, 9.0], psi_m=[1.0, 0.25, np.nan, 0.5, 0.5, 1.0],
                          w_gap=1.0, summit_subbin_bp=[402000, 802000, np.nan, 1202000, 1602000, 2002000])
    return table.assign(locus_score=table["psi_m"] * table["z_1d"]).assign(**changes)


def test_v3_main_track_and_ablation_rank_the_same_loci_differently():
    main, counts = snap_adapter.select(v3_loci(), 0.1, 0.05)
    ablation, same = snap_adapter.select(v3_loci(), 0.1, 0.05, "z_1d")
    assert main["score"].tolist() == [4.0, 1.5] and ablation["score"].tolist() == [4.0, 6.0]
    assert counts == same and counts["calls"] == 2
    for column in ("point_bp", "direction", "change_class", "delta_bs"):
        assert main[column].tolist() == ablation[column].tolist()
    assert main["delta_bs"].tolist() == [-0.49, 0.38]  # kept for the sensitivity ranking


def test_the_caller_version_follows_from_the_columns():
    assert snap_adapter.caller_of(loci()) == "v2_region_percentile"
    assert snap_adapter.caller_of(v3_loci()) == "v3_ebmg_gls"
    with pytest.raises(ValueError, match="some columns of caller v3"):
        snap_adapter.caller_of(v3_loci().drop(columns="psi_m"))
    with pytest.raises(ValueError, match="no 1D score"):
        snap_adapter.select(loci(), 0.1, 0.05, "z_1d")


@pytest.mark.parametrize("changes, message", [
    ({"locus_score": 1.0}, "psi_m"), ({"psi_m": 0.0, "locus_score": 0.0}, "psi_m"),
    ({"z_1d": np.nan, "locus_score": np.nan}, "z_1d"), ({"z_1d": 0.0, "locus_score": 0.0}, "z_1d"),
])
def test_v3_scores_that_cannot_come_from_the_caller_are_refused(changes, message):
    with pytest.raises(ValueError, match=message):
        snap_adapter.select(v3_loci(**changes), 0.1, 0.05)


RECORD = {"caller_mode": "v3_ebmg_gls", "gate_mode": "ebmg", "null_params_sha256": "0" * 64, "tuning_check": "pass", "masked_bp": {}}


@pytest.mark.parametrize("changes, message", [
    ({}, None), ({"caller_mode": "v2_region_percentile"}, "caller v3"), ({"outputs": {"x": "1"}}, "another table"),
    ({"tuning_check": "not checked"}, "--samples"), (None, "ebmg.json"),
])
def test_the_run_record_must_belong_to_the_table(tmp_path, changes, message):
    path = tmp_path / "c_is_change_loci.tsv"
    path.write_text("table")
    if changes is not None:
        own = {"/elsewhere/c_is_change_loci.tsv": hashlib.sha256(b"table").hexdigest()}
        path.with_suffix(".ebmg.json").write_text(json.dumps({**RECORD, "outputs": own, **changes}))
    if message is None:
        assert snap_adapter.read_run_record(path)["gate_mode"] == "ebmg"
        return
    with pytest.raises(ToolFailure) as error:
        snap_adapter.read_run_record(path)
    assert message in error.value.reason


def v31_loci(**changes):
    """The same two boundary calls from caller v3.1; only the second one is above the threshold."""
    table = v3_loci().drop(columns=["psi_m", "w_gap"])
    return table.assign(locus_score=table["z_1d"], near_valid_share=1.0, nearest_masked_bins=9, call_threshold=5.0,
                        called_default=[False, True, False, False, False, False]).assign(**changes)


def test_v31_keeps_every_candidate_and_marks_the_default_calls():
    calls, counts = snap_adapter.select(v31_loci(), 0.1, 0.05)
    assert snap_adapter.caller_of(v31_loci()) == "v3_1_1d" and counts["calls"] == 2
    assert calls["score"].tolist() == [4.0, 6.0] and calls["called_default"].tolist() == [False, True]
    assert calls["called_default"].dtype == bool
    for other in (loci(), v3_loci()):
        assert snap_adapter.select(other, 0.1, 0.05)[0]["called_default"].all()


@pytest.mark.parametrize("changes, message", [
    ({"locus_score": 1.0}, "equal"), ({"called_default": True}, "call_threshold"), ({"called_default": "maybe"}, "boolean"),
    ({"call_threshold": 4.0}, None), ({"call_threshold": [5.0, 5.5, 5, 5, 5, 5]}, "one threshold"), ({"psi_m": 1.0}, "psi_m"),
])
def test_v31_tables_that_cannot_come_from_the_caller_are_refused(changes, message):
    if message is None:                     # strictly above: a score on the threshold is not a default call
        assert snap_adapter.select(v31_loci(**changes), 0.1, 0.05)[0]["called_default"].tolist() == [False, True]
        return
    with pytest.raises(ValueError, match=message):
        snap_adapter.select(v31_loci(**changes), 0.1, 0.05)
    with pytest.raises(ValueError, match="no psi"):
        snap_adapter.select(v31_loci(), 0.1, 0.05, "z_1d")


def test_v31_units_are_the_bins_that_pass_the_gap_mask():
    tracks = [{"chr1": np.random.default_rng(k).normal(size=(300, 10))} for k in range(2)]
    gap = {"chr1": [[150 * 4000, 151 * 4000]]}
    masked = [snap_adapter.apply_mask(track, gap) for track in tracks]
    units, counts = snap_adapter.guarded_units(snap_adapter.masked_chromosomes(masked, gap), v32.Model())
    assert units["start"].tolist() == [x * 4000 for x in range(28, 272) if abs(x - 150) > 3]
    wide = is_tracks.evaluable_units(*[snap_adapter.apply_mask(track, gap) for track in tracks])
    assert counts["evaluable_4kb"] == len(wide) and counts["eligible_4kb"] == len(units) < len(wide)


def v31_context(tmp_path, **changes):
    """One v3.1 table with its record and insulation tables, as the runner hands them over."""
    n, rng = 300, np.random.default_rng(4)
    is_a = rng.normal(0, 0.02, size=(n, 10))
    is_b = is_a.copy()
    is_b[100] -= 0.8
    rows = []
    for name, values in (("a", is_a), ("b", is_b)):
        pd.DataFrame({"chrom": "chr1", "viewpoint": np.repeat(np.arange(n) * 4000, 10), "IS_distance": np.tile(is_tracks.distances(), n),
                      "IS": values.ravel()}).to_csv(tmp_path / f"{name}.tsv", sep="\t", index=False)
    state = strength.summit_state(is_a, is_b, 100, *snap_adapter.direction_settings())
    rows.append({"comparison": "c", "region_id": 0, "chrom": "chr1", "summit": 400000, "is_change_type": "ebmg_peak",
                 "confidence_tier": "primary", **state, "locus_score": 6.0, "z_1d": 6.0, "summit_subbin_bp": 402000,
                 "near_valid_share": 1.0, "nearest_masked_bins": 50, "call_threshold": 7.0, "called_default": False})
    path = tmp_path / "c_is_change_loci.tsv"
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    record = {**RECORD, "caller_mode": "v3_1_1d", "gate_mode": "1d_only", "outputs": {"x": hashlib.sha256(path.read_bytes()).hexdigest()}}
    path.with_suffix(".ebmg.json").write_text(json.dumps({**record, **changes}))
    return SimpleNamespace(chroms=["chr1"], chrom_sizes={"chr1": n * 4000}, parameters={
        "snap_loci": path, "snap_is_a": tmp_path / "a.tsv", "snap_is_b": tmp_path / "b.tsv", "snap_commit": "abc"})


def test_v31_result_reports_both_domains_and_has_no_ablation(tmp_path):
    result = snap_adapter.run(v31_context(tmp_path))
    own = result.parameters["v3_1_1d"]
    assert (own["candidates"], own["default_calls"]) == (1, 0)
    assert (own["units"]["evaluable_4kb"], own["units"]["eligible_4kb"]) == (250, 244)
    with pytest.raises(ToolFailure, match="no psi"):
        snap_adapter.run(v31_context(tmp_path), snap_adapter.ABLATION_TOOL)
    with pytest.raises(ToolFailure, match="v3.1"):
        snap_adapter.run(v31_context(tmp_path, caller_mode="v3_ebmg_gls"))
    with pytest.raises(ValueError, match="gap mask"):
        snap_adapter.run(v31_context(tmp_path, masked_bp={"chr1": [[412000, 416000]]}))


V32_TAU = {"tau_bs": 1.5, "tau_short": 1.0, "tau_medium": 1.2, "tau_long": 2.0}


def test_v32_tables_are_known_by_their_tau():
    assert snap_adapter.caller_of(v31_loci(**V32_TAU)) == "v3_2_adaptive"
    assert snap_adapter.select(v31_loci(**V32_TAU), 0.1, 0.05)[0]["called_default"].tolist() == [False, True]
    for changes, message in (({"tau_bs": 1.5}, "only some columns"), ({**V32_TAU, "tau_bs": 0.9}, "one value from 1"),
                             ({**V32_TAU, "tau_bs": [1, 1, 1, 1, 1, 2]}, "one value from 1"), ({**V32_TAU, "tau_long": 3.1}, "one value from 1")):
        with pytest.raises(ValueError, match=message):
            snap_adapter.caller_of(v31_loci(**changes))


def test_a_blocked_pair_is_a_failed_cell_and_not_zero_calls(tmp_path):
    """The caller leaves a record without a table; the cell must say qc_blocked, which the contract allows."""
    blocked = v31_context(tmp_path, caller_mode="v3_2_adaptive", status="qc_blocked", reasons=["tau_bs = 3.400, above 3.0"])
    Path(blocked.parameters["snap_loci"]).unlink()
    with pytest.raises(ToolFailure, match="tau_bs = 3.400") as failure:
        snap_adapter.run(blocked)
    assert (failure.value.outcome, failure.value.exit_code) == (base.BLOCKED, base.BLOCKED_EXIT) == (v32.BLOCKED, v32.BLOCKED_EXIT)
    record = dict.fromkeys(schema.OUTCOME_COLUMNS, "x") | {"outcome": "qc_blocked", "reason": "tau_bs = 3.400"}
    schema.record_outcome(tmp_path / "outcomes.tsv", record)
    with pytest.raises(ValueError, match="invalid outcome"):
        schema.record_outcome(tmp_path / "other.tsv", {**record, "outcome": "blocked"})


@pytest.mark.parametrize("outcomes, code", [
    (["success"], 0), (["success", "success"], 0), (["qc_blocked"], 4), (["success", "qc_blocked"], 4), (["qc_blocked", "qc_blocked"], 4),
    (["error"], 1), (["timeout"], 1), (["qc_blocked", "error"], 1), ([], 1)])
def test_the_exit_code_of_an_adapter_tells_a_block_from_a_failure(monkeypatch, outcomes, code):
    left = list(outcomes)
    monkeypatch.setattr(base, "run_cell", lambda adapter, context: left.pop(0))
    with pytest.raises(SystemExit) as stop:
        base.finish(SimpleNamespace(log_path="log"), *[SimpleNamespace(TOOL="x")] * len(outcomes))
    assert stop.value.code == code


def test_the_mask_of_the_caller_is_repeated_on_the_tracks():
    track = {"chr1": np.zeros((10, 2)), "chr2": np.zeros((3, 2))}
    masked = snap_adapter.apply_mask(track, {"chr1": [[0, 4000], [16000, 24000]], "chrX": [[0, 4000]]})
    assert np.flatnonzero(np.isnan(masked["chr1"]).all(axis=1)).tolist() == [0, 4, 5]
    assert np.isfinite(masked["chr2"]).all() and np.isfinite(track["chr1"]).all()


def test_evaluable_mask_equals_the_pipeline_function():
    rng = np.random.default_rng(8)
    values = rng.normal(size=(400, 10))
    values[rng.random(values.shape) < 0.12] = np.nan
    values[150:170] = np.nan
    expected = [strength.evaluable(values, x) for x in range(len(values))]
    assert is_tracks.evaluable_mask(values).tolist() == expected
    assert 20 < sum(expected) < 380
    assert not is_tracks.evaluable_mask(values[:30]).any()


# ── one cell ─────────────────────────────────────────────────────────────────

@pytest.fixture
def context(tmp_path, monkeypatch):
    source = tmp_path / "source"
    source.mkdir()
    for name in "AB":
        bins = bin_table({"chr1": 400_000}, 20000).assign(weight=1.0)
        cooler.create_cooler(f"{source}/{name}.mcool::resolutions/20000", bins,
                             pd.DataFrame({"bin1_id": [0], "bin2_id": [3], "count": [5]}))
    monkeypatch.setattr(base, "common_direction", lambda context, chroms, points: (["unresolved"] * len(points), 0.0))
    return base.Context(source / "A.mcool", source / "B.mcool", "c", "null", tmp_path / "out")


def adapter(run):
    return SimpleNamespace(TOOL="TADCompare", TRACKS=("unified_20kb",), run=run)


def good(context, point=50000):
    calls = pd.DataFrame({"chrom": ["chr1"], "point_bp": [point], "score": [1.0], "information_resolution": 20000,
                          "native_unit": "boundary_point", "called_default": True})
    units = base.valid_bins(context).iloc[:10]
    return base.Result("1", {"unified_20kb": calls}, {"unified_20kb": units})


def outcomes(context):
    return schema.read_table(context.out_dir / "outcomes.tsv").iloc[0]


def test_a_good_cell_writes_valid_files_and_removes_scratch(context):
    assert base.run_cell(adapter(good), context) == "success"
    table = schema.read_table(context.out_dir / "TADCompare.c.null.unified_20kb.boundary.tsv", "boundary")
    assert len(table) == 1 and outcomes(context)["outcome"] == "success"
    assert not list(context.out_dir.glob("scratch.*"))


@pytest.mark.parametrize("name", ["crash", "timeout", "writes_beside_input", "touches_input", "outside_units"])
def test_every_kind_of_failure_is_recorded_and_leaves_no_call_table(context, name):
    def run(context):
        if name == "crash":
            raise KeyError("bug in the adapter")
        if name == "timeout":
            raise ToolFailure("timeout", -9, "timeout: limits 86400 s, 256 GB")
        if name == "writes_beside_input":
            (context.mcool["A"].parent / "A_20k_weight.cool").write_text("side effect")
        if name == "touches_input":
            context.mcool["B"].touch()
        return good(context, 390000 if name == "outside_units" else 50000)

    expected = "timeout" if name == "timeout" else "error"
    assert base.run_cell(adapter(run), context) == expected
    record = outcomes(context)
    assert record["outcome"] == expected and record["reason"]
    if "input" in name:
        assert "input directory" in record["reason"]
    assert not list(context.out_dir.glob("*.boundary.tsv"))


def test_output_inside_the_input_directory_is_refused(context):
    with pytest.raises(ValueError, match="outside the input"):
        base.Context(context.mcool["A"], context.mcool["B"], "c", "null", context.mcool["A"].parent / "out")


def test_shared_steps_run_once_and_are_charged_to_every_user(context):
    runs = []

    def action():
        runs.append(1)
        context.records.append({"command": "x", "wall_seconds": 2.0, "cpu_seconds": 1.0, "peak_rss_gb": 0.1})

    context.shared_step("step", action, charge=False)
    assert context.records == []
    for _ in range(2):  # two tools
        context.records = []
        context.shared_step("step", action)
        assert [record["wall_seconds"] for record in context.records] == [2.0]
    assert len(runs) == 1 and json.loads((context.shared / "step.cost.json").read_text())
