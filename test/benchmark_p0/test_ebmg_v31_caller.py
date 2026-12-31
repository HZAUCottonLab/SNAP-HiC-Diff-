"""Caller v3.1: gap mask, chromosome ends, calibrated default call, isolation of locus_fdr.py. One process, synthetic data."""
import ast
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / "scripts"), str(Path(__file__).parent)]
import boundary_strength_state as strength
import call_is_change_loci as caller
import ebmg_gls_caller as eg
import ebmg_v31_caller as v31
import knn_background as kb
import locus_fdr as lf
import pair_qc
from test_ebmg_gls_caller import flat_params, pair, quiet_meltron
from test_ebmg_gls_integration import write_cool, write_is

N, RES, BIN = 1000, 4000, 20_000
M = 2000                  # bins of the tuning pairs and of the query on disk
SITES = (200, 400, 600, 800)
CONTRACT = yaml.safe_load((REPO / "docs/benchmark/benchmark_contract.yaml").read_text())
PARAMS = flat_params(sigma_bs=(0.1,) * 6, sigma_is=((0.1,) * 6,) * len(eg.SCALES), gate="none", m0=None, tau_m=None)


def chromosome(masked=(), n=N, seed=3):
    coverage = np.zeros(n)
    coverage[list(masked)] = np.nan
    return pair(np.random.default_rng(seed), n, SITES if n == N else (), 0.8, np.zeros(n), coverage)


def peaks(chrom):
    return eg.call_ebmg_gls_peaks({"chr1": chrom}, PARAMS, "1d_only")[0]


# ── gap mask ─────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("offsets, reason", [
    ((0,), v31.CORE), ((1,), v31.CORE), ((-2,), v31.CORE), ((3,), v31.CORE), ((4, 5), v31.SHARE), ((-4, -5), v31.SHARE),
    ((4,), ""), ((-5,), ""), ((4, -5), ""), ((6,), ""), ((6, 7, 8, 9), ""), (tuple(range(6, 11)), v31.FAR),
])
def test_reason_by_distance_from_the_gap(offsets, reason):
    guard = v31.guard_of(chromosome([400 + k for k in offsets]))
    assert guard.reason[400] == reason and guard.eligible[400] == (reason == "")
    assert guard.nearest[400] == min(map(abs, offsets))
    assert guard.eligible[200] and guard.near_share[200] == 1


def test_a_gap_of_one_sample_counts_like_a_gap_of_both(tmp_path):
    sizes = {"chr1": 200 * RES}
    weights = {"full": [], "gap": [100]}
    for name, rejected in weights.items():
        import cooler
        bins = pd.DataFrame({"chrom": "chr1", "start": np.arange(200) * RES, "end": np.arange(1, 201) * RES, "weight": 1.0})
        bins.loc[rejected, "weight"] = np.nan
        cooler.create_cooler(str(tmp_path / f"{name}.cool"), bins, pd.DataFrame({"bin1_id": [0], "bin2_id": [0], "count": [1]}))
    full, gap = [tmp_path / "full.cool"], [tmp_path / "gap.cool"]
    masks = [np.isnan(eg.pair_coverage(a, b, sizes)["chr1"]) for a, b in ((gap, full), (full, gap), (gap, gap))]
    assert all(np.flatnonzero(mask).tolist() == [100] for mask in masks)


def test_pure_mask_core_starts_3_bins_from_the_end():
    """m(x) alone: 12 kb. The near share needs 4 bins."""
    n = 100
    assert np.flatnonzero(v31.core_ok(np.ones(n))).tolist() == list(range(3, n - 3))
    share = v31.near_valid_share(np.zeros(n, dtype=bool))
    assert np.flatnonzero(share >= v31.MIN_NEAR_VALID - 1e-9).tolist() == list(range(4, n - 4)) and share[3] == 0.6
    assert v31.nearest_masked(np.zeros(5, dtype=bool)).tolist() == [1, 2, 3, 2, 1]
    assert v31.nearest_masked(np.array([0, 0, 0, 1, 0, 0, 0, 0, 0], dtype=bool)).tolist() == [1, 2, 1, 0, 1, 2, 3, 2, 1]


def test_full_rule_starts_28_bins_from_the_end():
    """u(x) also needs a finite delta BS at x-3: 112 kb, against 100 kb for the domain of v3."""
    guard = v31.guard_of(chromosome(n=300))
    assert np.flatnonzero(guard.evaluable).tolist() == list(range(25, 300 - 25))
    assert np.flatnonzero(guard.eligible).tolist() == list(range(28, 300 - 28))


def test_unit_counts_name_their_denominators():
    guards = {"chr1": v31.guard_of(chromosome([400, 401]))}
    counts, own = v31.unit_counts(guards), guards["chr1"]
    twenty = lambda mask: sum(mask[k:k + 5].any() for k in range(0, N, 5))
    assert counts["unmasked_4kb"] == N - 2 and counts["evaluable_4kb"] == own.evaluable.sum() == 950 - 2
    assert counts["eligible_4kb"] == own.eligible.sum() == 944 - 8 - 2      # 397..404, and 396 and 405 by the share
    assert (counts["evaluable_20kb"], counts["eligible_20kb"]) == (twenty(own.evaluable), twenty(own.eligible))
    assert counts["el_u1_over_m0_4kb"] == 934 / 998 and counts["el_u1_over_evaluable_4kb"] == 934 / 948
    assert counts["eligible_over_evaluable_20kb"] == counts["eligible_20kb"] / counts["evaluable_20kb"]
    table = v31.domain_table(guards)
    assert table["eligible"].sum() == 934 and not (table["eligible"] > table["evaluable"]).any()
    assert v31.unit_counts({"c": v31.guard_of(chromosome(n=20))})["eligible_over_evaluable_20kb"] is None


def loci_table(chrom):
    regions = pd.DataFrame({"region_id": [], "chrom": [], "region_start": [], "region_end": []})
    settings = type("S", (), {"resolution_bp": RES})()
    primary, preliminary, _, _ = caller.output_rows_v3(
        regions, settings, None, None, None, None, "c", {"chr1": chrom}, {"chr1": N * RES}, PARAMS, gate_mode="1d_only")
    return primary, preliminary


def test_kept_peaks_are_those_of_v3_and_lost_ones_have_a_reason():
    chrom = chromosome([402, 403, 650])
    before, _ = loci_table(chrom)
    guards = {"chr1": v31.guard_of(chrom)}
    kept, excluded = v31.guard_table(before, guards, 3.0)
    key = ["summit", "insulation_direction", "z_1d", "summit_subbin_bp", "delta_bs"]
    merged = pd.concat([kept, excluded])[key].sort_values(key, ignore_index=True)
    pd.testing.assert_frame_equal(merged, before[key].sort_values(key, ignore_index=True))
    assert len(excluded) and excluded["exclusion_reason"].isin([v31.CORE, v31.SHARE, v31.FAR]).all()
    assert guards["chr1"].eligible[kept["summit"].astype(int) // RES].all()
    assert {200, 600, 800} <= set(kept["summit"] // RES) and 400 not in set(kept["summit"] // RES)
    assert list(kept.columns) == caller.PRIMARY_COLUMNS + list(v31.V31_COLUMNS)
    assert kept["locus_score"].equals(kept["z_1d"]) and kept["rank_within_region"].tolist() == list(range(1, len(kept) + 1))
    assert set(kept["near_valid_share"]) <= {0.8, 1.0} and (kept["nearest_masked_bins"] >= 4).all()


def test_the_threshold_labels_rows_and_never_removes_one():
    chrom = chromosome()
    primary, _ = loci_table(chrom)
    guards, previous = {"chr1": v31.guard_of(chrom)}, None
    for threshold in (1.5, 3.0, 6.0):
        kept, _ = v31.guard_table(primary, guards, threshold)
        called = kept["called_default"]
        assert called.equals(kept["z_1d"].gt(threshold) & kept["boundary_state"].ne("not_at_boundary"))
        if previous is not None:
            assert not (called & ~previous["called_default"]).any()
            pd.testing.assert_frame_equal(kept.drop(columns=["called_default", "call_threshold"]),
                                          previous.drop(columns=["called_default", "call_threshold"]))
        previous = kept
    preliminary, _ = v31.guard_table(primary.assign(confidence_tier="single_band_preliminary"), guards, 1.5)
    assert not preliminary["called_default"].any()
    broad = primary.head(1).assign(locus_score=np.nan, z_1d=np.nan, summit=np.nan, is_change_type="broad_shift")
    kept, excluded = v31.guard_table(broad, guards, 1.5)
    assert len(kept) == 1 and excluded.empty and not kept["called_default"].any()


# ── default threshold ────────────────────────────────────────────────────────

def test_two_directions_in_one_bin_are_one_unit():
    scores = v31.best_per_bin(["c1", "c1", "c1", "c2"], np.array([10, 14, 15, 10]), [3.0, 7.0, 2.0, 5.0])
    assert scores.tolist() == [7.0, 5.0, 2.0]


@pytest.mark.parametrize("scores, units, alpha, expected", [
    ([9, 8, 7, 6], 400, 0.005, (7.0, 2)), ([9, 8, 8, 8], 400, 0.005, (8.0, 2)), ([9, 8], 400, 0.005, (1.5, 2)),
    ([], 400, 0.005, (1.5, 2)), ([9, 8], 199, 0.005, (9.0, 0)), ([9, 8, 7], 100, 0.01, (8.0, 1)),
])
def test_pair_threshold_with_ties_and_shortage(scores, units, alpha, expected):
    own = v31.TuningScores(np.array(scores, dtype=float), units)
    assert v31.pair_threshold(own, alpha) == expected
    assert v31.call_rate(own, expected[0]) <= alpha


def test_a_stricter_target_never_lowers_the_threshold():
    own = v31.TuningScores(np.random.default_rng(0).exponential(2, 300) + 1.5, 9000)
    values = [v31.pair_threshold(own, alpha)[0] for alpha in (0.01, 0.005, 0.001)]
    assert values == sorted(values) and values[0] < values[-1]


def test_worst_pair_sets_the_threshold_unless_it_stands_apart():
    assert v31.combine_thresholds({"a": 2.0, "b": 2.0, "c": 2.7}) == (2.7, pytest.approx(1.35))
    with pytest.raises(ValueError, match=r"TUNING_OUTLIER.*1.360.*c 2.720"):
        v31.combine_thresholds({"a": 2.0, "b": 2.0, "c": 2.72})
    with pytest.raises(ValueError, match="TUNING_PAIRS"):
        v31.combine_thresholds({"a": 2.0, "b": 2.0})


@pytest.fixture(scope="module")
def tuning():
    rng, n = np.random.default_rng(5), M
    return {f"T{k}": {"chr1": pair(rng, n, meltron=quiet_meltron(rng, n), coverage=rng.normal(0, 0.3, n))} for k in range(3)}


# ── files ────────────────────────────────────────────────────────────────────

MATCH = {"species": "human", "protocol": "in situ Hi-C", "target_cis": 300, "location_source": "meltron_silent",
         "tau": 0.1, "delta": 0.05}


@pytest.mark.parametrize("name, value", [("species", "mouse"), ("protocol", "Micro-C"), ("target_cis", 110),
                                         ("location_source", "all_finite"), ("tau", 0.2)])
def test_a_threshold_is_never_borrowed(name, value):
    v31.refuse_mismatch({"match": MATCH}, MATCH)
    with pytest.raises(ValueError, match=f"NULL_MISMATCH.*{name}"):
        v31.refuse_mismatch({"match": MATCH}, {**MATCH, name: value})


def test_only_pairs_that_passed_on_the_same_matrices_are_admitted():
    good = {"schema": pair_qc.SCHEMA, "contact_metric": pair_qc.CONTACT_METRIC, "pairs": {"P": {"status": "pass", "reasons": [], "matrices": {"a": ["1", "2"], "b": ["3"]}}}}
    matrices = {"P": {"a": ["2", "1"], "b": ["3"]}}
    v31.admit(good, matrices)
    bad = lambda **changes: {**good, "pairs": {"P": {**good["pairs"]["P"], **changes}}}
    for record, message in ((bad(status="fail"), "fail"), (bad(status="excluded"), "excluded"), ({**good, "pairs": {}}, "no QC record"),
                            (bad(matrices={"a": ["1", "9"], "b": ["3"]}), "other matrices")):
        with pytest.raises(ValueError, match=f"PAIR_QC.*{message}"):
            v31.admit(record, matrices)
    old = {name: value for name, value in good.items() if name != "contact_metric"}       # written under contract v1.2.0
    for record in (old, {**good, "contact_metric": "raw_count"}):
        with pytest.raises(ValueError, match="PAIR_QC.*contact_metric"):
            v31.admit(record, matrices)


def write_pair(root, name, chrom, rng):
    n = len(chrom.is_a)
    for side, values in (("a", chrom.is_a), ("b", chrom.is_b)):
        write_is(root / f"{name}_{side}.tsv", values)
        write_cool(root / f"{name}_{side}.cool", n, n * RES, rng)
    loud = np.flatnonzero(chrom.meltron)
    pd.DataFrame({"chrom": "chr1", "start": loud * RES, "end": (loud + 1) * RES, "meltron_best_score": chrom.meltron[loud]}
                 ).to_csv(root / f"{name}_m.tsv", sep="\t", index=False)
    return [name, *(f"{name}_{part}" for part in ("a.tsv", "b.tsv", "a.cool", "b.cool", "m.tsv"))]


@pytest.fixture(scope="module")
def project(tuning, tmp_path_factory):
    """Three tuning pairs and one query on disk, with a passing QC record."""
    root, rng = tmp_path_factory.mktemp("v31"), np.random.default_rng(9)
    rows = [write_pair(root, name, chroms["chr1"], rng) for name, chroms in tuning.items()]
    pd.DataFrame(rows, columns=["pair_id", "is_a", "is_b", "cool_a", "cool_b", "meltron_tables"]
                 ).to_csv(root / "manifest.tsv", sep="\t", index=False)
    write_pair(root, "Q", pair(rng, M, (500, 1000, 1500), 1.2, quiet_meltron(rng, M), None), rng)
    pd.DataFrame([(f"{u}_rep{k}", u, "human", "Hi-C", str(k), "NA") for u in ("T0", "T1", "T2", "Q") for k in (1, 2)],
                 columns=kb.SAMPLE_UNIT_COLUMNS).to_csv(root / "units.tsv", sep="\t", index=False)
    pd.DataFrame([(f"T{k}", f"T{k}_rep1", f"T{k}_rep2", "tuning") for k in range(3)],
                 columns=["pair_id", "sample_a", "sample_b", "role"]).to_csv(root / "pairs.tsv", sep="\t", index=False)
    (root / "sizes").write_text(f"chr1\t{M * RES}\n")
    (root / "qc.json").write_text(json.dumps({"schema": pair_qc.SCHEMA, "contact_metric": pair_qc.CONTACT_METRIC, "pairs": {
        name: {"status": "pass", "reasons": [], "matrices": {side: [kb.sha256(root / f"{name}_{side}.cool")] for side in "ab"}}
        for name in tuning}}))
    pd.DataFrame([(1, "chr1", 480 * RES, 520 * RES)], columns=["region_id", "chrom", "region_start", "region_end"]
                 ).to_csv(root / "regions.tsv", sep="\t", index=False)
    config = yaml.safe_load((REPO / "config/config.yaml").read_text())
    for name in ("caller_mode", "ebmg_gls"):
        config["is_change"].pop(name, None)
    (root / "config.yaml").write_text(yaml.safe_dump(config))
    fit_null(root, "null.json")
    return root


def fit_null(root, out, qc="qc.json", *extra):
    v31.main(["fit-null", *map(str, ("--manifest", root / "manifest.tsv", "--null-pairs", root / "pairs.tsv",
              "--sample-units", root / "units.tsv", "--chrom-sizes", root / "sizes", "--pair-qc", root / qc,
              "--target-cis", 300, "--out", root / out, *extra))])


@pytest.mark.parametrize("side, value", [("is_a", ""), ("is_b", "NA")])
def test_fit_names_the_pair_without_an_insulation_table(tmp_path, side, value):
    row = {"is_a": "a.tsv", "is_b": "b.tsv", "cool_a": "a.cool", "cool_b": "b.cool", "meltron_tables": "m.tsv", side: value}
    pd.DataFrame([{"pair_id": f"T{k}", **row} for k in range(3)]).to_csv(tmp_path / "manifest.tsv", sep="\t", index=False)
    pd.DataFrame([(f"T{u}_rep{k}", f"T{u}", "human", "Hi-C", str(k), "NA") for u in range(3) for k in (1, 2)],
                 columns=kb.SAMPLE_UNIT_COLUMNS).to_csv(tmp_path / "units.tsv", sep="\t", index=False)
    pd.DataFrame([(f"T{k}", f"T{k}_rep1", f"T{k}_rep2", "tuning") for k in range(3)],
                 columns=["pair_id", "sample_a", "sample_b", "role"]).to_csv(tmp_path / "pairs.tsv", sep="\t", index=False)
    (tmp_path / "sizes").write_text(f"chr1\t{M * RES}\n")
    with pytest.raises(ValueError, match=f"T0: {side} needs exactly one insulation table, found 0"):
        fit_null(tmp_path, "null.json")


def call(monkeypatch, root, out, **changes):
    out.mkdir()
    options = {"candidate-regions": root / "regions.tsv", "is-a": root / "Q_a.tsv", "is-b": root / "Q_b.tsv",
               "cool-a": root / "Q_a.cool", "cool-b": root / "Q_b.cool", "config": root / "config.yaml",
               "out-primary": out / "x_is_change_loci.tsv", "out-preliminary": out / "p.tsv", "out-masked": out / "m.bed",
               "log": out / "log", "caller-mode": "v3_1_1d", "null-params-json": root / "null.json",
               "meltron-tables": root / "Q_m.tsv", "samples": ("Q_rep1", "Q_rep2"), "sample-units": root / "units.tsv",
               "target-cis": 300, "out-20kb": out / "c.20kb.tsv", "out-evaluable-20kb": out / "e.bed", **changes}
    argv = ["call"]
    for name, value in options.items():
        if value is not None:
            argv += [f"--{name}", *map(str, value if isinstance(value, tuple) else (value,))]
    monkeypatch.setattr(sys, "argv", argv)
    caller.main()
    return out


def test_fit_keeps_the_parameters_of_v3_and_holds_the_rate_in_every_pair(project):
    params, record = v31.load_null_params(project / "null.json")
    path = lambda name: str(project / name)
    v3, _ = eg.fit_null_params({f"T{k}": eg.load_chromosomes(
        path(f"T{k}_a.tsv"), path(f"T{k}_b.tsv"), [path(f"T{k}_a.cool")], [path(f"T{k}_b.cool")], [path(f"T{k}_m.tsv")],
        {"chr1": M * RES}) for k in range(3)})
    default = record["default_call"]
    for name in ("coverage_edges", "sigma_bs", "sigma_is", "corr_is", "r0", "silent_threshold"):
        assert np.array_equal(getattr(params, name), getattr(v3, name))
    assert params.gate == "none" and record["match"]["location_source"] == "meltron_silent"
    assert default["call_threshold"] == max(own["t_j"] for own in default["pairs"].values()) >= eg.PEAK_HEIGHT
    assert all(own["call_rate"] <= v31.ALPHA and own["k_j"] == own["units_20kb"] // 200 for own in default["pairs"].values())
    assert set(default["leave_one_pair_out"]) == {"T0", "T1", "T2"}


@pytest.fixture
def result(project, tmp_path, monkeypatch):
    return call(monkeypatch, project, tmp_path / "out")


def test_the_command_line_writes_the_calls_and_their_record(project, result):
    loci = pd.read_csv(result / "x_is_change_loci.tsv", sep="\t")
    record = json.loads((result / "x_is_change_loci.ebmg.json").read_text())
    null = json.loads((project / "null.json").read_text())
    assert (record["caller_mode"], record["caller_version"], record["gate_mode"]) == ("v3_1_1d", "3.1", "1d_only")
    assert record["call_threshold"] == null["default_call"]["call_threshold"] and record["tuning_check"] == "pass"
    assert record["units"]["eligible_4kb"] == M - 56 and record["lambda"] > 0 and record["excluded_peaks"] is not None
    called = loci[loci["called_default"]]
    assert {500, 1000, 1500} <= set((called["summit"] // RES).astype(int)) and len(called) == record["default_calls"]
    twenty = pd.read_csv(result / "c.20kb.tsv", sep="\t")
    candidates = loci[loci["locus_score"].notna() & loci["boundary_state"].ne("not_at_boundary")]
    assert "called_default" not in twenty and len(twenty) == len(candidates.assign(b=candidates["summit"] // BIN).drop_duplicates(
        ["b", "insulation_direction"])) >= len(called)
    assert twenty["locus_score"].min() < record["call_threshold"]
    domains = pd.read_csv(result / "x_is_change_loci.tsv.domains.tsv.gz", sep="\t")
    assert (domains["evaluable"].sum(), domains["eligible"].sum()) == (M - 50, M - 56)
    assert (result / "x_is_change_loci.tsv.excluded_peaks.tsv").is_file() and len(record["outputs"]) == 6


@pytest.mark.parametrize("changes, message", [
    ({"target-cis": 110}, "NULL_MISMATCH.*target_cis"), ({"target-cis": None}, "--target-cis"),
    ({"meltron-tables": None}, "--meltron-tables"), ({"samples": None}, "--samples"), ({"gate-mode": "1d_only"}, "gate"),
    ({"samples": ("Q_rep1", "T1_rep1")}, "TUNING_LEAK"), ({"caller-mode": "v3_ebmg_gls", "target-cis": None}, "not a ebmg_gls_null"),
    ({"caller-mode": "v3_ebmg_gls"}, "needs caller_mode v3_1_1d"),
])
def test_a_query_that_does_not_fit_the_null_stops(project, tmp_path, monkeypatch, changes, message):
    with pytest.raises(ValueError, match=message):
        call(monkeypatch, project, tmp_path / "out", **changes)
    assert not (tmp_path / "out/x_is_change_loci.tsv").exists()


def test_an_outlier_or_unchecked_pair_leaves_no_parameter_file(project, monkeypatch):
    qc = json.loads((project / "qc.json").read_text())
    qc["pairs"]["T1"]["status"] = "excluded"
    (project / "qc_bad.json").write_text(json.dumps(qc))
    with pytest.raises(ValueError, match="PAIR_QC.*T1"):
        fit_null(project, "never.json", "qc_bad.json")
    monkeypatch.setattr(v31, "MAX_THRESHOLD_RATIO", 0.5)
    with pytest.raises(ValueError, match="TUNING_OUTLIER"):
        fit_null(project, "never.json")
    assert not (project / "never.json").exists()


WAIVER = "U2_G1E_INSITU_TO_NORA_DILUTION_V1_2_1"
IN_SITU, DILUTION = "in situ Hi-C", "Dilution Hi-C"


def units_table(project, path, species="mouse", tuning=IN_SITU, query=DILUTION):
    units = pd.read_csv(project / "units.tsv", sep="\t", dtype=str, keep_default_na=False)
    units["species"], units["protocol"] = species, np.where(units["exclusion_unit"].eq("Q"), query, tuning)
    units.to_csv(path, sep="\t", index=False)
    return path


def waived(target=DILUTION, waiver=WAIVER):
    return "--target-protocol", target, "--cross-protocol-waiver", waiver


@pytest.mark.parametrize("units, extra, message", [
    ({}, ("--target-protocol", DILUTION), r"NULL_MISMATCH.*protocol.*in situ Hi-C.*Dilution Hi-C"),
    ({}, waived(waiver=" "), r"ERROR\[WAIVER\].*not the id of a registered waiver"),
    ({}, waived(waiver="U2_ANY_TO_ANY"), r"ERROR\[WAIVER\].*not the id of a registered waiver"),
    ({}, waived(waiver=WAIVER.lower()), r"ERROR\[WAIVER\].*not the id of a registered waiver"),
    ({}, ("--cross-protocol-waiver", WAIVER), "nothing to waive"),
    ({}, waived(target="Micro-C"), r"ERROR\[WAIVER\].*admits"),
    ({"tuning": DILUTION, "query": IN_SITU}, waived(target=IN_SITU), r"ERROR\[WAIVER\].*admits"),       # reversed
    ({"tuning": "Hi-C"}, waived(), r"ERROR\[WAIVER\].*admits"),
    ({"species": "human"}, waived(), r"ERROR\[WAIVER\].*admits")])
def test_only_a_registered_waiver_in_its_own_direction_is_admitted(project, tmp_path, units, extra, message):
    with pytest.raises(ValueError, match=message):
        fit_null(project, "never.json", "qc.json", "--sample-units", units_table(project, tmp_path / "units.tsv", **units), *extra)
    assert not (project / "never.json").exists()


def test_without_a_waiver_the_record_names_one_protocol(project):
    plain = json.loads((project / "null.json").read_text())
    assert plain["cross_protocol_waiver"] is None and plain["tuning_protocols"] == ["Hi-C"] and plain["target_protocol"] == "Hi-C"


def test_the_registered_waiver_is_recorded_and_admits_only_its_target(project, tmp_path, monkeypatch):
    units = units_table(project, tmp_path / "units.tsv")
    fit_null(project, tmp_path / "waived.json", "qc.json", "--sample-units", units, *waived())
    fit_null(project, tmp_path / "strict.json", "qc.json", "--sample-units", units)
    null, plain = (json.loads(path.read_text()) for path in (tmp_path / "waived.json", project / "null.json"))
    expected = {"cross_protocol_waiver": WAIVER, "tuning_protocols": [IN_SITU], "target_protocol": DILUTION}
    assert {name: null[name] for name in expected} == expected
    for name in ("default_call", "params"):                                  # only the scope changes
        assert json.dumps(null[name]) == json.dumps(plain[name])
    with pytest.raises(ValueError, match="NULL_MISMATCH.*protocol"):         # strict without a waiver
        call(monkeypatch, project, tmp_path / "strict", **{"sample-units": units, "null-params-json": tmp_path / "strict.json"})
    out = call(monkeypatch, project, tmp_path / "waived", **{"sample-units": units, "null-params-json": tmp_path / "waived.json"})
    report = json.loads((out / "x_is_change_loci.ebmg.json").read_text())
    assert {name: report[name] for name in expected} == expected
    third = units_table(project, tmp_path / "third.tsv", query="Micro-C")
    with pytest.raises(ValueError, match="NULL_MISMATCH.*protocol"):         # the waiver does not admit a third protocol
        call(monkeypatch, project, tmp_path / "other", **{"sample-units": third, "null-params-json": tmp_path / "waived.json"})
    for change, message in (({"cross_protocol_waiver": "OTHER"}, r"ERROR\[WAIVER\]"), ({"cross_protocol_waiver": None}, "NULL_MISMATCH"),
                            ({"tuning_protocols": ["Micro-C"]}, r"ERROR\[WAIVER\]"), ({"tuning_protocols": []}, "which protocols"),
                            ({"target_protocol": IN_SITU}, "which protocols")):
        (tmp_path / "edited.json").write_text(json.dumps({**null, **change}))
        with pytest.raises(ValueError, match=message):
            v31.load_null_params(tmp_path / "edited.json")


def test_an_edited_threshold_is_refused(project, tmp_path):
    record = json.loads((project / "null.json").read_text())
    v31.load_null_params(project / "null.json")
    record["default_call"]["call_threshold"] = 1.5
    (tmp_path / "edited.json").write_text(json.dumps(record))
    with pytest.raises(ValueError, match="call_threshold"):
        v31.load_null_params(tmp_path / "edited.json")


# ── isolation ────────────────────────────────────────────────────────────────

def test_locus_fdr_never_reads_called_default(result, tmp_path):
    assert "called_default" not in Path(lf.__file__).read_text()
    table, sizes = pd.read_csv(result / "c.20kb.tsv", sep="\t", float_precision="round_trip"), {"chr1": M * RES}
    read = lambda path: lf.load_pair("Q", path, result / "e.bed", sizes, "locus_score")
    expected = read(result / "c.20kb.tsv")
    for number, flag in enumerate((True, False, np.arange(len(table)) % 2 == 0)):
        table.assign(called_default=flag, call_threshold=99.0).to_csv(tmp_path / f"{number}.tsv", sep="\t", index=False)
        found = read(tmp_path / f"{number}.tsv")
        for name, value in vars(expected).items():
            np.testing.assert_equal(getattr(found, name), value)


def test_locus_fdr_refuses_to_mix_v3_and_v31(result, tmp_path):
    record = json.loads((result / "c.20kb.ebmg.json").read_text())
    (tmp_path / "v3.tsv").write_text((result / "c.20kb.tsv").read_text())
    (tmp_path / "v3.ebmg.json").write_text(json.dumps({**record, "caller_mode": eg.CALLER_V3, "null_params_sha256": "0" * 64}))
    with pytest.raises(ValueError, match="CALLER_MISMATCH"):
        lf.common_identity([result / "c.20kb.tsv", tmp_path / "v3.tsv"], None, "locus_score")


def test_the_caller_reads_no_evaluation_track():
    tree = ast.parse(Path(v31.__file__).read_text())
    imported = {alias.name for node in ast.walk(tree) if isinstance(node, ast.Import) for alias in node.names}
    imported |= {node.module for node in ast.walk(tree) if isinstance(node, ast.ImportFrom)}
    assert not [name for name in imported if name.startswith("benchmark") or "gap" in name]
    options = Path(caller.__file__).read_text()
    assert not [word for word in ("--blacklist", "--mappability", "--gaps") if word in options]


def test_v1_2_0_constants_match_the_code():
    plan = CONTRACT["tools"]["SNAP-HiC-Diff"]["v3_1_1d"]
    guard, call_rule = plan["near_gap_guard"], plan["default_call"]
    assert (guard["core_radius_bins"], guard["near_width_bins"], guard["min_near_valid"]) == (
        v31.CORE_RADIUS, v31.NEAR_WIDTH, v31.MIN_NEAR_VALID)
    assert guard["first_bin_from_a_chromosome_end"] == {"mask_only_core": 3, "full_rule": 28}
    assert (call_rule["alpha"], call_rule["min_tuning_pairs"], call_rule["tuning_outlier_guard"]["abort_above"]) == (
        v31.ALPHA, v31.MIN_TUNING_PAIRS, v31.MAX_THRESHOLD_RATIO)
    assert call_rule["deduplication"] == v31.locked_constants()["deduplication"]
    listed = CONTRACT["v3_1_validation"]["pair_qc"]["exclusion_list"]
    assert (listed["columns"], tuple(listed["evidence"])) == (pair_qc.EXCLUSION_COLUMNS, pair_qc.EVIDENCE)
