"""Caller v3 through the command line, the provenance check and the locus FDR; v2 stays as it was."""
from dataclasses import asdict
import json
from pathlib import Path
import re
import subprocess
import sys

import cooler
import numpy as np
import pandas as pd
import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import annotate_is_change_boundaries as annotate
import boundary_strength_state as strength
import call_is_change_loci as caller
import ebmg_gls_caller as eg
import knn_background as kb
import locus_fdr as lf
import verify_locus_heatmap_provenance as provenance
from is_boundary_io import BOUNDARY_EVENT_COLUMNS, UNIFIED_BOUNDARY_COLUMNS, read_unified_boundaries
from is_boundary_point_state import BoundaryIndex, attach_point_state
from test_ebmg_gls_caller import noise, pair as synthetic_pair
from test_locus_fdr import SIZES, Project, write_pair

N, RES, BIN = 2500, 4000, 20_000
GAINED, LOST, WEAK_M = 602, 1501, 2000       # summit bins; no Meltron window covers the last one
SHIFT = (1000, 1100)
WINDOWS = [(500, 700, 30.0), (1400, 1600, 45.0), (980, 1120, 20.0)]


# ── one small pair on disk ───────────────────────────────────────────────────

def write_is(path, values):
    n = len(values)
    pd.DataFrame({"chrom": "chr1", "viewpoint": np.repeat(np.arange(n) * RES, len(eg.SCALES)),
                  "IS_distance": np.tile(eg.SCALES, n), "IS": values.ravel()}).to_csv(path, sep="\t", index=False)


def write_cool(path, n, size, rng):
    starts = np.arange(n) * RES
    bins = pd.DataFrame({"chrom": "chr1", "start": starts, "end": np.minimum(starts + RES, size),
                         "weight": rng.lognormal(0, 0.3, n)})
    cooler.create_cooler(str(path), bins, pd.DataFrame({"bin1_id": [0], "bin2_id": [0], "count": [1]}))


def write_params(path, params, units=("T1", "T2"), **changes):
    record = {"schema": eg.SCHEMA, "schema_version": eg.SCHEMA_VERSION, "pool_role": "tuning",
              "code_sha256": kb.sha256(eg.__file__), "constants": eg.locked_constants(), "params": asdict(params),
              "exclusion_units": list(units), "sample_ids": [f"{u}_rep{k}" for u in units for k in (1, 2)], "warnings": []}
    path.write_text(json.dumps({**record, **changes}))
    return path


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    root, rng = tmp_path_factory.mktemp("pair"), np.random.default_rng(21)
    is_a = noise(rng, N)
    is_b = is_a + noise(rng, N)
    dip = np.array([[0.5], [1.0], [0.5]])
    for site, values in ((GAINED, is_b), (LOST, is_a), (WEAK_M, is_b)):
        values[site - 1:site + 2] -= 0.8 * dip
    is_b[SHIFT[0]:SHIFT[1]] += 2.5
    write_is(root / "A.tsv", is_a)
    write_is(root / "B.tsv", is_b)
    size = N * RES - 1500
    for name, bins, length in (("A", N, size), ("B", N, size), ("B_longer", N + 1, size + RES)):
        write_cool(root / f"{name}.cool", bins, length, rng)
    pd.DataFrame([("chr1", a * RES, b * RES, m) for a, b, m in WINDOWS] + [("chr1", 0, 400_000, np.nan)],
                 columns=["chrom", "start", "end", "meltron_best_score"]).to_csv(root / "w1.tsv", sep="\t", index=False)
    pd.DataFrame([("chr1", 2_000_000, 2_800_000, 12.0)],
                 columns=["chrom", "start", "end", "meltron_best_score"]).to_csv(root / "w2.tsv", sep="\t", index=False)
    pd.DataFrame([(k + 1, "chr1", a * RES, b * RES) for k, (a, b, _) in enumerate(WINDOWS)],
                 columns=["region_id", "chrom", "region_start", "region_end"]).to_csv(root / "regions.tsv", sep="\t", index=False)
    meltron = np.where(rng.random(6000) < 0.1, rng.exponential(4, 6000), 0.0)
    params, _ = eg.fit_null_params({"T": {"chr1": synthetic_pair(rng, 6000, meltron=meltron,
                                                                 coverage=rng.normal(0, 0.3, 6000))}})
    write_params(root / "null.json", params)
    pd.DataFrame([(f"{u}_rep{k}", u, "x", "Hi-C", str(k), "NA") for u in ("Q", "R", "T1") for k in (1, 2)],
                 columns=kb.SAMPLE_UNIT_COLUMNS).to_csv(root / "units.tsv", sep="\t", index=False)
    return root


def configuration(path, **is_change):
    config = yaml.safe_load((REPO / "config/config.yaml").read_text())
    config["is_change"].update(is_change)
    config["tad"]["badregionfilter"] = False
    path.write_text(yaml.safe_dump(config))
    return path


def call(inputs, out, *extra, config=None, cool_b="B.cool"):
    out.mkdir(parents=True, exist_ok=True)
    config = config or configuration(out / "config.yaml")
    done = subprocess.run([sys.executable, str(REPO / "scripts/call_is_change_loci.py"), *map(str, (
        "--candidate-regions", inputs / "regions.tsv", "--is-a", inputs / "A.tsv", "--is-b", inputs / "B.tsv",
        "--cool-a", inputs / "A.cool", "--cool-b", inputs / cool_b, "--config", config,
        "--out-primary", out / "x_is_change_loci.tsv", "--out-preliminary", out / "preliminary.tsv",
        "--out-masked", out / "masked.bed", "--log", out / "log", *extra))], text=True, capture_output=True)
    return done, out


def tables(out):
    return [pd.read_csv(out / name, sep="\t") for name in ("x_is_change_loci.tsv", "preliminary.tsv")]


def v3(inputs):
    return ("--caller-mode", eg.CALLER_V3, "--null-params-json", inputs / "null.json",
            "--meltron-tables", inputs / "w1.tsv", inputs / "w2.tsv")


@pytest.fixture(scope="module")
def runs(inputs, tmp_path_factory):
    """v2, v3 and the 1D ablation on the same pair."""
    root, result = tmp_path_factory.mktemp("runs"), {}
    extras = {"v2": (), "v3": (*v3(inputs), "--samples", "Q_rep1", "R_rep1", "--sample-units", inputs / "units.tsv"),
              "1d": (*v3(inputs), "--gate-mode", "1d_only")}
    for name, extra in extras.items():
        if name != "v2":
            extra = (*extra, "--out-20kb", root / name / "calls.tsv", "--out-evaluable-20kb", root / name / "units.bed")
        done, result[name] = call(inputs, root / name, *extra)
        assert done.returncode == 0, done.stderr
    return result


# ── command line ─────────────────────────────────────────────────────────────

def test_v2_is_the_default_and_unchanged(runs, inputs):
    primary, preliminary = tables(runs["v2"])
    assert primary.columns.tolist() == preliminary.columns.tolist() == caller.PRIMARY_COLUMNS
    assert len(primary) and not primary["discovery_mode"].eq("ebmg_gls").any()
    assert not (runs["v2"] / "x_is_change_loci.ebmg.json").exists()


def test_v3_keeps_every_v2_column_and_appends_its_own(runs):
    for table in tables(runs["v3"]):
        assert table.columns.tolist() == caller.PRIMARY_COLUMNS + list(eg.V3_COLUMNS)
    assert eg.V3_COLUMNS == ("locus_score", "z_1d", "psi_m", "w_gap", "summit_subbin_bp")


def test_v3_finds_the_planted_changes(runs):
    primary, preliminary = tables(runs["v3"])
    peaks = primary[primary["discovery_mode"].eq("ebmg_gls")]
    # Known limit: a constant shift detrends to 0, but its abrupt ends are steps. They give peaks
    # up to 2 h = 76 bins away from the end, the widest detrending window.
    near_step = peaks["summit"].floordiv(RES).between(SHIFT[0] - 76, SHIFT[1] + 76)
    assert near_step.any()
    planted = {peak.summit // RES: peak for peak in peaks[~near_step].nlargest(3, "z_1d").itertuples()}
    assert set(planted) == {GAINED, LOST, WEAK_M}
    assert planted[GAINED].boundary_state == "gained_in_B" and planted[GAINED].insulation_direction == "stronger_in_B"
    assert planted[LOST].boundary_state == "lost_in_B" and planted[LOST].insulation_direction == "weaker_in_B"
    assert [planted[site].region_id for site in (GAINED, LOST, WEAK_M)] == [1, 2, 0]
    assert planted[WEAK_M].psi_m < 0.3 < planted[LOST].psi_m
    assert planted[WEAK_M].coverage_state_summary == "outside_candidate_regions"
    assert (peaks["locus_score"] > 0).all() and peaks["direction_evaluable"].all()
    np.testing.assert_allclose(peaks["locus_score"], peaks["psi_m"] * peaks["z_1d"], rtol=1e-12)
    assert ((peaks["summit_subbin_bp"] - peaks["summit"]).between(0, RES)).all()
    called_up = peaks["refinement_direction"].eq("valley")
    assert (called_up == peaks["delta_bs"].gt(0)).all()         # a peak against its own direction is not primary
    for table in (primary, preliminary):
        ranks = table.groupby("region_id")["rank_within_region"].apply(list)
        assert all(own == list(range(1, len(own) + 1)) for own in ranks)


def test_a_broad_shift_has_no_direction_and_removes_no_peak(runs):
    both = pd.concat(tables(runs["v3"]))
    broad = both[both["is_change_type"].eq("broad_shift")]
    assert len(broad) and broad["event_start"].between(980 * RES, 1120 * RES).any()
    assert broad[["summit", "bs_a", "bs_b", "delta_bs", *eg.V3_COLUMNS]].isna().all(axis=None)
    assert not broad["direction_evaluable"].any() and broad["boundary_state"].eq("not_at_boundary").all()
    assert both["discovery_mode"].eq("ebmg_gls").sum() == len(both) - len(broad)


def test_the_ablation_differs_in_the_gate_only(runs):
    full, plain = (table[table["discovery_mode"].eq("ebmg_gls")].sort_values(["summit"]).reset_index(drop=True)
                   for table in (tables(runs["v3"])[0], tables(runs["1d"])[0]))
    assert full["summit"].tolist() == plain["summit"].tolist() and full["z_1d"].tolist() == plain["z_1d"].tolist()
    assert (plain["psi_m"] == 1).all() and (plain["locus_score"] == plain["z_1d"]).all()


def test_the_run_record_names_null_gate_and_inputs(runs, inputs):
    record = json.loads((runs["v3"] / "x_is_change_loci.ebmg.json").read_text())
    assert record["caller_mode"] == eg.CALLER_V3 and record["gate_mode"] == "ebmg" and record["tuning_check"] == "pass"
    assert record["null_params_sha256"] == kb.sha256(inputs / "null.json") and len(record["inputs"]) == 4
    assert record["counts"]["primary_peaks"] >= 3 and record["counts"]["broad_shifts"] >= 1
    assert record["sign_check"]["chr1"] > 0 and record["warnings"] == []
    plain = json.loads((runs["1d"] / "x_is_change_loci.ebmg.json").read_text())
    assert plain["gate_mode"] == "1d_only" and plain["tuning_check"] == "not checked"
    assert record["masked_bp"] == {"chr1": []}
    assert json.loads((runs["v3"] / "calls.ebmg.json").read_text()) == record      # locus_fdr.py looks there
    assert {kb.sha256(runs["v3"] / name) for name in ("x_is_change_loci.tsv", "calls.tsv")} <= set(record["outputs"].values())


def test_20kb_files_feed_the_locus_fdr(runs, inputs):
    size = {"chr1": N * RES - 1500}
    loaded = lf.load_pair("x", runs["v3"] / "calls.tsv", runs["v3"] / "units.bed", size, "locus_score")
    calls = pd.read_csv(runs["v3"] / "calls.tsv", sep="\t")
    assert (calls["start"] % BIN == 0).all() and not calls.duplicated(["chrom", "start", "direction"]).any()
    assert loaded.scores["chr1"][GAINED // 5, 1] > 0 and loaded.scores["chr1"][LOST // 5, 0] > 0
    assert np.isfinite(loaded.scores["chr1"]).sum() == len(calls)
    # No halo: only bins that hold a summit have a score.
    primary = tables(runs["v3"])[0].dropna(subset=["locus_score"])
    assert set(calls["start"]) <= set(primary["summit"] // BIN * BIN)
    a, b = (eg.read_is_arrays(inputs / f"{name}.tsv", size)["chr1"] for name in "AB")
    expected = sorted({x // 5 for x in range(N) if strength.evaluable(a, x) and strength.evaluable(b, x)})
    assert np.flatnonzero(loaded.units["chr1"]).tolist() == expected


@pytest.mark.parametrize("mode", ["v2", "v3"])
def test_terminal_mismatch_is_opt_in_for_both_callers(inputs, tmp_path, mode):
    extra = v3(inputs) if mode == "v3" else ()
    strict, _ = call(inputs, tmp_path / "strict", *extra, cool_b="B_longer.cool")
    assert strict.returncode != 0 and "sample chromosome lengths disagree" in strict.stderr
    loose, out = call(inputs, tmp_path / "loose", *extra, "--allow-terminal-end-mismatch", cool_b="B_longer.cool")
    assert loose.returncode == 0, loose.stderr
    primary = tables(out)[0]
    assert primary["direction_evaluable"].any()
    np.testing.assert_allclose(primary["delta_bs"], primary["bs_b"] - primary["bs_a"], equal_nan=True)


def test_wrong_combinations_are_refused(inputs, tmp_path):
    null = ("--null-params-json", inputs / "null.json")
    params, _ = eg.load_null_params(inputs / "null.json")
    other = write_params(tmp_path / "other.json", params, units=("T9",))
    v3_config = configuration(tmp_path / "v3.yaml", caller_mode=eg.CALLER_V3,
                              ebmg_gls={"null_params_json": str(inputs / "null.json"), "gate_mode": "ebmg"})
    v2_config = configuration(tmp_path / "v2.yaml", caller_mode=eg.CALLER_V2)
    cases = [
        ((*null,), None, "need caller_mode v3_ebmg_gls"),
        (("--caller-mode", eg.CALLER_V3), None, "needs --null-params-json"),
        (("--caller-mode", eg.CALLER_V3, *null), None, "needs the Meltron tables"),
        ((*v3(inputs), "--samples", "Q_rep1", "T1_rep2", "--sample-units", inputs / "units.tsv"), None, "TUNING_LEAK"),
        ((*v3(inputs),), v2_config, "contradicts is_change.caller_mode"),
        (("--null-params-json", other), v3_config, "is not the file"),
        (("--gate-mode", "1d_only"), v3_config, "contradicts is_change.ebmg_gls.gate_mode")]
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(4) as pool:
        done = list(pool.map(lambda job: call(inputs, tmp_path / str(job[0]), *job[1][0], config=job[1][1])[0], enumerate(cases)))
    for (_, _, message), result in zip(cases, done):
        assert result.returncode != 0 and message in result.stderr, (message, result.stderr[-500:])
    assert not list(tmp_path.glob("*/x_is_change_loci*"))


# ── provenance ───────────────────────────────────────────────────────────────

BOUNDARIES = [("chr1", GAINED * RES - 4000, GAINED * RES + 4000, "U1", GAINED * RES, "matched", "raw,balanced", "R1", "B1",
               "4000", 1, 2, "")]


@pytest.fixture
def published(runs, inputs, tmp_path, monkeypatch):
    """The annotated tables of the three runs, with a configuration and a report for each."""
    monkeypatch.setattr(provenance, "REPO", tmp_path)
    (tmp_path / "scripts").symlink_to(REPO / "scripts", target_is_directory=True)
    (tmp_path / "data").mkdir()
    pd.DataFrame({"sample_id": ["A", "B"], "cool_uri": ["a.mcool", "b.mcool"]}).to_csv(
        tmp_path / "data/manifest_mcool.tsv", sep="\t", index=False)
    unified = {side: str(tmp_path / f"{side}.tsv") for side in "ab"}
    for path in unified.values():
        pd.DataFrame(BOUNDARIES, columns=UNIFIED_BOUNDARY_COLUMNS).to_csv(path, sep="\t", index=False)
    boundaries = {side: read_unified_boundaries(path) for side, path in unified.items()}
    ebmg = {"null_params_json": str(inputs / "null.json")}
    configs = {"v2": configuration(tmp_path / "v2.yaml"),
               "v3": configuration(tmp_path / "v3.yaml", caller_mode=eg.CALLER_V3, ebmg_gls=ebmg),
               "1d": configuration(tmp_path / "1d.yaml", caller_mode=eg.CALLER_V3, ebmg_gls={**ebmg, "gate_mode": "1d_only"})}
    paths = {}
    for name, folder in runs.items():
        own = paths[name] = {key: str(tmp_path / f"{name}.{key}.tsv") for key in
                             ("primary", "preliminary", "point_map", "events", "matching_qc")}
        maps = []
        for tier, file in (("primary", "x_is_change_loci.tsv"), ("preliminary", "preliminary.tsv")):
            loci = annotate._read_loci(folder / file).assign(comparison="A_vs_B")
            index = [BoundaryIndex(boundaries[side]) for side in "ab"]
            annotated, mapping = attach_point_state(loci, *index, "A", "B", "A_vs_B", 4000, 12000)
            annotated.to_csv(own[tier], sep="\t", index=False)
            maps.append(mapping)
        pd.concat(maps).to_csv(own["point_map"], sep="\t", index=False)
        pd.DataFrame(columns=BOUNDARY_EVENT_COLUMNS).to_csv(own["events"], sep="\t", index=False)
        pd.DataFrame({"metric": ["jitter_threshold_bp"], "value": [12000]}).to_csv(own["matching_qc"], sep="\t", index=False)
        if name != "v2":
            own.update(ebmg_run=str(folder / "x_is_change_loci.ebmg.json"),
                       loci_primary=str(folder / "x_is_change_loci.tsv"), loci_preliminary=str(folder / "preliminary.tsv"))

    def verify(tables_of, config_of):
        relevant = provenance.scientific_configuration(configs[config_of], paths[tables_of]["matching_qc"], ("A", "B"))[0]
        return provenance.verify_compatibility(paths[tables_of], boundaries, "A_vs_B", ("A", "B"), 4000, 12000, caller=relevant)

    def report_for(name, **changes):
        if name != "v2":
            changes = {"code_hashes": provenance.code_hashes(), **changes}
        relevant = provenance.scientific_configuration(configs[name], paths[name]["matching_qc"], ("A", "B"))[0]
        report = {"schema_version": 2 if name == "v2" else 3, "comparison": "A_vs_B", "sample_a": "A", "sample_b": "B",
                  "compatible": True, "point_state_equal": True, "point_map_equal": True, "event_members_equal": True,
                  "source_paths": paths[name], "source_hashes": {k: provenance.sha256(v) for k, v in paths[name].items()},
                  "unified_paths": unified, "unified_sha256": {k: provenance.sha256(v) for k, v in unified.items()},
                  "scientific_config_sha256": provenance._json_hash(relevant),
                  **{key: relevant[key] for key in ("caller_mode", "null_params_sha256") if key in relevant}, **changes}
        path = tmp_path / "report.json"
        path.write_text(json.dumps(report))
        return path

    def validate(report, config_of):
        return provenance.validate_report(report, "A_vs_B", "A", "B", unified["a"], unified["b"], configs[config_of])
    return verify, report_for, validate, paths, configs


@pytest.mark.parametrize("name", ["v2", "v3", "1d"])
def test_tables_and_reports_of_each_caller_verify(published, name):
    verify, report_for, validate, *_ = published
    assert verify(name, name) == []
    assert set(validate(report_for(name), name)) == {"a", "b"}


@pytest.mark.parametrize("tables_of, config_of, message", [
    ("v3", "v2", "caller v3 under a v2"), ("v2", "v3", "caller v2 under a v3"), ("1d", "v3", "gate_mode"), ("v3", "1d", "gate_mode")])
def test_mixed_callers_are_refused(published, tables_of, config_of, message):
    with pytest.raises((ValueError, KeyError), match=message):
        published[0](tables_of, config_of)


def test_mixed_rows_and_edited_scores_are_refused(published):
    verify, _, _, paths, _ = published
    path = Path(paths["v3"]["primary"])
    original = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    peak = original.index[original["discovery_mode"].eq("ebmg_gls")][0]
    for column, value, message in (("discovery_mode", "original", "caller v2 in a v3 table"),
                                   ("locus_score", "99", "disagrees"), ("psi_m", "0", "disagrees")):
        frame = original.copy()
        frame.loc[peak, column] = value
        frame.to_csv(path, sep="\t", index=False)
        with pytest.raises(ValueError, match=message):
            verify("v3", "v3")
    original.drop(columns=list(eg.V3_COLUMNS)).to_csv(path, sep="\t", index=False)
    with pytest.raises(ValueError, match="caller v2 under a v3"):
        verify("v3", "v3")


def test_reports_bind_schema_mode_and_null(published, inputs, tmp_path):
    _, report_for, validate, paths, configs = published
    for name, wrong in (("v2", 3), ("v3", 2)):
        with pytest.raises(ValueError, match="incompatible"):
            validate(report_for(name, schema_version=wrong), name)
    for report_of, config_of in (("v2", "v3"), ("v3", "v2")):
        with pytest.raises(ValueError, match="caller mismatch: caller_mode"):
            validate(report_for(report_of), config_of)
    with pytest.raises(ValueError, match="caller mismatch: null_params_sha256"):
        validate(report_for("v3", null_params_sha256="0" * 64), "v3")
    without = {key: value for key, value in paths["v3"].items() if key != "ebmg_run"}
    with pytest.raises(ValueError, match="incomplete"):
        validate(report_for("v3", source_paths=without), "v3")
    params, _ = eg.load_null_params(inputs / "null.json")
    report = report_for("v3")
    refitted = write_params(tmp_path / "refitted.json", params, units=("T1", "T3"))
    configuration(configs["v3"], caller_mode=eg.CALLER_V3, ebmg_gls={"null_params_json": str(refitted)})
    with pytest.raises(ValueError, match="null_params_sha256"):
        validate(report, "v3")
    assert provenance.SCHEMA_VERSION == 2 and "ebmg_gls_caller.py" in provenance.CODE_FILES


def test_v3_reports_need_the_hashes_of_the_running_code(published):
    _, report_for, validate, *_ = published
    current = provenance.code_hashes()
    assert set(current) == {f"scripts/{name}" for name in provenance.CODE_FILES}
    without = {name: value for name, value in current.items() if name != "scripts/ebmg_gls_caller.py"}
    for wrong in (None, {}, without, {**current, "scripts/ebmg_gls_caller.py": "0" * 64}):
        with pytest.raises(ValueError, match="code hashes"):
            validate(report_for("v3", code_hashes=wrong), "v3")
    assert validate(report_for("v2"), "v2")          # reports of v2 stay valid as they are


def test_annotated_tables_of_another_gate_are_refused(published):
    """Every file hash of these reports is right; only the runs do not belong together."""
    verify, report_for, validate, paths, _ = published
    own, ablation = dict(paths["v3"]), paths["1d"]
    cases = [(("primary", "preliminary"), "annotated primary loci do not come"),
             (("ebmg_run",), "gate_mode"), (("loci_primary",), "other primary loci"),
             (("loci_primary", "loci_preliminary", "ebmg_run", "primary", "preliminary"), "gate_mode")]
    for swapped, message in cases:
        paths["v3"].update(own)
        paths["v3"].update({key: ablation[key] for key in swapped})
        with pytest.raises(ValueError, match=message):
            validate(report_for("v3"), "v3")
        with pytest.raises(ValueError, match=message):
            verify("v3", "v3")


# ── locus FDR ────────────────────────────────────────────────────────────────

def write_scored(folder, name, calls):
    """``calls`` are (chrom, bin, delta_bs, locus_score)."""
    paths = write_pair(folder, name, [row[:3] for row in calls])
    table = pd.read_csv(paths[0], sep="\t").assign(locus_score=[row[3] for row in calls])
    table.to_csv(paths[0], sep="\t", index=False, na_rep="NA")
    return paths


def test_score_column_keeps_both_directions_of_a_bin(tmp_path):
    calls = [("chr1", 3, -0.4, 2.0), ("chr1", 3, 0.6, 1.5), ("chr1", 3, 0.1, 7.0), ("chr1", 4, 0.0, 9.0), ("chr1", 5, np.nan, 9.0)]
    paths = write_scored(tmp_path, "x", calls)
    scored = lf.load_pair("x", *paths, SIZES, "locus_score").scores["chr1"]
    assert scored[3].tolist() == [2.0, 7.0] and np.isinf(scored[[4, 5]]).all()
    default = lf.load_pair("x", *paths, SIZES).scores["chr1"]
    assert default[3].tolist() == [-np.inf, 0.6]            # |delta_bs| keeps one call per bin, as before


def test_score_column_must_be_a_positive_magnitude(tmp_path):
    for value in (0.0, -1.0, np.nan):
        paths = write_scored(tmp_path, "x", [("chr1", 3, 0.5, value)])
        with pytest.raises(ValueError, match="must be positive"):
            lf.load_pair("x", *paths, SIZES, "locus_score")
    with pytest.raises(ValueError, match="missing columns: psi"):
        lf.load_pair("x", *paths, SIZES, "psi")
    paths = write_scored(tmp_path, "x", [("chr1", 3, 0.5, 2.0), ("chr1", 6, 0.5, np.nan)])
    table = pd.read_csv(paths[0], sep="\t").assign(is_change_type=["ebmg_peak", "broad_shift"])
    table.to_csv(paths[0], sep="\t", index=False, na_rep="NA")
    assert np.isfinite(lf.load_pair("x", *paths, SIZES, "locus_score").scores["chr1"]).sum() == 1


def test_dense_ebmg_is_the_score_that_is_tested(runs, inputs, tmp_path):
    size = N * RES - 1500
    (tmp_path / "sizes").write_text(f"chr1\t{size}\n")
    track = {}
    for mode, name in (("ebmg", "v3"), ("1d_only", "1d")):
        command = [str(v) for v in (
            "dense-ebmg", "--is-a", inputs / "A.tsv", "--is-b", inputs / "B.tsv", "--cool-a", inputs / "A.cool",
            "--cool-b", inputs / "B.cool", "--meltron-tables", inputs / "w1.tsv", inputs / "w2.tsv",
            "--null-params-json", inputs / "null.json", "--gate-mode", mode, "--chrom-sizes", tmp_path / "sizes",
            "--out", tmp_path / f"{mode}.tsv.gz")]
        lf.main(command)
        with pytest.raises(FileExistsError):
            lf.main(command)
        track[mode] = pd.read_csv(tmp_path / f"{mode}.tsv.gz", sep="\t")
        assert track[mode].columns.tolist() == ["chrom", "start", "locus_score"]
        units = pd.read_csv(runs[name] / "units.bed", sep="\t", header=None)
        assert track[mode]["start"].tolist() == units[1].tolist()
        calls = pd.read_csv(runs[name] / "calls.tsv", sep="\t").merge(
            track[mode], on=["chrom", "start"], suffixes=("", "_dense"))
        assert (calls["locus_score"] <= calls["locus_score_dense"] + 1e-9).all()
        strong = calls.nlargest(2, "locus_score")
        np.testing.assert_allclose(strong["locus_score"], strong["locus_score_dense"], rtol=1e-9)
    assert (track["ebmg"]["locus_score"] <= track["1d_only"]["locus_score"] + 1e-12).all()


NULL_A, NULL_B = "a" * 64, "b" * 64


def record_beside(path, gate="ebmg", null=NULL_A):
    """The run record that call_is_change_loci.py and dense-ebmg write beside a table."""
    eg.run_record_path(path).write_text(json.dumps({
        "caller_mode": eg.CALLER_V3, "gate_mode": gate, "null_params_sha256": null,
        "outputs": {str(path): kb.sha256(path)}}))


@pytest.fixture
def scored_project(tmp_path, monkeypatch):
    """The synthetic S6 project with a locus_score in every table and a run record beside it."""
    monkeypatch.setattr(lf, "git_state", lambda: {"commit": "c0ffee", "uncommitted_changes": False})
    project = Project(tmp_path)
    for path in [*(tmp_path / "null").glob("*.tsv"), tmp_path / "f1.tsv", tmp_path / "f2.tsv"]:
        table = pd.read_csv(path, sep="\t")
        table.assign(locus_score=10 * table["delta_bs"].abs()).to_csv(path, sep="\t", index=False)
        record_beside(path)
    for path in (tmp_path / "null").glob("*.dense.tsv.gz"):
        pd.read_csv(path, sep="\t").rename(columns={"abs_delta_bs": "locus_score"}).to_csv(path, sep="\t", index=False)
        record_beside(path)
    original = lf.main

    def with_options(*options):
        monkeypatch.setattr(lf, "main", lambda arguments: original([*arguments, *map(str, options)]))
    return project, with_options


def test_calibration_records_null_and_gate_and_refuses_other_queries(scored_project, tmp_path):
    project, with_options = scored_project
    calibration = calibrate(project, "cal.json")
    assert (calibration["gate_mode"], calibration["null_params_sha256"]) == ("ebmg", NULL_A)
    with_options("--score-column", "locus_score")
    _, report = project.query("two-fold", "same")
    assert (report["gate_mode"], report["null_params_sha256"]) == ("ebmg", NULL_A) and report["analysis_role"] == "confirmatory"
    folds = [tmp_path / "f1.tsv", tmp_path / "f2.tsv"]
    ablation, refitted = {"gate": "1d_only"}, {"null": NULL_B}
    for number, changes in enumerate(((ablation, ablation), ({}, ablation), (ablation, {}), (refitted, refitted), ({}, refitted))):
        for path, own in zip(folds, changes):
            record_beside(path, **own)
        for role in ("confirmatory", "exploratory"):
            with pytest.raises(ValueError, match="CALLER_MISMATCH"):
                project.query("two-fold", f"bad{number}{role}", role=role)
        if changes[0]:
            with pytest.raises(ValueError, match="CALLER_MISMATCH"):
                project.query("single", f"bad{number}")
    assert not list(tmp_path.glob("bad*"))


def test_calibration_pairs_and_dense_tracks_share_one_caller(scored_project, tmp_path):
    project, _ = scored_project
    null = tmp_path / "null"
    for number, path in enumerate((null / "C03.tsv", null / "C03.dense.tsv.gz")):
        for own in ({"gate": "1d_only"}, {"null": NULL_B}):
            record_beside(path, **own)
            with pytest.raises(ValueError, match="CALLER_MISMATCH"):
                calibrate(project, f"mixed{number}.json")
        record_beside(path)
    eg.run_record_path(null / "C03.tsv").unlink()
    with pytest.raises(ValueError, match="needs the .ebmg.json record"):
        calibrate(project, "unknown.json")


def test_a_record_must_describe_its_table_and_flags_may_replace_it(scored_project, tmp_path):
    project, with_options = scored_project
    (tmp_path / "null.json").write_text("{}")
    declared = kb.sha256(tmp_path / "null.json")
    for path in [*(tmp_path / "null").glob("*.tsv"), *(tmp_path / "null").glob("*.dense.tsv.gz")]:
        record_beside(path, null=declared)
    calibrate(project, "cal.json")
    f1 = tmp_path / "f1.tsv"
    record_beside(f1, null=declared)
    for path in (f1, tmp_path / "f2.tsv"):
        path.write_text(path.read_text() + "\n")
    with_options("--score-column", "locus_score")
    with pytest.raises(ValueError, match="does not describe"):
        project.query("single", "stale")
    for fold in (1, 2):
        eg.run_record_path(tmp_path / f"f{fold}.tsv").unlink()
    with pytest.raises(ValueError, match="needs the .ebmg.json record"):
        project.query("two-fold", "bare")
    flags = ("--score-column", "locus_score", "--null-params-json", tmp_path / "null.json", "--gate-mode")
    with_options(*flags, "1d_only")
    with pytest.raises(ValueError, match="CALLER_MISMATCH"):
        project.query("two-fold", "declared_other")
    with_options(*flags, "ebmg")
    assert project.query("two-fold", "declared")[1]["null_params_sha256"] == declared
    record_beside(f1)
    with pytest.raises(ValueError, match="CALLER_MISMATCH"):           # a flag cannot overrule a record
        project.query("two-fold", "overruled")


def test_calibration_and_query_share_the_score_column(tmp_path, monkeypatch):
    monkeypatch.setattr(lf, "git_state", lambda: {"commit": "c0ffee", "uncommitted_changes": False})
    project = Project(tmp_path)
    for path in [*(tmp_path / "null").glob("*.tsv"), tmp_path / "f1.tsv", tmp_path / "f2.tsv"]:
        table = pd.read_csv(path, sep="\t")
        table.assign(locus_score=10 * table["delta_bs"].abs()).to_csv(path, sep="\t", index=False)
        record_beside(path)
    for path in (tmp_path / "null").glob("*.dense.tsv.gz"):
        record_beside(path)
    with pytest.raises(ValueError, match="missing columns: locus_score"):
        calibrate(project, "early.json")                    # the dense track is still |delta_bs|
    for path in (tmp_path / "null").glob("*.dense.tsv.gz"):
        pd.read_csv(path, sep="\t").rename(columns={"abs_delta_bs": "locus_score"}).to_csv(path, sep="\t", index=False)
        record_beside(path)
    calibration = calibrate(project, "cal.json")
    assert calibration["score_column"] == "locus_score" and calibration["B"] == 21
    with pytest.raises(ValueError, match="calibrated with --score-column locus_score, not None"):
        project.query("two-fold", "plain")
    original = lf.main
    monkeypatch.setattr(lf, "main", lambda arguments: original([*arguments, "--score-column", "locus_score"]))
    table, report = project.query("two-fold", "scored")
    assert report["score_column"] == "locus_score" and report["n_confirmed_loci"] == 2
    assert table["score_1"].max() == 50


def calibrate(project, out):
    root = project.root
    lf.main([str(v) for v in ("calibrate", "--null-manifest", root / "manifest.tsv", "--null-pairs", root / "pairs.tsv",
             *project.common(), "--exclude-accessions", "Q,R", "--target-cis", 300_000_000, "--out", root / out,
             "--score-column", "locus_score")])
    return json.loads((root / out).read_text())


# ── workflow ─────────────────────────────────────────────────────────────────

def workflow_config(tmp_path, annotate=False, **is_change):
    config = yaml.safe_load((REPO / "config/config.yaml").read_text())
    config["locus_heatmap"]["enabled"] = False
    if not annotate:
        config["tad"]["enabled"] = config["is_boundary_annotation"]["enabled"] = False
    (tmp_path / "null.json").touch()
    config["is_change"].update(is_change)
    return config


def v3_section(tmp_path, **more):
    return dict(caller_mode=eg.CALLER_V3, ebmg_gls={"null_params_json": str(tmp_path / "null.json"), **more})


def command_of(text, option="--candidate-regions"):
    """The printed command of rule call_is_change_loci."""
    return next(block for block in text.split("set -euo pipefail") if "call_is_change_loci.py" in block and option in block)


def test_the_workflow_keeps_caller_v2_as_it_was(plan, tmp_path):
    code, rules, text = plan(workflow_config(tmp_path), "all")
    assert code == 0, text
    assert {"call_is_change_loci", "plot_is_change_loci"} <= rules and ".ebmg.json" not in text
    command = command_of(text)
    assert re.search(r'--out-masked "[^"]+" \\\n +--log "', command), command
    assert not any(option in command for option in ("--caller-mode", "--samples", "--meltron-tables", "--allow-terminal"))
    code, _, explicit = plan(workflow_config(tmp_path, caller_mode=eg.CALLER_V2), "all")
    assert code == 0 and command_of(explicit).split(">>")[0] == command.split(">>")[0]


def test_the_workflow_runs_caller_v3(plan, tmp_path):
    code, rules, text = plan(workflow_config(tmp_path, **v3_section(tmp_path)), "all")
    assert code == 0, text
    assert "call_is_change_loci" in rules and "plot_is_change_loci" not in rules and "figures/manifest.tsv" not in text
    command = command_of(text)
    tables = re.search(r"--meltron-tables (.+?) \\\n", command)[1].split()
    assert [re.search(r"/(w\d+)/", path)[1] for path in tables] == ["w25", "w50", "w75", "w100", "w125"]
    assert "--caller-mode v3_ebmg_gls" in command and "--gate-mode ebmg" in command
    assert f"--null-params-json {tmp_path / 'null.json'}" in command and "--samples H1398 L134" in command
    assert "config/benchmark_sample_units.tsv" in command and "--out-20kb" not in command
    assert "H1398_vs_L134_is_change_loci.ebmg.json" in text


def test_optional_outputs_and_the_terminal_exception_reach_the_caller(plan, tmp_path):
    section = v3_section(tmp_path, gate_mode="1d_only", write_20kb=True)
    code, _, text = plan(workflow_config(tmp_path, allow_terminal_end_mismatch=True, **section), "all")
    assert code == 0, text
    command = command_of(text)
    for option in ("--gate-mode 1d_only", "--out-20kb ", "--out-evaluable-20kb ", "--allow-terminal-end-mismatch"):
        assert option in command
    assert "H1398_vs_L134_is_change_20kb.ebmg.json" in text


def test_annotation_follows_caller_v3_but_plots_and_permutation_do_not(plan, tmp_path):
    config = workflow_config(tmp_path, annotate=True, **v3_section(tmp_path))
    code, rules, text = plan(config, "all")
    assert code == 0, text
    assert "annotate_is_change_boundaries" in rules and "plot_is_change_loci" not in rules
    config["is_boundary_annotation"]["permutation"]["enabled"] = True
    code, _, text = plan(config, "all")
    assert code != 0 and "outside the candidate regions" in text


def test_a_v3_workflow_without_null_parameters_does_not_start(plan, tmp_path):
    code, _, text = plan(workflow_config(tmp_path, caller_mode=eg.CALLER_V3), "all")
    assert code != 0 and "needs is_change.ebmg_gls.null_params_json" in text


def test_the_20kb_switch_must_be_boolean():
    section = {"caller_mode": eg.CALLER_V3, "ebmg_gls": {"write_20kb": "yes"}}
    with pytest.raises(ValueError, match="write_20kb"):
        eg.parse_caller_settings({"is_change": section})
