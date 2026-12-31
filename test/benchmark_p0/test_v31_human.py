"""Checks of the human gate driver of caller v3.1 on tiny tables; no cooler, and a fake dsub."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))

from benchmark import run_pilot, v31_human as v31  # noqa: E402

SIZES = {"chr1": 60_000_000}
ARCHIVE = v31.OUTPUTS / "confirm_v1_1_6"
COMMIT = "c" * 40
AUTOSOMES_19 = [c for c in v31.CHROMS if c not in ("chr9", "chr22")]


def u1_cases(lost=()):
    return [{"sample": s, "chrom": c, "converged": f"{s}/{c}" not in lost, "nan_weight_status": "PASS"} for s, c in v31.U1_CASES]


def u1_root(root, lost=(), **changes):
    """An output folder of gate U1 with the preflight record of the given cases; ``changes`` tamper with it."""
    root.mkdir(parents=True, exist_ok=True)
    (root / "code_provenance.json").write_text(json.dumps({"commit": COMMIT, "uncommitted_changes": False}))
    cases = u1_cases(lost)
    tier, chroms = v31.decide_tier(cases)
    v31.write_json(root / v31.U1_PREFLIGHT, {
        "commit": COMMIT, "tier": tier, "chromosomes": chroms, "excluded": [c for c in v31.CHROMS if c not in chroms],
        "max_iters": 5000, "target_cis": 110_000_000, "seed": v31.U1_SEED, "cases": cases, **changes})
    return root


def peaks(z, start=0, **extra):
    n = len(z)
    return pd.DataFrame({"chrom": "chr1", "summit": (np.arange(n) + start) * 4000.0, "refinement_direction": "peak",
                         "z_1d": np.array(z, float), **extra})


def split_peaks(old, lost, reason="NEAR_GAP_CORE"):
    return old.drop(index=lost), old.loc[lost].assign(exclusion_reason=reason)


def test_r1_passes_when_every_peak_is_kept_or_explained():
    old = peaks([5, 4, 3])
    result = v31.compare_peaks(old, *split_peaks(old, [1]))
    assert result["pass"] and (result["kept"], result["excluded"]) == (2, 1)


@pytest.mark.parametrize("change", ["moved score", "lost", "new", "no reason", "direction"])
def test_r1_fails_on_any_other_difference(change):
    old = peaks([5, 4, 3])
    kept, excluded = split_peaks(old, [1])
    if change == "moved score":
        kept = kept.assign(z_1d=kept["z_1d"] + 1e-6)
    elif change == "lost":
        kept = kept.iloc[1:]
    elif change == "new":
        kept = pd.concat([kept, peaks([9], start=50)])
    elif change == "no reason":
        excluded = excluded.assign(exclusion_reason="")
    else:
        kept = kept.assign(refinement_direction="valley")
    assert not v31.compare_peaks(old, kept, excluded)["pass"]


def test_r1_ignores_broad_shifts():
    old = peaks([5, 4])
    broad = pd.DataFrame({"chrom": ["chr1"], "summit": [np.nan], "refinement_direction": [np.nan], "z_1d": [np.nan]})
    kept, excluded = split_peaks(old, [1])
    assert v31.compare_peaks(pd.concat([old, broad, broad]), pd.concat([kept, broad]), excluded)["pass"]


def null_table(n_calls, units=3000):
    space = pd.DataFrame({"chrom": "chr1", "start": np.arange(units) * 20000}).assign(end=lambda t: t["start"] + 20000)
    at = np.arange(n_calls + 5) * 37 % units
    return pd.DataFrame({"chrom": "chr1", "start": at * 20000, "pvalue": np.nan,
                         "called_default": np.arange(n_calls + 5) < n_calls}), space


def test_null_rate_is_judged_on_the_exact_point_and_reports_the_interval():
    calls, units = null_table(30)
    result = v31.null_call_rate(calls, units, SIZES, 0.010)
    assert result["pass"] and result["value"] == 30 / 3000 and result["ci_low"] <= 0.010 < result["ci_high"]
    assert not result["ci_excludes_excess"]
    assert not v31.null_call_rate(*null_table(31), SIZES, 0.010)["pass"]


def test_null_rate_refuses_a_call_outside_the_units():
    calls, units = null_table(30)
    with pytest.raises(ValueError, match="outside"):
        v31.null_call_rate(calls, units.iloc[1:], SIZES, 0.010)


def gap_rows(**changes):
    """One passing row per tier; ``changes`` maps a tier to (observed, expected, lower bound)."""
    parts = [f"{tier}.{side}" for tier in ("G3_raw_zero", "G4_ice_nan") for side in ("A_only", "B_only", "both")]
    rows = {tier: (10, 10.0, 0.6) for tier in (*v31.PRIMARY_TIERS, *parts)} | changes
    return pd.DataFrame([(tier, *own, "unified_20kb") for tier, own in rows.items()],
                        columns=["tier", "observed", "expected", "obs_exp_ci_low", "track"])


@pytest.mark.parametrize("observed, expected, low, verdict", [
    (4, 10, 0.4, "pass"), (20, 10, 1.5, "pass"), (20, 10, 1.51, "fail"),
    (0, 10, 0.0, "pass_zero_hits"), (0, 1.2, np.nan, "pass_zero_hits"), (0, 0, np.nan, "pass_zero_hits"),
    (1, 1.2, np.nan, "undecidable")])
def test_r5_in_a_primary_tier(observed, expected, low, verdict):
    rows = v31.judge_gaps(gap_rows(G1_sequence=(observed, expected, low)))
    assert rows.set_index("tier").loc["G1_sequence", "verdict"] == verdict
    assert v31.gap_verdict(rows)[0] == ("pass" if verdict.startswith("pass") else verdict)


@pytest.mark.parametrize("own", [(30, 10.0, 2.0), (2, 1.0, np.nan)])
def test_r5_lists_the_parts_of_a_tier_but_does_not_judge_them(own):
    rows = v31.judge_gaps(gap_rows(**{"G4_ice_nan.A_only": own}))
    assert rows["verdict"].isin(["fail", "undecidable"]).sum() == 1 and len(rows) == 11
    assert v31.gap_verdict(rows) == ("pass", {"pass": 5})


def test_r5_ignores_the_native_track_and_needs_every_primary_tier():
    native = gap_rows(G4_ice_nan=(30, 10.0, 2.0)).assign(track="native_4kb")
    assert v31.gap_verdict(v31.judge_gaps(pd.concat([gap_rows(), native])))[0] == "pass"
    with pytest.raises(ValueError, match="G4_ice_nan"):
        v31.gap_verdict(v31.judge_gaps(gap_rows().query("tier != 'G4_ice_nan'")))


def test_r5_judges_the_tiers_of_the_contract():
    from benchmark.contract import load_contract
    assert load_contract()["v3_1_validation"]["gate_R"]["R5_rule"]["primary_tiers"] == list(v31.PRIMARY_TIERS)


def test_external_data_come_from_the_project_of_the_archive(tmp_path):
    archive = tmp_path / "p/outputs/archive"
    gate = v31.Gate("R", tmp_path / "elsewhere/new", archive)
    assert gate.external == tmp_path / "p/data/benchmark_external/hg38" and gate.raw("K562_bio1").startswith(f"{gate.external}/K562.")
    arguments = ["prepare", "R", "--root", str(tmp_path / "elsewhere/new"), "--archive", str(archive)]
    with pytest.raises(SystemExit, match="gap.txt.gz.*HCT116_CTCF.*--external"):
        v31.main(arguments)
    assert not gate.out.exists()
    other = v31.Gate("R", tmp_path / "elsewhere/new", archive, tmp_path / "hg38")
    other.external.mkdir()
    samples = {s for pair in (*v31.TUNING.values(), *v31.QUERIES["R"].values()) for s in pair}
    for name in (*v31.ANNOTATION, "HCT116_CTCF.x.narrowPeak.gz", "HCT116_RAD21.x.narrowPeak.gz",
                 *(Path(other.raw(s).split("::")[0]).name for s in samples)):
        (other.external / name).touch()
    other.check_external()


@pytest.mark.parametrize("step", ["prepare", "caller", "cells", "evaluate"])
@pytest.mark.parametrize("state", [{"commit": None, "uncommitted_changes": None}, {"commit": "a" * 40, "uncommitted_changes": True}])
def test_no_step_runs_without_a_clean_commit(tmp_path, monkeypatch, step, state):
    import code_provenance
    monkeypatch.setattr(code_provenance, "git_state", lambda: state)
    monkeypatch.setattr(v31.Gate, "check_external", lambda self: None)
    with pytest.raises(SystemExit, match="no clean commit"):
        v31.main([step, "R", "--root", str(tmp_path / "new"), "--archive", str(tmp_path / "p/outputs/archive")])
    assert not (tmp_path / "new").exists()


@pytest.fixture
def frozen(tmp_path):
    """A frozen copy of the shell driver with a fake dsub and hostname; it finds ROOT from its own place."""
    root, tools = tmp_path / "new", tmp_path / "bin"
    for folder in (root / "code/scripts/benchmark", root / "driver", root / "logs", tools):
        folder.mkdir(parents=True)
    (root / "code_provenance.json").write_text("{}")
    (root / "driver/env.sh").touch()
    script = shutil.copy(REPO / "scripts/benchmark/v31_human.sh", root / "code/scripts/benchmark")
    for name, text in (("dsub", f'printf "%s\\n" "$@" > {tmp_path}/dsub.args; echo "Submit job <4242> successfully."'),
                       ("hostname", "echo cli-test")):
        (tools / name).write_text(f"#!/bin/bash\n{text}\n")
        (tools / name).chmod(0o755)
    env = {**os.environ, "PATH": f"{tools}:{os.environ['PATH']}"}
    env.pop("ROOT", None)
    return root, lambda step: subprocess.run(["bash", str(script), step], env=env, capture_output=True, text=True)


@pytest.mark.parametrize("name", ["R", "U1"])
def test_a_gate_refuses_the_login_node(frozen, name):
    result = frozen[1](name)
    assert result.returncode == 2 and "compute nodes only" in result.stderr


def test_r_submit_sends_one_job_and_leaves_the_u1_chain_free(frozen, tmp_path):
    root, run = frozen
    result = run("r-submit")
    assert result.returncode == 0, result.stderr
    sent = (tmp_path / "dsub.args").read_text().split("\n")[:-1]
    assert sent[-3:] == ["bash", f"{root}/code/scripts/benchmark/v31_human.sh", "R"] and "cpu=48,mem=240000MB" in sent and "-D" not in sent
    assert sent[sent.index("-o") + 1] == f"{root}/logs/R_gate_%J.out" and sent[sent.index("-e") + 1] == f"{root}/logs/R_gate_%J.err"
    assert (root / "gate_R.job.tsv").read_text() == "R_gate\t4242\n" and not (root / "chain.tsv").exists()
    assert run("r-submit").returncode == 2


def test_two_fold_difference_of_equal_and_shifted_arms():
    rng = np.random.default_rng(1)
    chrom, position, value = np.repeat("chr1", 80), rng.integers(0, 6e7, 80), rng.normal(size=80)
    fold = (chrom, position, value)
    same = v31.two_fold([[fold, fold], [fold, fold]], SIZES)
    assert same["value"] == same["ci_low"] == same["ci_high"] == 0
    shifted = v31.two_fold([[(chrom, position, value + .3), fold], [fold, fold]], SIZES)
    assert np.isclose(shifted["value"], .15) and np.isclose(shifted["ci_low"], .15)


@pytest.mark.parametrize("kept", ["confirm_v1_1_6", "v3_1_human", "v3_1_human_v1_2_1", "v3_1_u2_mouse_v1_2_1", "v3_1_human_v1_2_3"])
def test_the_default_output_is_new_and_the_kept_folders_are_refused(tmp_path, kept):
    assert v31.DEFAULT_ROOT == v31.OUTPUTS / "v3_1_human_v1_2_4" and kept in v31.KEPT_FOLDERS
    shell = (REPO / "scripts/benchmark/v31_human.sh").read_text()
    assert "ROOT=${ROOT:-$PROJECT/outputs/v3_1_human_v1_2_4}" in shell
    for root in (v31.OUTPUTS / kept, v31.OUTPUTS / kept / "again"):
        with pytest.raises(ValueError, match="only read"):
            v31.Gate("R", root, tmp_path / "archive")


def qc_report(folder, which, status="pass", decay=0.1, pair="P", **changes):
    """A QC report of one pair and its manifest, on real files."""
    import pair_qc
    from benchmark.contract import load_contract
    from knn_background import sha256
    folder.mkdir(parents=True, exist_ok=True)
    for side in "ab":
        (folder / f"{which}_{side}.cool").write_text(f"{which}{side}")
    pd.DataFrame([{"pair_id": pair, **{f"cool_{side}": folder / f"{which}_{side}.cool" for side in "ab"}}]
                 ).to_csv(folder / f"{which}.manifest.tsv", sep="\t", index=False)
    record = {"schema": pair_qc.SCHEMA, "contact_metric": pair_qc.CONTACT_METRIC,
              "limits": load_contract()["v3_1_validation"]["pair_qc"]["limits"],
              "pairs": {pair: {"status": status, "reasons": [] if status == "pass" else [f"decay_log2 = {decay} exceeds 0.65"],
                              "metrics": {"decay_log2": decay},
                              "matrices": {side: [sha256(folder / f"{which}_{side}.cool")] for side in "ab"}}}, **changes}
    (folder / f"pair_qc.{which}.json").write_text(json.dumps(record))


@pytest.mark.parametrize("name", ["R", "U1"])
@pytest.mark.parametrize("which", ["tuning", "null"])
def test_a_tuning_or_null_pair_that_fails_stops_before_fit_and_calls(name, which, tmp_path, monkeypatch):
    gate, ran = v31.Gate(name, tmp_path / "p/outputs/new", tmp_path / "p/outputs/archive"), []

    def fake(commands, folder, tolerate=False):
        ran.extend(commands)
        if "qc_null" in commands:
            for own in ("tuning", "null"):
                qc_report(gate.out, own, *(("fail", 0.7) if own == which else ()))
        return []
    monkeypatch.setattr(v31, "run_all", fake)
    with pytest.raises(ValueError, match=r"ERROR\[PAIR_QC\] P: fail"):
        v31.caller(gate)
    assert sorted(ran) == ["qc_null", "qc_tuning"]


def test_a_null_report_with_other_limits_or_raw_counts_is_refused(tmp_path):
    qc_report(tmp_path, "null")
    v31.check_pair_qc(tmp_path, "null")
    qc_report(tmp_path, "null", limits={"max_decay_log2": 0.5})
    with pytest.raises(ValueError, match="other limits"):
        v31.check_pair_qc(tmp_path, "null")
    qc_report(tmp_path, "null", contact_metric=None)
    with pytest.raises(ValueError, match="contact_metric"):
        v31.check_pair_qc(tmp_path, "null")


@pytest.mark.parametrize("name", ["null", "NA", "nan"])
def test_a_pair_called_null_is_a_name(tmp_path, name):
    qc_report(tmp_path, "null", pair=name)
    v31.check_pair_qc(tmp_path, "null")
    qc_report(tmp_path, "null", "fail", 0.7, pair=name)
    with pytest.raises(ValueError, match=rf"ERROR\[PAIR_QC\] {name}: fail \(decay_log2 = 0.7"):
        v31.check_pair_qc(tmp_path, "null")


def test_run_all_names_the_logs_of_failed_commands(tmp_path):
    commands = {"good": ["true"], "bad": ["false"]}
    assert v31.run_all(commands, tmp_path, tolerate=True) == ["bad"]
    with pytest.raises(SystemExit, match="failed, see .*bad.log"):
        v31.run_all(commands, tmp_path)


def test_output_may_not_lie_in_the_archive(tmp_path):
    for inside in ("archive", "archive/new"):
        with pytest.raises(ValueError, match="archive"):
            v31.Gate("R", tmp_path / inside, tmp_path / "archive")


@pytest.mark.parametrize("name, lost, chroms", [("R", (), v31.CHROMS), ("R", ("HAP1_bio3/chr22",), v31.CHROMS),
                                               ("U1", (), v31.CHROMS), ("U1", ("HAP1_bio3/chr22",), AUTOSOMES_19)])
def test_commands_match_the_command_lines_they_call(name, lost, chroms, tmp_path, monkeypatch):
    import call_is_change_loci as call
    gate = v31.Gate(name, u1_root(tmp_path / "p/outputs/new", lost), tmp_path / "p/outputs/archive")
    tuning, null = v31.manifest_rows(gate)          # every sample of the gate has the same chromosomes
    listed = [[Path(path).name.split("__")[1].removesuffix("_iced.cool") for path in row[side].split(",")]
              for row in tuning + null for side in ("cool_a", "cool_b")]
    assert listed == [chroms] * len(listed) and len(listed) == 2 * (3 + (1 if name == "R" else 2))
    for split in gate.queries:
        for arm in (v31.V31, v31.V3):
            command = [str(part) for part in v31.call_command(gate, split, arm)]
            monkeypatch.setattr(sys, "argv", command[1:])
            args = call.parse_args()
            assert (args.target_cis == v31.TARGETS[name]) == (arm == v31.V31) and len(args.cool_a) == len(args.cool_b) == len(chroms)
        args = run_pilot.parse_args([str(part) for part in v31.cell_command(gate, split, "abc")[2:]])
        assert args.target_depth == v31.TARGETS[name] and args.chrom == chroms and args.balance_max_iters == (5000 if name == "U1" else None) and args.tools == ["SNAP-HiC-Diff"]
    outputs = [str(part) for split in gate.queries for part in v31.call_command(gate, split) if "is_change_loci.tsv" in str(part)]
    assert outputs and all(path.startswith(str(gate.out)) for path in outputs)


def test_the_log_of_an_evaluation_shows_no_result(tmp_path, capsys):
    v31.write_verdict([{"check": "R3", "split": "null", "verdict": "SECRET", "n": 987654}], tmp_path / "verdict.tsv")
    shown = capsys.readouterr().out
    assert "SECRET" in (tmp_path / "verdict.tsv").read_text()
    assert shown == f"evaluation finished: 1 rows in {tmp_path / 'verdict.tsv'}\n"


@pytest.mark.parametrize("name", ["R", "U1"])
def test_evaluation_stops_without_finished_matched_matrices(name, tmp_path):
    gate = v31.Gate(name, u1_root(tmp_path / "p/outputs/new"), tmp_path / "p/outputs/archive")
    with pytest.raises(ValueError, match=r"ERROR\[MATCHED_DEPTH\]"):
        v31.evaluate(gate, 1)
    assert not (gate.out / "evaluation").exists()


def test_the_cells_of_a_gate_job_fit_its_cores():
    assert max(map(len, v31.QUERIES.values())) * v31.TOOL_CPUS <= v31.GATE_CPUS
    assert f"\nGATE_CPUS={v31.GATE_CPUS}" in (REPO / "scripts/benchmark/v31_human.sh").read_text()


def test_the_driver_uses_the_pairs_of_the_contract():
    from benchmark.contract import load_contract
    gate = load_contract()["v3_1_validation"]["gate_U1"]
    joined = [f"{a}_{b.rsplit('_', 1)[1]}" for a, b in v31.QUERIES["U1"].values()]
    assert joined == gate["pairs"] and v31.TARGETS["U1"] == gate["cis_contacts"]
    pairs = pd.read_csv(REPO / "config/human_tuning_null_pairs.tsv", sep="\t")
    assert {row.pair_id: (row.sample_a, row.sample_b) for row in pairs.itertuples()} == v31.TUNING


# ── chromosomes and convergence of gate U1 ───────────────────────────────────

def test_the_tier_follows_from_the_five_cases_alone():
    assert v31.decide_tier(u1_cases()) == (1, v31.CHROMS) and len(v31.CHROMS) == 21 and len(AUTOSOMES_19) == 19
    for case in ("/".join(own) for own in v31.U1_CASES):          # one case is enough, whichever it is
        assert v31.decide_tier(u1_cases([case])) == (2, AUTOSOMES_19) == v31.decide_tier(u1_cases([case])[::-1])


@pytest.mark.parametrize("change, message", [
    (lambda cases: cases[1:], "U1_PREFLIGHT"), (lambda cases: [*cases, cases[0]], "U1_PREFLIGHT"),
    (lambda cases: [*cases[1:], {**cases[0], "chrom": "chr1"}], "U1_PREFLIGHT"),
    (lambda cases: [*cases[1:], {**cases[0], "converged": None}], "U1_PREFLIGHT"),
    (lambda cases: [*cases[1:], {**cases[0], "nan_weight_status": "FAIL"}], "NAN_WEIGHT_GROWTH.*K562_bio1/chr9")])
def test_an_incomplete_preflight_or_lost_bins_give_no_tier(change, message):
    with pytest.raises(ValueError, match=message):
        v31.decide_tier(change(u1_cases()))


@pytest.mark.parametrize("changes", [{"tier": 2}, {"chromosomes": AUTOSOMES_19}, {"max_iters": 500}, {"target_cis": 1}, {"seed": 1},
                                     {"commit": "d" * 40}, {"commit": None}])
def test_a_preflight_that_does_not_fit_the_run_is_refused(tmp_path, changes):
    assert v31.read_preflight(u1_root(tmp_path))["tier"] == 1
    with pytest.raises(ValueError, match=f"does not fit this run: {next(iter(changes))}"):
        v31.read_preflight(u1_root(tmp_path, **changes))


def test_gate_u1_has_no_chromosomes_before_its_preflight(tmp_path):
    root, archive = tmp_path / "p/outputs/new", tmp_path / "p/outputs/archive"
    with pytest.raises(ValueError, match=r"ERROR\[U1_PREFLIGHT\].*is missing"):
        v31.Gate("U1", root, archive).chroms
    assert v31.Gate("R", root, archive).chroms == v31.CHROMS
    record = v31.chromosome_record(v31.Gate("U1", u1_root(root, ["K562_bio2/chr9"]), archive))
    assert (record["tier"], record["excluded"], record["chromosomes"]) == (2, ["chr9", "chr22"], AUTOSOMES_19)


@pytest.mark.parametrize("resolution", [4000, 20000])
@pytest.mark.parametrize("side", ["A", "B"])
def test_evaluation_of_u1_stops_when_a_matched_matrix_did_not_converge(tmp_path, monkeypatch, side, resolution):
    from benchmark import cis_depth
    gate = v31.Gate("U1", u1_root(tmp_path / "p/outputs/new", ["K562_bio1/chr9"]), tmp_path / "p/outputs/archive")
    for split, samples in gate.queries.items():
        folder = v31.matched_folder(gate, split)
        folder.mkdir(parents=True)
        for name in "AB":
            (folder / f"{name}.mcool").touch()
        (folder / "depth.json").write_text(json.dumps({
            "target": 110_000_000, "chroms": gate.chroms, "inputs": dict(zip("AB", map(gate.raw, samples))),
            "output": {"A": {}, "B": {}}, "depth_match_scope": "genome_wide"}))
    last, bad = list(gate.queries)[-1], f"{side}.mcool::resolutions/{resolution}"
    monkeypatch.setattr(cis_depth, "converged", lambda uri: not (f"/{last}/" in uri and uri.endswith(bad)))
    with pytest.raises(ValueError, match=rf"ERROR\[ICE_NOT_CONVERGED\].*{last}.*: {side}.mcool at {resolution} bp$"):
        v31.evaluate(gate, 1)
    assert not (gate.out / "evaluation").exists()
    monkeypatch.setattr(cis_depth, "converged", lambda uri: True)
    with pytest.raises(FileNotFoundError, match="chrom.sizes"):      # past the check, and no further in this test
        v31.evaluate(gate, 1)


@pytest.mark.parametrize("stuck, tier", [((), 1), (("HAP1_bio2__chr22",), 2)])
def test_the_preflight_balances_the_five_cases_and_writes_the_tier(tmp_path, monkeypatch, stuck, tier):
    """The whole step on tiny libraries; only the balancing program is replaced."""
    import cooler
    import h5py
    import thin_cool
    root, external = u1_root(tmp_path / "p/outputs/new"), tmp_path / "hg38"
    (root / v31.U1_PREFLIGHT).unlink()
    external.mkdir()
    gate = v31.Gate("U1", root, tmp_path / "p/outputs/archive", external)
    bins = cooler.binnify(pd.Series({f"chr{c}": 80_000 for c in (*range(1, 23), "X", "Y")}), 4000)
    first = np.repeat(np.arange(24) * 20, 210)
    i, j = np.triu_indices(20)
    pixels = pd.DataFrame({"bin1_id": first + np.tile(i, 24), "bin2_id": first + np.tile(j, 24), "count": 40})
    for sample in {sample for sample, _ in v31.U1_CASES}:
        cooler.create_cooler(gate.raw(sample), bins, pixels, ordered=True, dtypes={"count": "int32"})
    calls = tmp_path / "calls"
    calls.mkdir()

    def balance(path, threads, tmpdir, max_iters=500):
        with h5py.File(path, "r+") as handle:
            handle["bins"].create_dataset("weight", data=np.ones(20))
            handle["bins/weight"].attrs["converged"] = not any(name in str(path) for name in stuck)
        (calls / Path(path).name).write_text(str(max_iters))
    monkeypatch.setattr(thin_cool, "run_balance", balance)
    monkeypatch.setitem(v31.TARGETS, "U1", 100_000)
    monkeypatch.setattr(v31, "clean_commit", lambda: COMMIT)
    v31.preflight(gate, 2)
    record = v31.read_preflight(root)
    assert record["tier"] == tier and gate.chroms == (v31.CHROMS if tier == 1 else AUTOSOMES_19)
    assert set(record["raw_cis_contacts"].values()) == {24 * 210 * 40}
    assert {path.name: path.read_text() for path in calls.iterdir()} == {f"{s}__{c}_iced.cool": "5000" for s, c in v31.U1_CASES}
    assert all(abs(own["cis_contacts"] / (100_000 / 24) - 1) < .1 for own in record["cases"])
    assert not list(root.glob(".u1_preflight-*"))
    with pytest.raises(SystemExit, match="never overwritten"):
        v31.preflight(gate, 2)
    with pytest.raises(SystemExit, match="only gate U1"):
        v31.preflight(v31.Gate("R", root, tmp_path / "p/outputs/archive"), 2)


def test_the_preflight_is_one_job_of_16_cores_and_refuses_the_login_node(frozen, tmp_path):
    root, run = frozen
    result = run("preflight")
    assert result.returncode == 2 and "compute nodes only" in result.stderr
    result = run("preflight-submit")
    assert result.returncode == 0, result.stderr
    sent = (tmp_path / "dsub.args").read_text().split("\n")[:-1]
    assert sent[-3:] == ["bash", f"{root}/code/scripts/benchmark/v31_human.sh", "preflight"] and "cpu=16,mem=80000MB" in sent
    assert (root / "u1_preflight.job.tsv").read_text() == "U1_preflight\t4242\n" and not (root / "chain.tsv").exists()
    assert run("preflight-submit").returncode == 2


def test_the_u1_chain_needs_a_valid_preflight(frozen, tmp_path):
    root, run = frozen
    python = tmp_path / "env/bin/python"
    python.parent.mkdir(parents=True)
    python.write_text(f'#!/bin/bash\nexec {sys.executable} "$@"\n')
    python.chmod(0o755)
    (root / "driver/env.sh").write_text(f"export SNAPENV={tmp_path}/env\n")
    (root / "driver/human.py").write_text(
        f"import sys\nsys.path.insert(0, {str(REPO / 'scripts')!r})\nfrom benchmark import v31_human as v31\n"
        f"CHROMS = v31.read_preflight({str(root)!r})['chromosomes']\n")
    result = run("u1-chain")
    assert result.returncode == 2 and "needs a valid u1_preflight.json" in result.stderr
    u1_root(root, max_iters=500)
    assert run("u1-chain").returncode == 2 and not (tmp_path / "dsub.args").exists() and not (root / "chain.tsv").exists()
    u1_root(root, ["K562_bio1/chr9"])
    result = run("u1-chain")
    assert result.returncode == 0 and "U1 uses 19 chromosomes" in result.stderr, result.stderr
    names = [line.split("\t")[0] for line in (root / "chain.tsv").read_text().splitlines()]
    assert len(names) == 27 and names[-1] == "U1_gate" and sum(name.startswith("U1_thin_") for name in names) == 10


@pytest.mark.skipif(not (ARCHIVE / "driver/env.sh").is_file(), reason="the archived drivers are not on this machine")
def test_freeze_gives_the_u1_drivers_the_iterations_and_chromosomes_of_the_preflight(tmp_path):
    root, repo, tools = tmp_path / "frozen", tmp_path / "repo", tmp_path / "bin"
    for folder in (repo / "scripts/benchmark", tools):
        folder.mkdir(parents=True)
    script = shutil.copy(REPO / "scripts/benchmark/v31_human.sh", repo / "scripts/benchmark")
    (tools / "git").write_text(f'#!/bin/bash\ncase "$3" in archive) tar -C {REPO} -c scripts config docs ;; '
                               f'rev-parse) echo {COMMIT} ;; status) ;; *) exit 9 ;; esac\n')       # compute nodes have no git
    (tools / "git").chmod(0o755)
    env = {**os.environ, "PATH": f"{tools}:{os.environ['PATH']}", "ROOT": str(root), "ARCHIVE": str(ARCHIVE),
           "PYTHONDONTWRITEBYTECODE": "1"}
    result = subprocess.run(["bash", str(script), "freeze"], env=env, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    code = "import human_thin as t; print(len(t.CHROMS), t.MAX_ITERS)"
    imported = lambda: subprocess.run([sys.executable, "-c", code, "K562_bio1", "1"], cwd=root / "driver", env=env, capture_output=True, text=True)
    assert "is missing" in imported().stderr
    for lost, shown in (((), "21 5000"), (("HAP1_bio2/chr9",), "19 5000")):
        u1_root(root, lost)
        result = imported()
        assert result.stdout.strip() == shown, result.stderr
    text = (root / "driver/human_thin.py").read_text()
    assert "t.run_balance(iced, 1, work, max_iters=MAX_ITERS)" in text and text.count("run_balance(") == 1
    assert not (root / "gate_U1").exists()
