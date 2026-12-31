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
    script = shutil.copy(REPO / "scripts/benchmark/v31_human.sh", root / "code/scripts/benchmark")
    for name, text in (("dsub", f'printf "%s\\n" "$@" > {tmp_path}/dsub.args; echo "Submit job <4242> successfully."'),
                       ("hostname", "echo cli-test")):
        (tools / name).write_text(f"#!/bin/bash\n{text}\n")
        (tools / name).chmod(0o755)
    env = {**os.environ, "PATH": f"{tools}:{os.environ['PATH']}"}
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


def test_the_default_output_is_new_and_the_stopped_run_is_refused(tmp_path):
    assert v31.DEFAULT_ROOT == v31.OUTPUTS / "v3_1_human_v1_2_1" != v31.STOPPED_ROOT == v31.OUTPUTS / "v3_1_human"
    shell = (REPO / "scripts/benchmark/v31_human.sh").read_text()
    assert "ROOT=${ROOT:-$PROJECT/outputs/v3_1_human_v1_2_1}" in shell
    for root in (v31.STOPPED_ROOT, v31.STOPPED_ROOT / "again"):
        with pytest.raises(ValueError, match="stopped v1.2.0 run"):
            v31.Gate("R", root, tmp_path / "archive")


def qc_report(folder, which, status="pass", decay=0.1, **changes):
    """A QC report of one pair and its manifest, on real files."""
    import pair_qc
    from benchmark.contract import load_contract
    from knn_background import sha256
    folder.mkdir(parents=True, exist_ok=True)
    for side in "ab":
        (folder / f"{which}_{side}.cool").write_text(f"{which}{side}")
    pd.DataFrame([{"pair_id": "P", **{f"cool_{side}": folder / f"{which}_{side}.cool" for side in "ab"}}]
                 ).to_csv(folder / f"{which}.manifest.tsv", sep="\t", index=False)
    record = {"schema": pair_qc.SCHEMA, "contact_metric": pair_qc.CONTACT_METRIC,
              "limits": load_contract()["v3_1_validation"]["pair_qc"]["limits"],
              "pairs": {"P": {"status": status, "reasons": [] if status == "pass" else [f"decay_log2 = {decay} exceeds 0.65"],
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


def test_run_all_names_the_logs_of_failed_commands(tmp_path):
    commands = {"good": ["true"], "bad": ["false"]}
    assert v31.run_all(commands, tmp_path, tolerate=True) == ["bad"]
    with pytest.raises(SystemExit, match="failed, see .*bad.log"):
        v31.run_all(commands, tmp_path)


def test_output_may_not_lie_in_the_archive(tmp_path):
    for inside in ("archive", "archive/new"):
        with pytest.raises(ValueError, match="archive"):
            v31.Gate("R", tmp_path / inside, tmp_path / "archive")


@pytest.mark.parametrize("name", ["R", "U1"])
def test_commands_match_the_command_lines_they_call(name, tmp_path, monkeypatch):
    import call_is_change_loci as call
    gate = v31.Gate(name, tmp_path / "p/outputs/new", tmp_path / "p/outputs/archive")
    for split in gate.queries:
        for arm in (v31.V31, v31.V3):
            command = [str(part) for part in v31.call_command(gate, split, arm)]
            monkeypatch.setattr(sys, "argv", command[1:])
            args = call.parse_args()
            assert (args.target_cis == v31.TARGETS[name]) == (arm == v31.V31) and len(args.cool_a) == len(v31.CHROMS) == 21
        args = run_pilot.parse_args([str(part) for part in v31.cell_command(gate, split, "abc")[2:]])
        assert args.target_depth == v31.TARGETS[name] and args.chrom == v31.CHROMS and args.tools == ["SNAP-HiC-Diff"]
    outputs = [str(part) for split in gate.queries for part in v31.call_command(gate, split) if "is_change_loci.tsv" in str(part)]
    assert outputs and all(path.startswith(str(gate.out)) for path in outputs)


@pytest.mark.parametrize("name", ["R", "U1"])
def test_evaluation_stops_without_finished_matched_matrices(name, tmp_path):
    gate = v31.Gate(name, tmp_path / "p/outputs/new", tmp_path / "p/outputs/archive")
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
