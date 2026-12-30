"""Checks of the human gate driver of caller v3.1 on tiny tables; no cooler, no subprocess."""
from pathlib import Path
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


def test_a_gap_row_without_interval_is_never_a_pass():
    rows = pd.DataFrame({"obs_exp_ci_low": [0.4, 1.5, 1.51, np.nan]})
    assert list(v31.judge_gaps(rows)["verdict"]) == ["pass", "pass", "fail", "undecidable"]


def test_two_fold_difference_of_equal_and_shifted_arms():
    rng = np.random.default_rng(1)
    chrom, position, value = np.repeat("chr1", 80), rng.integers(0, 6e7, 80), rng.normal(size=80)
    fold = (chrom, position, value)
    same = v31.two_fold([[fold, fold], [fold, fold]], SIZES)
    assert same["value"] == same["ci_low"] == same["ci_high"] == 0
    shifted = v31.two_fold([[(chrom, position, value + .3), fold], [fold, fold]], SIZES)
    assert np.isclose(shifted["value"], .15) and np.isclose(shifted["ci_low"], .15)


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


def test_the_driver_uses_the_pairs_of_the_contract():
    from benchmark.contract import load_contract
    gate = load_contract()["v3_1_validation"]["gate_U1"]
    joined = [f"{a}_{b.rsplit('_', 1)[1]}" for a, b in v31.QUERIES["U1"].values()]
    assert joined == gate["pairs"] and v31.TARGETS["U1"] == gate["cis_contacts"]
    pairs = pd.read_csv(REPO / "config/human_tuning_null_pairs.tsv", sep="\t")
    assert {row.pair_id: (row.sample_a, row.sample_b) for row in pairs.itertuples()} == v31.TUNING
