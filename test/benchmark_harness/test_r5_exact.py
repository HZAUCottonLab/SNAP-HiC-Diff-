"""Check R5 with few expected calls: exact Poisson test, a Holm family fixed in advance, honest power."""
from itertools import product

import numpy as np
import pandas as pd
import pytest
from scipy.stats import poisson

from benchmark import r5_exact as r5, schema
from benchmark.contract import load_contract


def table(cells, size, gate="U1", track=r5.UNIFIED):
    """The whole declared grid of one track with ``size`` cells 0 < E < 5; only the named ones have hits. {number: (observed, expected)}"""
    keys = [(split, track, tier, flank, point, domain) for split, point, domain in product(*r5.GRID[gate][track])
            for tier in r5.PRIMARY_TIERS for flank in r5.FLANKS]
    rows = pd.DataFrame(keys, columns=r5.KEY).assign(obs_exp_ci_low=np.nan, observed=0)
    rows["expected"] = np.where(np.arange(len(rows)) < size, 1.0, 0.0)
    for number, (observed, expected) in cells.items():
        rows.loc[number, ["observed", "expected"]] = observed, expected
    return rows


def judge(rows, gate="U1"):
    return r5.judge_gate(rows, gate, "external")


def whole(gate):
    """Every track of a gate, with the family sizes of the archived v3.1."""
    sizes = {"R": (137, 15), "U1": (50, 19), "U2": (52,)}[gate]
    return pd.concat([table({}, size, gate, track) for size, track in zip(sizes, r5.GRID[gate])], ignore_index=True)


def test_the_two_failed_cells_of_gate_u1():
    judged = judge(table({3: (8, 0.613), 7: (10, 1.949)}, 50))
    assert judged["family_size"].eq(50).all() and judged.index[judged["verdict"].eq("fail")].tolist() == [3, 7]
    assert judged.loc[[3, 7], "p_holm"].to_numpy() == pytest.approx([0.0002811, 0.04464], rel=2e-3)
    assert judged.loc[3, "p_exact"] == pytest.approx(poisson.sf(7, 1.5 * 0.613))


def test_cells_without_a_hit_stay_in_the_family():
    """A family of the cells with hits would depend on the result."""
    few, many = (judge(table({0: (10, 1.949)}, size, "R"), "R") for size in (80, 137))
    assert few.loc[0, "p_holm"] == pytest.approx(80 * few.loc[0, "p_exact"]) and many.loc[0, "family_size"] == 137
    assert few.loc[0, "verdict"] == "pass" and few.loc[1, ["p_exact", "p_holm"]].tolist() == [1, 1]


def test_the_critical_count_is_the_first_that_fails():
    for expected, size in product((0.5, 1, 2, 3, 4, 4.99), (50, 137)):
        count = r5.critical_count(expected, 0.05 / size)
        assert poisson.sf(count - 1, 1.5 * expected) <= 0.05 / size < poisson.sf(count - 2, 1.5 * expected)


def test_low_power_is_shown_and_changes_no_verdict():
    judged = judge(table({0: (0, 4.99)}, 50))
    own = judged.loc[0]
    assert own["critical_count"] == 18 and own["power_at_3x"] == pytest.approx(0.249, abs=1e-3)
    assert own["min_detectable_fold"] == pytest.approx(4.30, abs=5e-3) and own["low_power"] and own["verdict"] == "pass"
    assert poisson.sf(17, own["min_detectable_fold"] * 4.99) == pytest.approx(0.8)
    assert r5.summary(judged) == {"cells": 60, "exact_family": 50, "failed": 0, "low_power": 50}


@pytest.mark.parametrize("low, verdict", [(1.6, "fail"), (1.5, "pass"), (0.9, "pass")])
def test_five_expected_calls_keep_the_bootstrap_rule(low, verdict):
    rows = table({0: (12, 5.0)}, 50)
    rows.loc[0, "obs_exp_ci_low"] = low
    judged = judge(rows)
    assert judged.loc[0, ["method", "verdict"]].tolist() == ["block_bootstrap", verdict] and judged.loc[0, "family_size"] == 49


def test_the_native_track_is_internal_and_has_its_own_family():
    judged = r5.judge_gate(whole("U1"), "U1", "snap_upgrade")
    by_role = {role: own["family_size"].unique().tolist() for role, own in judged.groupby("role")}
    assert by_role == {"gate": [50], "snap_internal_upgrade": [19]}


def test_cells_that_cannot_be_judged_are_refused():
    with pytest.raises(ValueError, match="R5_DOMAIN"):
        judge(table({55: (1, 0.0)}, 50))
    with pytest.raises(ValueError, match="R5_INTERVAL"):
        judge(table({0: (9, 6.0)}, 50))


# ── the declared grid ────────────────────────────────────────────────────────

@pytest.mark.parametrize("gate, cells, families", [("R", 315, (137, 15)), ("U1", 90, (50, 19)), ("U2", 180, (52,))])
def test_a_whole_grid_is_judged_with_the_archived_family_sizes(gate, cells, families):
    judged = r5.judge_gate(whole(gate), gate, "snap_upgrade")
    assert len(judged) == cells == len(r5.expected_keys(gate, "snap_upgrade"))
    assert [judged.loc[judged["track"].eq(track), "family_size"].iloc[0] for track in r5.GRID[gate]] == list(families)


@pytest.mark.parametrize("gate", list(r5.GRID))
def test_one_dropped_cell_is_refused_whatever_its_expected_count(gate):
    """A cell outside 0 < E < 5 leaves the family size as it was, so only the grid can show that it is gone."""
    rows = whole(gate)
    for number in (0, len(rows) - 1, int(np.flatnonzero(rows["expected"].eq(0))[0])):
        with pytest.raises(ValueError, match=r"ERROR\[R5_GRID\].*1 missing"):
            r5.judge_gate(rows.drop(index=number), gate, "snap_upgrade")


@pytest.mark.parametrize("gate", list(r5.GRID))
def test_every_part_of_the_key_is_needed(gate):
    rows = whole(gate)
    for column in r5.KEY:
        for value in rows[column].unique():
            with pytest.raises(ValueError, match="R5_GRID"):
                r5.judge_gate(rows[rows[column].ne(value)], gate, "snap_upgrade")


@pytest.mark.parametrize("gate", ["R", "U1"])
def test_an_upgrade_needs_the_native_track_in_every_split_and_a_20kb_tool_never(gate):
    rows = whole(gate)
    native = rows["track"].eq(r5.NATIVE)
    for partial in (rows[~native], rows[~(native & rows["split"].eq(rows["split"].iloc[0]))]):
        with pytest.raises(ValueError, match=r"ERROR\[R5_GRID\].*missing.*native_4kb"):
            r5.judge_gate(partial, gate, "snap_upgrade")
    assert set(r5.judge_gate(rows[~native], gate, "external")["role"]) == {"gate"}
    with pytest.raises(ValueError, match="unexpected"):
        r5.judge_gate(rows, gate, "external")


def test_unknown_and_doubled_cells_are_refused():
    rows = whole("U1")
    for column, value in (("split", "GM12878"), ("tier", "G5"), ("flank_bp", 60_000), ("operating_point", "top_200"), ("domain", "wide")):
        with pytest.raises(ValueError, match="R5_GRID.*1 unexpected"):
            r5.judge_gate(pd.concat([rows, rows.head(1).assign(**{column: value})]), "U1", "snap_upgrade")
    with pytest.raises(ValueError, match="R5_GRID.*1 listed twice"):
        r5.judge_gate(pd.concat([rows, rows.head(1)]), "U1", "snap_upgrade")
    for gate, scope in (("U3", "external"), ("U1", "anything")):
        with pytest.raises(ValueError, match="R5_GRID.*no grid"):
            r5.judge_gate(rows, gate, scope)
    shown = rows.head(1).assign(tier="G3_raw_zero.A_only")           # the evaluator writes these parts too; they are not judged
    assert len(r5.judge_gate(pd.concat([rows, shown]), "U1", "snap_upgrade")) == 90


def test_the_command_line_keeps_the_split_called_null(tmp_path):
    """Plain pandas reads "null" as a missing value, and a third of the grid of gate R would be gone."""
    schema.write_table(whole("R").assign(verdict="old", judged=True), tmp_path / "gaps.tsv")
    options = [str(tmp_path / "gaps.tsv"), "--gate", "R", "--scope", "snap_upgrade", "--out", str(tmp_path / "r5.tsv")]
    r5.main(options)
    assert set(schema.read_table(tmp_path / "r5.tsv")["split"]) == {"call_rep1", "call_rep2", "null"}
    with pytest.raises(ValueError, match="R5_GRID.*null must be read as text"):
        r5.judge_gate(pd.read_csv(tmp_path / "gaps.tsv", sep="\t"), "R", "snap_upgrade")


def test_the_contract_holds_the_grid_of_the_code():
    rule = load_contract()["v3_2_validation"]["R5"]
    grid = rule["grid"]
    assert (tuple(grid["tiers"]), tuple(grid["flanks_bp"])) == (r5.PRIMARY_TIERS, r5.FLANKS)
    for gate, tracks in r5.GRID.items():
        assert {track: tuple(map(tuple, (own["splits"], own["operating_points"], own["domains"]))) for track, own in grid[f"gate_{gate}"].items()} == tracks
        for scope in r5.SCOPES:
            assert r5.tracks_of(gate, scope) == [track for track in grid["scopes"][scope] if track in tracks]
    assert {gate: own["family"] for gate, own in rule["history_native_4kb"].items()} == {"gate_R": 15, "gate_U1": 19}


def test_the_contract_states_the_rule_of_the_code():
    rule = load_contract()["v3_2_validation"]["R5"]
    assert (r5.ALPHA, r5.NULL_FOLD, r5.EXACT_BELOW, r5.POWER_FOLD, r5.MIN_POWER) == (0.05, 1.5, 5.0, 3.0, 0.80)
    assert rule["history_unified_20kb"]["gate_U1"]["family"] == 50 and "cells without a hit included" in rule["exact"]["multiplicity"]
