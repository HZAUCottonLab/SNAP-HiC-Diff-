"""Check R5 with few expected calls: exact Poisson test, a Holm family fixed in advance, honest power."""
from itertools import product

import numpy as np
import pandas as pd
import pytest
from scipy.stats import poisson

from benchmark import r5_exact as r5
from benchmark.contract import load_contract


def table(cells, size, split="null", track="unified_20kb"):
    """``size`` cells 0 < E < 5; the named ones have hits, all others none. {number: (observed, expected)}"""
    keys = list(product(r5.PRIMARY_TIERS, (0, 20_000, 40_000), ("default", "top_200", "equal_fpr_0.005"), ("v3_1", "wide")))
    rows = [dict(zip(("tier", "flank_bp", "operating_point", "domain"), key)) for key in keys]
    rows += [{**row, "split": "other"} for row in rows] + [{**row, "split": "third"} for row in rows]
    rows = pd.DataFrame(rows[:-(-size // len(keys)) * len(keys)]).assign(track=track, obs_exp_ci_low=np.nan)
    rows["split"] = rows.get("split", pd.Series(index=rows.index, dtype=object)).fillna(split)
    rows["observed"], rows["expected"] = 0, np.where(np.arange(len(rows)) < size, 1.0, 0.0)
    for number, (observed, expected) in cells.items():
        rows.loc[number, ["observed", "expected"]] = observed, expected
    return rows


def test_the_two_failed_cells_of_gate_u1():
    judged = r5.judge(table({3: (8, 0.613), 7: (10, 1.949)}, 50))
    assert judged["family_size"].eq(50).all() and judged.index[judged["verdict"].eq("fail")].tolist() == [3, 7]
    assert judged.loc[[3, 7], "p_holm"].to_numpy() == pytest.approx([0.0002811, 0.04464], rel=2e-3)
    assert judged.loc[3, "p_exact"] == pytest.approx(poisson.sf(7, 1.5 * 0.613))


def test_cells_without_a_hit_stay_in_the_family():
    """A family of the cells with hits would depend on the result."""
    few, many = (r5.judge(table({0: (10, 1.949)}, size)) for size in (80, 137))
    assert few.loc[0, "p_holm"] == pytest.approx(80 * few.loc[0, "p_exact"]) and many.loc[0, "family_size"] == 137
    assert few.loc[0, "verdict"] == "pass" and few.loc[1, ["p_exact", "p_holm"]].tolist() == [1, 1]


def test_the_critical_count_is_the_first_that_fails():
    for expected, size in product((0.5, 1, 2, 3, 4, 4.99), (50, 137)):
        count = r5.critical_count(expected, 0.05 / size)
        assert poisson.sf(count - 1, 1.5 * expected) <= 0.05 / size < poisson.sf(count - 2, 1.5 * expected)


def test_low_power_is_shown_and_changes_no_verdict():
    judged = r5.judge(table({0: (0, 4.99)}, 50))
    own = judged.loc[0]
    assert own["critical_count"] == 18 and own["power_at_3x"] == pytest.approx(0.249, abs=1e-3)
    assert own["min_detectable_fold"] == pytest.approx(4.30, abs=5e-3) and own["low_power"] and own["verdict"] == "pass"
    assert poisson.sf(17, own["min_detectable_fold"] * 4.99) == pytest.approx(0.8)
    assert r5.summary(judged) == {"cells": 90, "exact_family": 50, "failed": 0, "low_power": 50}


@pytest.mark.parametrize("low, verdict", [(1.6, "fail"), (1.5, "pass"), (0.9, "pass")])
def test_five_expected_calls_keep_the_bootstrap_rule(low, verdict):
    rows = table({0: (12, 5.0)}, 50)
    rows.loc[0, "obs_exp_ci_low"] = low
    judged = r5.judge(rows)
    assert judged.loc[0, ["method", "verdict"]].tolist() == ["block_bootstrap", verdict] and judged.loc[0, "family_size"] == 49


def test_the_native_track_is_internal_and_has_its_own_family():
    rows = pd.concat([table({0: (8, 0.613)}, 50), table({0: (0, 1.0)}, 19, track="native_4kb")])
    judged = r5.judge_gate(rows)
    by_role = {role: own["family_size"].unique().tolist() for role, own in judged.groupby("role")}
    assert by_role == {"gate": [50], "snap_internal_upgrade": [19]}


def test_tables_that_cannot_be_judged_are_refused():
    with pytest.raises(ValueError, match="R5_DOMAIN"):
        r5.judge(table({60: (1, 0.0)}, 50))
    with pytest.raises(ValueError, match="R5_INTERVAL"):
        r5.judge(table({0: (9, 6.0)}, 50))
    with pytest.raises(ValueError, match="no row of null for G4_ice_nan"):
        r5.judge(table({}, 50).query("tier != 'G4_ice_nan'"))
    with pytest.raises(ValueError, match="twice"):
        r5.judge(pd.concat([table({}, 50)] * 2))


def test_the_contract_states_the_rule_of_the_code():
    rule = load_contract()["v3_2_validation"]["R5"]
    assert (r5.ALPHA, r5.NULL_FOLD, r5.EXACT_BELOW, r5.POWER_FOLD, r5.MIN_POWER) == (0.05, 1.5, 5.0, 3.0, 0.80)
    assert rule["history_unified_20kb"]["gate_U1"]["family"] == 50 and "cells without a hit included" in rule["exact"]["multiplicity"]
