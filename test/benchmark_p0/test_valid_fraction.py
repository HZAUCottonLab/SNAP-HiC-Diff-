"""Noise of diamonds that lost pixels to the joint mask: geometry, mask, lambda, and a null that stays calibrated beside gaps."""
from dataclasses import replace
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / "scripts"), str(Path(__file__).parent)]
import ebmg_gls_caller as eg
import ebmg_v32_caller as v32
import pair_masked_is as masked_is
import valid_fraction as vf
from test_ebmg_gls_caller import NARROW, noise, quiet_meltron

RULES = yaml.safe_load((REPO / "docs/benchmark/benchmark_contract.yaml").read_text())["tools"]["SNAP-HiC-Diff"]["v3_2_adaptive"]
ONES = dict.fromkeys(v32.CHANNELS, 1.0)


def chrom_of(valid, rng, sd=0.002, sites=()):
    """Full-length replicate tracks that are missing only at the masked viewpoints themselves."""
    n = len(valid)
    is_a = noise(rng, n, sd)
    is_b = is_a + noise(rng, n, sd)
    for site in sites:
        is_b[site - 1:site + 2] -= 0.8 * NARROW[:, None]
    is_a[~valid] = is_b[~valid] = np.nan
    return eg.ChromInput(is_a, is_b, np.where(valid, 0.0, np.nan), quiet_meltron(rng, n))


def test_constants_are_those_of_the_contract():
    own = RULES["valid_fraction"]
    assert vf.locked_constants() == {"min_fraction": own["mask"]["min_fraction"], "decay_exponent": own["decay_exponent"],
                                     "full_gain": own["full_gain"], "min_bins": own["min_bins"], "flank_weight": own["flank_weight"]}
    assert vf.MIN_FRACTION == pytest.approx(eg.MIN_DETREND_FINITE ** 2)


# ── geometry and mask ────────────────────────────────────────────────────────

def test_share_and_gain_agree_with_a_count_over_single_pixels():
    valid = np.random.default_rng(1).random(400) > 0.1
    share, gain = vf.geometry(chrom_of(valid, np.random.default_rng(2)))
    for y in (80, 133, 200, 319):
        for number, w in enumerate(vf.WIDTHS):
            kept = np.outer(valid[y - w:y], valid[y + 1:y + w + 1])
            expected = 1 / (np.arange(y + 1, y + w + 1)[None, :] - np.arange(y - w, y)[:, None])
            assert share[y, number] == pytest.approx(kept.mean())
            assert gain[y, number] == pytest.approx(expected.sum() / expected[kept].sum())


def test_near_pixels_count_for_more_than_their_number():
    valid = np.ones(400, dtype=bool)
    valid[[201, 275]] = False                 # from bin 200: the nearest and the farthest column of the widest diamond
    near, far = valid.copy(), valid.copy()
    near[275], far[201] = True, True
    gains = [vf.geometry(chrom_of(own, np.random.default_rng(2)))[1][200, -1] for own in (near, far)]
    assert gains[0] > 75 / 74 > gains[1] > 1


def test_a_diamond_below_the_limit_is_masked_and_one_above_it_is_kept():
    valid = np.ones(1200, dtype=bool)
    valid[301:303] = False                    # 6 of 8 columns are left at 32 kb
    valid[601:604] = False                    # 5 of 8
    valid[901:911] = False                    # the three narrowest scales of bin 900 fall below the limit
    chrom = chrom_of(valid, np.random.default_rng(3))
    view = vf.view_of(chrom)
    assert np.isfinite(view.raw.minus_delta_is[[300, 600, 900]]).sum(axis=1).tolist() == [10, 9, 7]
    assert np.isfinite(view.raw.delta_bs[[300, 600, 900]]).tolist() == [True, True, False]
    assert np.isfinite(vf.raw_of(chrom).delta_bs[900]) and view.unscored[900] and not view.unscored[[300, 600]].any()
    found = vf.record({"chr1": chrom}, ONES)
    assert found["bins_without_score"] == view.unscored.sum() > 0 and found["masked_diamonds"]["32000"] > found["masked_diamonds"]["300000"]


# ── complete diamonds ────────────────────────────────────────────────────────

@pytest.fixture(scope="module")
def complete():
    rng, valid = np.random.default_rng(5), np.ones(3000, dtype=bool)
    return {f"T{k}": {"chr1": chrom_of(valid, rng)} for k in range(3)}, {"chr1": chrom_of(valid, rng, sites=(700, 1500, 2300))}


def test_complete_diamonds_reproduce_every_earlier_value(complete, monkeypatch):
    """Exactly, for any lambda: parameters, noise scale, peaks, scores and the units of the calibration."""
    pairs, query = complete
    monkeypatch.setattr(v32, "BLOCK_BP", 400_000)
    monkeypatch.setattr(v32, "MIN_DIFFERENCES", 300)
    before, after = (v32._parameters(pairs, variant) for variant in ("second_order", "second_order_valid_fraction"))
    assert before[0] == after[0]
    assert after[1]["valid_fraction"]["shares"] == ONES and len(after[1]["valid_fraction"]["warnings"]) == 4
    for shares in (ONES, dict.fromkeys(v32.CHANNELS, 0.3)):
        plain, corrected = v32.Model("second_order", "human"), v32.Model("second_order_valid_fraction", "human", shares)
        assert v32.measure(query, before[0], plain) == v32.measure(query, before[0], corrected)
        peaks = [v32.call_peaks(query, before[0], model)[0] for model in (plain, corrected)]
        assert len(peaks[0]) >= 3
        pd.testing.assert_frame_equal(*peaks, check_exact=True)
        one, other = (v32.tuning_scores(query, before[0], v32.strength.BoundaryStrengthSettings(), model) for model in (plain, corrected))
        assert one.units == other.units and np.array_equal(np.sort(one.scores), np.sort(other.scores))


# ── lambda ───────────────────────────────────────────────────────────────────

def test_lambda_is_recovered_and_stays_between_its_bounds():
    rng = np.random.default_rng(7)
    full, white, gain = rng.standard_normal(20_000), rng.standard_normal(20_000), rng.uniform(1.05, 3, 20_000)
    assert vf.share_of_variance(full, white * np.sqrt(1 + 0.6 * (gain - 1)), gain) == pytest.approx(0.6, abs=0.15)
    assert vf.share_of_variance(full, 0.8 * white, gain) == 0
    assert vf.share_of_variance(full, 3 * white, gain) == 1


def contacts(rng, valid, depth=200.0, sd=0.05):
    """One replicate: Poisson pixels around depth / distance, times an effect of every bin on its whole row and column."""
    n, effect = len(valid), np.exp(rng.normal(0, sd, len(valid)))
    band = np.zeros((n, masked_is.REACH + 1))
    for k in range(1, band.shape[1]):
        band[:n - k, k] = rng.poisson(depth / k * effect[:n - k] * effect[k:])
    return band


def null_pair(rng, n=30_000):
    """Two replicates with the same expected map, and a gap of 1 to 3 bins about every 60 bins."""
    valid = np.ones(n, dtype=bool)
    for start in np.arange(100, n - 100, 60) + rng.integers(-15, 16, len(range(100, n - 100, 60))):
        valid[start:start + rng.integers(1, 4)] = False
    weight = np.where(valid, 1.0, np.nan)
    is_a, is_b = masked_is.insulation_pair([contacts(rng, valid) for _ in "ab"], [weight, weight], masked_is.JOINT)
    return {"chr1": eg.ChromInput(is_a, is_b, np.where(valid, 0.0, np.nan), None)}


def spread_beside_gaps(chrom, raw, params, track):
    """Noise of the tracks whose P is above 1.15, over that of complete diamonds."""
    gain = vf.view_of(chrom).gain[:, track]
    z = eg._centred(raw, np.ones(len(gain), dtype=bool))[:, track] / [params.sigma_bs, *params.sigma_is][track][-1]
    known = np.isfinite(z) & raw.evaluable
    near, far = z[known & (gain > 1.15)], z[known & (gain <= vf.FULL)]
    assert min(len(near), len(far)) > 500
    return eg._spread(near) / eg._spread(far)


def test_a_null_pair_is_calibrated_beside_gaps():
    """Pixels are correlated here, by the effect of each bin, and have unequal variance. lambda comes from other pairs."""
    rng = np.random.default_rng(11)
    params, found = v32._parameters({f"T{k}": null_pair(rng) for k in range(3)}, "valid_fraction")
    shares = found["valid_fraction"]["shares"]
    assert 0 < shares["short"] <= 1
    chrom = null_pair(rng)["chr1"]
    before = spread_beside_gaps(chrom, vf.view_of(chrom).raw, params, 1)
    after = spread_beside_gaps(chrom, vf.corrected(chrom, shares, None), params, 1)
    assert after == pytest.approx(1, abs=0.15) and before > 1.01 * after


def test_a_broad_shift_gives_no_dent_beside_a_gap():
    """The correction follows the detrending. A level that is the same on both sides of a gap stays without a score."""
    valid = np.ones(1200, dtype=bool)
    valid[600:602] = False
    chrom = chrom_of(valid, np.random.default_rng(3), sd=1e-9)
    chrom = replace(chrom, is_b=chrom.is_b - np.where(np.abs(np.arange(1200) - 600) < 250, 0.5, 0.0)[:, None])
    detrended = vf.corrected(chrom, ONES, None).detrended[500:700]
    assert np.nanmax(np.abs(detrended)) < 1e-6
