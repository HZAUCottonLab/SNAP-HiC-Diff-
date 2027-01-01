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
import ebmg_v31_caller as v31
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


# ── audit of commit 3f451a1 ──────────────────────────────────────────────────

MASKED = v32.Model("second_order_valid_fraction", "human", ONES)


def gap_chrom(first, last, is_b=None):
    """500 quiet bins whose joint mask rejects first..last."""
    valid = np.ones(500, dtype=bool)
    valid[first:last + 1] = False
    zero = np.where(valid[:, None], 0.0, np.nan) * np.ones(10)
    return eg.ChromInput(zero, zero.copy() if is_b is None else np.where(valid[:, None], is_b, np.nan), np.where(valid, 0.0, np.nan), None)


def test_boundary_strength_does_not_read_a_masked_diamond():
    """P0-1: bin 195 loses half of its 32 kb diamond to the gap 200..203. The value 10 of that scale is not valid."""
    is_b = np.zeros((500, 10))
    is_b[195] = [10, 0.2, 0.2, 0.2, 0.2, -0.2, -0.2, -0.2, -0.2, -0.2]
    chrom = gap_chrom(200, 203, is_b)
    view = vf.view_of(chrom)
    assert np.isnan(view.is_b[195, 0]) and np.isfinite(view.is_b[195, 1:]).all()
    assert vf.raw_of(chrom).delta_bs[195] == pytest.approx(0.0, abs=1e-12)
    assert view.raw.delta_bs[195] == pytest.approx(0.2)
    own, plain = (v32.strength.boundary_strength(v32.sides(chrom, model)[1], 195) for model in (MASKED, v32.Model()))
    assert own == pytest.approx(0.2) and plain == pytest.approx(0.0, abs=1e-12)


def test_masked_diamonds_leave_the_flanks_and_their_share():
    """P0-1: a bin at some distance from the gap keeps its own ten scales and reads masked diamonds only through its flank."""
    is_b = np.zeros((500, 10))
    chrom = gap_chrom(200, 203, is_b)
    masked = np.isnan(vf.view_of(chrom).is_b) & np.isfinite(chrom.is_b)
    near = np.flatnonzero(masked[:200].any(axis=1))
    assert len(near)
    chrom.is_b[masked] = 50.0                                   # must not reach any score
    chrom = eg.ChromInput(chrom.is_a, chrom.is_b, chrom.coverage, None)
    view = vf.view_of(chrom)
    assert np.nanmax(np.abs(view.raw.delta_bs)) == 0 and np.nanmax(np.abs(view.raw.minus_delta_is)) == 0
    x = near[0] - v32.strength.FLANK_NEAR                         # its right flank starts at the first masked diamond
    assert np.isfinite(view.is_b[x]).all() and view.raw.share[x] < vf.raw_of(chrom).share[x]
    assert np.array_equal(view.raw.evaluable, np.isfinite(view.raw.delta_bs) & (view.raw.share >= v32.strength.MIN_FLANK_FINITE))


def test_unscored_bins_and_their_halo_leave_the_guard_with_a_reason():
    """P0-2: v3.1 keeps 36 bins beside the gap 200..229 that have no score any more, and 6 that are smoothed with one of them."""
    chrom = gap_chrom(200, 229)
    old, new, view = v31.guard_of(chrom), v32.guard_of(chrom, MASKED), vf.view_of(chrom)
    unscored, halo = [*range(161, 179), *range(251, 269)], [*range(158, 161), *range(269, 272)]
    assert old.eligible[unscored + halo].all() and view.unscored[unscored].all()
    assert not new.eligible[unscored + halo].any() and set(new.reason[unscored + halo]) == {v32.LOW_FRACTION}
    kept = np.flatnonzero(new.eligible)
    for step in range(-v31.CORE_RADIUS, v31.CORE_RADIUS + 1):
        assert np.isfinite(view.raw.delta_bs[kept + step]).all()
    assert np.array_equal(new.evaluable, old.evaluable)            # R6 counts the lost bins
    assert ((new.reason == "") == new.eligible).all()
    for model in (v32.Model(), v32.Model("second_order", "human")):
        assert np.array_equal(v32.guard_of(chrom, model).eligible, old.eligible)


def test_tau_uses_the_lost_pixels_of_the_diamond_itself(complete):
    """P1-1: the 32 kb diamond of bin 191 is full, but its detrending flank is not."""
    chrom = gap_chrom(200, 201)
    view, params = vf.view_of(chrom), v32._parameters(complete[0], "second_order")[0]
    assert view.step_gain[191, 1] == 1 and view.gain[191, 1] == pytest.approx(1.0705, abs=5e-4)
    factor = v32._scale_tracks(chrom, params, ONES)[1]
    share, gain = vf.geometry(chrom)
    whole = share >= vf.MIN_FRACTION
    assert factor[191, 1] == 1 and np.allclose(factor[:, 1:][whole], np.sqrt(gain[whole]))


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
        assert one.units == other.units == v31.unit_counts({"chr1": v32.guard_of(query["chr1"], corrected)})["eligible_20kb"] and np.array_equal(np.sort(one.scores), np.sort(other.scores))


# ── lambda ───────────────────────────────────────────────────────────────────

def test_lambda_is_recovered_and_stays_between_its_bounds():
    rng = np.random.default_rng(7)
    # The median |z| of n values has a standard error of 1.17 / sqrt(n), and lambda moves it by 0.29 per unit. That is 0.040 for
    # n = 20,000, so 0.06 would fail one seed in seven without any defect; 200,000 give 0.013 and 0.06 is a real limit.
    full, white, gain = rng.standard_normal(200_000), rng.standard_normal(200_000), rng.uniform(1.05, 3, 200_000)
    assert vf.share_of_variance(full, white * np.sqrt(1 + 0.6 * (gain - 1)), gain) == pytest.approx(0.6, abs=0.06)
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


def spread_beside_gaps(chrom, raw, params, track, limit):
    """Noise of the bins whose P is above ``limit``, over that of complete diamonds."""
    gain = vf.view_of(chrom).gain[:, track]
    z = eg._centred(raw, np.ones(len(gain), dtype=bool))[:, track] / [params.sigma_bs, *params.sigma_is][track][-1]
    known = np.isfinite(z) & raw.evaluable
    near, far = z[known & (gain > limit)], z[known & (gain <= vf.FULL)]
    assert min(len(near), len(far)) > 500
    return eg._spread(near) / eg._spread(far)


def test_a_null_pair_is_calibrated_beside_gaps():
    """Pixels are correlated here, by the effect of each bin, and have unequal variance. lambda comes from other pairs.

    Both tracks that are scored are checked. BS is a median over ten scales, of which only the narrow ones lose much, so its P
    stays far below that of the 32 kb track and every reduced bin counts. 0.15 is five standard errors of about 2,000
    independent bins; it stays until a run on a compute node shows that the model itself is closer than that.
    """
    rng = np.random.default_rng(11)
    params, found = v32._parameters({f"T{k}": null_pair(rng) for k in range(3)}, "valid_fraction")
    shares = found["valid_fraction"]["shares"]
    assert 0 < shares["short"] <= 1 and 0 <= shares["bs"] <= 1
    chrom = null_pair(rng)["chr1"]
    for track, limit, least in ((1, 1.15, 1.01), (0, vf.FULL, 1.0)):
        before = spread_beside_gaps(chrom, vf.view_of(chrom).raw, params, track, limit)
        after = spread_beside_gaps(chrom, vf.corrected(chrom, shares, None), params, track, limit)
        assert after == pytest.approx(1, abs=0.15) and before >= least * after, (track, before, after)


def test_a_broad_shift_gives_no_dent_beside_a_gap():
    """The correction follows the detrending. A level that is the same on both sides of a gap stays without a score."""
    valid = np.ones(1200, dtype=bool)
    valid[600:602] = False
    chrom = chrom_of(valid, np.random.default_rng(3), sd=1e-9)
    chrom = replace(chrom, is_b=chrom.is_b - np.where(np.abs(np.arange(1200) - 600) < 250, 0.5, 0.0)[:, None])
    detrended = vf.corrected(chrom, ONES, None).detrended[500:700]
    assert np.nanmax(np.abs(detrended)) < 1e-6
