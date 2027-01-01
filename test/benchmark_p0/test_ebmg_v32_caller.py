"""Caller v3.2: noise factor of the pair, its block on uncertain pairs, the leave-one-out rule and the command line."""
from dataclasses import replace
import json
from math import log
from pathlib import Path
import shutil
import subprocess
import sys
from types import SimpleNamespace

import cooler
import h5py
import numpy as np
import pandas as pd
import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / "scripts"), str(Path(__file__).parent)]
import call_is_change_loci as caller
import ebmg_gls_caller as eg
import ebmg_v31_caller as v31
import ebmg_v32_caller as v32
import knn_background as kb
import pair_masked_is as masked_is
import pair_qc
import valid_fraction as vf
from test_ebmg_gls_caller import NARROW, flat_params, noise, quiet_meltron
from test_ebmg_v31_caller import RES, call, write_pair

M = 3000
SD = 0.002                # far below the height of a candidate boundary
CONTRACT = yaml.safe_load((REPO / "docs/benchmark/benchmark_contract.yaml").read_text())
RULES = CONTRACT["tools"]["SNAP-HiC-Diff"]["v3_2_adaptive"]


@pytest.fixture(scope="module", autouse=True)
def small_genome():
    """3000 bins instead of a genome: blocks of 400 kb and fewer differences. Every other constant is the locked one."""
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(v32, "BLOCK_BP", 400_000)
        patch.setattr(v32, "MIN_DIFFERENCES", 300)
        yield


def quiet_pair(rng, sd=SD, gained=(), lost=(), depth=0.8, n=M):
    """Replicates without boundaries; B gains boundaries at some bins and loses those of A at others."""
    is_a = noise(rng, n, SD)
    is_b = is_a + noise(rng, n, sd)
    for sites, track in ((gained, is_b), (lost, is_a)):
        for site in sites:
            track[site - 1:site + 2] -= depth * NARROW[:, None]
    return {"chr1": eg.ChromInput(is_a, is_b, np.zeros(n), quiet_meltron(rng, n))}


@pytest.fixture(scope="module")
def tuning():
    rng = np.random.default_rng(5)
    return {f"T{k}": quiet_pair(rng) for k in range(3)}


@pytest.fixture(scope="module")
def fitted(tuning):
    return v32.fit(tuning)


def measured(scale=1.0, variance=1e-4, problems=()):
    spread = lambda value: tuple(np.broadcast_to(np.asarray(value, dtype=float), 4))
    return v32.PairScale(spread(scale), spread(variance), 9000, 8000, 40, (1.0,) * 4, tuple(problems))


REFERENCE = {channel: {"scales": {}, "centre": 1.0, "centre_log_variance": 1e-4, "omega2": v32.MIN_OMEGA ** 2} for channel in v32.CHANNELS}


# ── tau ──────────────────────────────────────────────────────────────────────

def test_constants_are_those_of_the_contract():
    assert (v32.PEAK_BS, v32.PEAK_GUARD, v32.MASK_GUARD, v32.MIN_RUN) == (0.1, 25, 5, 5)
    zone = RULES["quiet_zone"]
    assert (zone["boundary_guard_bins"], zone["mask_guard_bins"], zone["min_run_bins"]) == (v32.PEAK_GUARD, v32.MASK_GUARD, v32.MIN_RUN)
    assert RULES["max_tau"] == v32.MAX_TAU == 3.0 and v32.MIN_OMEGA == log(1.10) and RULES["minimum"]["blocks_5mb"] == v32.MIN_BLOCKS
    assert {name: own["valid_fraction"] for name, own in RULES["variants"].items()} == {name: own.fraction for name, own in v32.VARIANTS.items()}
    assert RULES["minimum"]["differences"] == 2000 and RULES["reference"]["min_pairs"] == 2
    assert list(RULES["channels"]) == list(v32.CHANNELS) and RULES["is_mask"]["mode"] == masked_is.JOINT
    assert RULES["is_mask"]["min_valid_pixel_share"] == masked_is.MIN_VALID_SHARE
    assert [kb_ * 1000 for name in v32.CHANNELS[1:] for kb_ in RULES["channels"][name]] == list(eg.SCALES)


def test_tau_grows_with_the_noise_but_more_slowly():
    hats = [v32.calibrate_measured(measured(scale), REFERENCE).hat["bs"] for scale in (0.5, 1.0, 1.5, 2.0, 2.5)]
    assert all(b > a for a, b in zip(hats, hats[1:])) and hats[1] == 1
    assert hats[3] / hats[1] < 2 and hats[4] < 2.5                          # twice the noise is less than twice the factor
    uncertain = v32.calibrate_measured(measured(2.0, variance=0.05), REFERENCE).hat["bs"]
    assert 1 < uncertain < hats[3]


def test_a_quiet_pair_never_lowers_the_threshold():
    found = v32.calibrate_measured(measured(0.5), REFERENCE)
    assert found.status == "pass" and found.hat["bs"] < 1 and set(found.tau.values()) == {1.0}


@pytest.mark.parametrize("own, reason", [
    (measured((1, 1, 1, 3.5)), "tau_long = 3.4"), (measured((3.5, 1, 1, 1)), "tau_bs = 3.4"),
    (measured(problems=["3 quiet blocks, 20 needed"]), "quiet blocks"),
    (measured((1, np.nan, 1, 1)), "tau_short cannot"), (measured((1, 1, 0, 1)), "tau_medium cannot"),
    (measured(variance=(1e-4, 1e-4, np.nan, 1e-4)), "tau_medium cannot"), (measured(variance=(0, 1e-4, 1e-4, 1e-4)), "tau_bs cannot"),
    (measured(variance=(1e-4, 1e-4, 1e-4, -1e-9)), "tau_long cannot"), (measured(variance=(1e-4, np.inf, 1e-4, 1e-4)), "tau_short cannot"),
])
def test_one_bad_channel_blocks_the_whole_pair(own, reason):
    found = v32.calibrate_measured(own, REFERENCE)
    assert found.status == "qc_blocked" and found.tau is None and reason in " | ".join(found.reasons)
    json.dumps(found.record(), allow_nan=False)


def test_the_reference_spread_has_a_floor_and_a_blocked_reference_stops():
    equal = v32.reference_of({"a": measured(1.0), "b": measured(1.0), "c": measured(1.0)})
    assert equal["bs"]["omega2"] == v32.MIN_OMEGA ** 2 and equal["bs"]["centre"] == 1
    wide = v32.reference_of({"a": measured(0.5), "b": measured(1.0), "c": measured(2.0)})
    assert wide["bs"]["omega2"] == pytest.approx(log(2) ** 2 - 1e-4)
    for pairs in ({"a": measured()}, {"a": measured(), "b": measured(problems=["no"])}):
        with pytest.raises(ValueError, match="REFERENCE_QC"):
            v32.reference_of(pairs)


@pytest.mark.parametrize("bad", [dict(variance=(1e-4, 0, 1e-4, 1e-4)), dict(variance=(np.nan, 1e-4, 1e-4, 1e-4)), dict(scale=(1, 1, 1, 0))])
def test_a_reference_pair_without_a_positive_variance_stops(bad):
    """The mean over three pairs would hide one zero."""
    with pytest.raises(ValueError, match=r"ERROR\[REFERENCE_QC\].*b: .*not finite and positive"):
        v32.reference_of({"a": measured(), "b": measured(**bad), "c": measured()})


@pytest.mark.parametrize("value", [0.1, 0.3, 1.7])           # the mean of 20 equal logarithms may differ from them in the last digit
def test_twenty_equal_jackknife_scales_block_the_query(fitted, monkeypatch, value):
    monkeypatch.setattr(v32, "_spread", lambda values: value)
    own = v32.measure(quiet_pair(np.random.default_rng(1)), fitted[0])
    assert own.log_variance == (0.0,) * 4 and own.problems == ("the variance of a noise scale is not finite and positive",)
    found = v32.calibrate_measured(own, fitted[1])
    assert found.status == "qc_blocked" and found.tau is None


def test_twenty_equal_jackknife_scales_stop_the_fit(tuning, monkeypatch):
    monkeypatch.setattr(v32, "_spread", lambda values: 0.1)
    with pytest.raises(ValueError, match=r"ERROR\[REFERENCE_QC\].*T0: the variance of a noise scale is not finite and positive"):
        v32.fit(tuning)


def test_scaled_parameters_give_z_divided_by_tau():
    chrom = quiet_pair(np.random.default_rng(1))["chr1"]
    params = flat_params(gate="none", m0=None, tau_m=None)
    tau = dict(zip(v32.CHANNELS, (1.5, 2.0, 1.25, 3.0)))
    before, after = (v32.channel_tracks(chrom, own) for own in (params, v32.scaled(params, tau)))
    assert np.allclose(before, after * np.array(list(tau.values())), equal_nan=True)


# ── tau from second-order differences ────────────────────────────────────────

SECOND = v32.Model("second_order", "human")
X = np.arange(12_000)


def structured(rng, n=len(X), factor=1.0, change=0.0):
    """Replicates over one shared landscape. It sets the quiet zones in every pair, so that the noise does not choose them."""
    is_a = 0.06 * np.sin(2 * np.pi * X[:n, None] / 97) + noise(rng, n, SD)
    return {"chr1": eg.ChromInput(is_a, is_a + factor * noise(rng, n, SD) + np.broadcast_to(change, n)[:, None], np.zeros(n), quiet_meltron(rng, n))}


@pytest.fixture(scope="module")
def levels():
    """(parameters, {variant: reference}) of three structured tuning pairs."""
    rng = np.random.default_rng(21)
    pairs = {f"T{k}": structured(rng) for k in range(3)}
    params, _ = v32._parameters(pairs)
    return params, {model: v32.reference_of(v32._references(pairs, params, v32.Model(model, "human"))) for model in ("lag1", "second_order")}


def hats(levels, model, **options):
    found = v32.calibrate(structured(np.random.default_rng(22), **options), levels[0], levels[1][model.variant], model)
    return np.array([found.hat[channel] for channel in v32.CHANNELS])


@pytest.mark.parametrize("period", [50, 60, 75])          # 200 to 300 kb
def test_a_broad_smooth_change_raises_lag1_but_not_second_order_tau(levels, period):
    change = 0.03 * np.sin(2 * np.pi * X / period)
    lag1, second = (np.maximum(hats(levels, model, change=change), 1) / np.maximum(hats(levels, model), 1) for model in (v32.Model(), SECOND))
    assert lag1[1:].min() > 1.2                           # the failure of arm M3, on purpose
    assert second.max() <= CONTRACT["v3_2_validation"]["tau_ratio"]["max"]


@pytest.mark.parametrize("factor", [1.5, 2.0])
def test_pure_noise_is_recovered(levels, factor):
    one, more = (v32.measure(structured(np.random.default_rng(22), factor=own), levels[0], SECOND) for own in (1.0, factor))
    assert np.divide(more.scale, one.scale) == pytest.approx([factor] * 4, rel=0.1)
    low, high = {1.5: (1.2, 1.15 * 1.5), 2.0: (1.7, 2.3)}[factor]
    found = hats(levels, SECOND, factor=factor)
    assert ((low < found) & (found < high)).all(), found


def test_a_high_frequency_change_is_taken_for_noise(levels):
    """A known limit, not a wish: a treatment that alternates from bin to bin raises tau, and the check tau_treat / tau_null has to see it.

    The other limit is in the test above: excess noise that is as smooth as that change stays unseen.
    """
    ratio = hats(levels, SECOND, change=0.0007 * (-1.0) ** X) / hats(levels, SECOND)
    assert (ratio > CONTRACT["v3_2_validation"]["tau_ratio"]["max"]).all()


def test_second_differences_need_three_neighbours_in_one_quiet_run(levels, monkeypatch):
    chroms, zone = structured(np.random.default_rng(22)), np.zeros(len(X), dtype=bool)
    zone[100:107] = zone[110:115] = True
    monkeypatch.setattr(v32, "quiet_zones", lambda *_: {"chr1": zone})
    assert v32.measure(chroms, levels[0], SECOND).differences == 5 + 3
    assert v32.measure(chroms, levels[0]).differences == 6 + 4
    y = v32.channel_tracks(chroms["chr1"], levels[0])
    assert np.allclose(v32.second_differences(chroms["chr1"], levels[0])[1:-1], y[2:] - 2 * y[1:-1] + y[:-2], equal_nan=True)


def test_differences_are_taken_before_the_division(levels):
    """A level is no noise, wherever the factor of the lost pixels changes, and for every order and lag."""
    z, factor = np.full((50, 11), 5.0), np.ones((50, 11))
    factor[20:30] = 1.4
    for weights in (v32.FIRST, v32.SECOND, *map(v32.lagged, v32.LAGS)):
        steps = v32.differences((z, factor), weights, levels[0])
        assert len(steps) == 51 - len(weights) and np.abs(steps).max() == 0
    one, other = (v32.differences((np.tile(np.arange(50.0)[:, None], 11), own), v32.FIRST, levels[0]) for own in (np.ones((50, 11)), factor))
    assert np.allclose(one[:19], other[:19]) and np.allclose(one[20:29], 1.4 * other[20:29])


# ── autocorrelation ──────────────────────────────────────────────────────────

def autoregressive(rng, rho, n=40_000):
    """A pair whose difference is AR(1) noise of one variance, over the landscape of ``structured``."""
    steps, track = rng.standard_normal(n) * np.sqrt(1 - rho ** 2), np.empty(n)
    value = rng.standard_normal()
    for i, step in enumerate(steps):
        value = track[i] = rho * value + step
    is_a = 0.06 * np.sin(2 * np.pi * np.arange(n)[:, None] / 97) + noise(rng, n, SD)
    return {"chr1": eg.ChromInput(is_a, is_a + SD * track[:, None], np.zeros(n), quiet_meltron(rng, n))}


@pytest.fixture(scope="module")
def smooth(levels):
    """Three references with rho 0.90."""
    rng = np.random.default_rng(31)
    found = v32._references({f"T{k}": autoregressive(rng, 0.90) for k in range(3)}, levels[0], SECOND)
    return found, v32.reference_of(found)


@pytest.mark.parametrize("rho, expected", [(0.95, 0.70), (0.90, 1.0), (0.80, 1.45)])
def test_noise_of_another_smoothness_is_reported(levels, smooth, rho, expected):
    """The variance is the same in every pair, so the true tau is 1. Second differences cannot know that, and only the diagnostic says so.

    Noise over level is known to 5 % here (40,000 bins, few of them independent), which the limits of 20 % and 10 % follow.
    """
    references, reference = smooth
    found = v32.calibrate(autoregressive(np.random.default_rng(32), rho), levels[0], reference, SECOND)
    record = json.loads(json.dumps(found.record(references), allow_nan=False))
    assert found.status == "pass"                                # never gating
    for number, channel in enumerate(v32.CHANNELS[1:], 1):
        own = record["autocorrelation"][channel]
        assert found.observed[channel] == pytest.approx(expected, rel=0.10)
        assert own["tau_by_smoothness"] == pytest.approx(expected, rel=0.20)
        assert own["lags_bins"]["1"] == pytest.approx(rho, abs=0.05) and set(own["references"]) == set(references)
        if expected != 1:
            assert own["differs"] is True
        others = np.median([pair.second_over_first[number] for pair in references.values()])
        assert found.measured.second_over_first[number] / others == pytest.approx(1, abs=0.06)          # shows nothing


def test_the_check_of_the_autocorrelation_changes_no_tau(smooth, levels):
    references, reference = smooth
    own = v32.measure(autoregressive(np.random.default_rng(33), 0.80), levels[0], SECOND)
    plain, without = v32.calibrate_measured(own, reference), v32.calibrate_measured(replace(own, level=(), autocorrelation=()), reference)
    assert plain.tau == without.tau and plain.status == without.status
    assert plain.record()["autocorrelation"] is None and without.record(references)["autocorrelation"]["short"]["differs"] is None


def bins(number):
    return {"all": SimpleNamespace(is_a=range(number))}


def test_the_minimum_follows_the_evaluated_part_of_the_genome(monkeypatch):
    monkeypatch.setattr(v32, "MIN_DIFFERENCES", 2000)
    rules = RULES["scaled_minimum"]
    assert rules["genome_bp"] == v32.GENOME_BP and rules["floor"] == v32.FLOOR_DIFFERENCES == 500
    for species, size in v32.GENOME_BP.items():
        whole = -(-size // 4000)
        needed = lambda number: v32.needed_differences(bins(number), v32.Model("second_order", species))
        assert needed(whole) == needed(2 * whole) == 2000 and needed(whole // 2) in (1000, 1001) and needed(1) == 500
    mouse = v32.Model("second_order", "mouse")
    assert [v32.needed_differences(bins(number), mouse) for number in (153_921, 153_922, 45_529)] == [500, 501, 500]      # last: chr2
    assert v32.needed_differences(bins(704_106), SECOND) == 1960      # the 21 chromosomes of gates R and U1: 1959.25, rounded up
    assert v32.needed_differences(bins(45_529), v32.Model("lag1", "mouse")) == 2000     # arm M3 stays as it was
    for species in ("drosophila", None):
        with pytest.raises(ValueError, match=r"ERROR\[GENOME_SIZE\]"):
            v32.needed_differences(bins(10), v32.Model("second_order", species))


@pytest.mark.parametrize("quiet, blocked", [(501, True), (502, False)])
def test_499_differences_block_a_small_genome_and_500_do_not(levels, monkeypatch, quiet, blocked):
    monkeypatch.setattr(v32, "MIN_DIFFERENCES", 2000)
    monkeypatch.setattr(v32, "BLOCK_BP", 25 * eg.RESOLUTION)
    zone = np.zeros(len(X), dtype=bool)
    zone[1000:1000 + quiet] = True
    monkeypatch.setattr(v32, "quiet_zones", lambda *_: {"chr1": zone})
    found = v32.calibrate(structured(np.random.default_rng(22)), levels[0], levels[1]["second_order"], SECOND)
    assert found.measured.needed == 500 and (found.status == "qc_blocked") is blocked
    assert ("499 quiet differences, 500 needed" in found.reasons) is blocked


# ── quiet zones ──────────────────────────────────────────────────────────────

def test_quiet_bins_stay_away_from_boundaries_and_masked_bins(fitted):
    params = fitted[0]
    chrom = quiet_pair(np.random.default_rng(2), gained=(700,), lost=(1500,))["chr1"]
    coverage = np.zeros(M)
    coverage[2200:2203] = np.nan
    chroms = {"chr1": replace(chrom, coverage=coverage)}
    zone = v32.quiet_zones(chroms, {"chr1": v32.channel_tracks(chroms["chr1"], params)})["chr1"]
    assert zone.sum() > 300
    for site in (700, 1500):                # a boundary of either sample alone is enough
        assert not zone[site - v32.PEAK_GUARD:site + v32.PEAK_GUARD + 1].any()
    assert not zone[2200 - v32.MASK_GUARD:2203 + v32.MASK_GUARD].any()
    edges = np.flatnonzero(np.diff(np.concatenate([[0], zone.astype(int), [0]]))).reshape(-1, 2)
    assert (edges[:, 1] - edges[:, 0]).min() >= v32.MIN_RUN


def test_losing_many_boundaries_does_not_raise_tau(fitted):
    """The perturbation removes every boundary of A; the noise stays that of a replicate."""
    params, reference, *_ = fitted
    sites = range(100, M - 100, 150)
    plain = v32.calibrate(quiet_pair(np.random.default_rng(7)), params, reference)
    treated = v32.calibrate(quiet_pair(np.random.default_rng(7), lost=sites), params, reference)
    assert plain.status == treated.status == "pass"
    limit = CONTRACT["v3_2_validation"]["tau_ratio"]["max"]
    ratios = {channel: treated.tau[channel] / plain.tau[channel] for channel in v32.CHANNELS}
    assert max(ratios.values()) <= limit, (ratios, plain.record(), treated.record())


def test_a_lost_boundary_leaves_no_step_outside_its_guard(fitted):
    """The flank boxes of the detrending reach 76 bins at 300 kb. Their edges must not turn a far boundary into noise."""
    sites = range(100, M - 100, 150)
    plain, treated = (quiet_pair(np.random.default_rng(7), lost=lost)["chr1"] for lost in ((), sites))
    x = np.arange(M - 1)
    apart = np.abs(x[:, None] - np.array(sites)).min(axis=1)
    outside = (apart > v32.PEAK_GUARD) & (np.abs(x[:, None] + 1 - np.array(sites)).min(axis=1) > v32.PEAK_GUARD)
    steps = [np.diff(v32.channel_tracks(chrom, fitted[0]), axis=0)[outside] for chrom in (plain, treated)]
    assert np.isfinite(steps[0]).all(axis=1).sum() > 1000
    assert np.allclose(steps[0][:, 1:], steps[1][:, 1:], atol=1e-6, equal_nan=True)
    far = [np.diff(eg._raw_tracks(chrom).detrended, axis=0)[outside] for chrom in (plain, treated)]
    assert np.nanmax(np.abs(far[1] - far[0])) > SD                # the detrended tracks do carry those edges


def test_the_noise_tracks_have_the_gaps_of_the_detrended_ones(fitted):
    chrom = quiet_pair(np.random.default_rng(2))["chr1"]
    is_a = chrom.is_a.copy()
    is_a[2200:2230] = np.nan
    chrom = replace(chrom, is_a=is_a)
    detrended = eg._raw_tracks(chrom).detrended
    for channel, band in enumerate(eg.BANDS.values(), 1):
        known = np.isfinite(detrended[:, band]).all(axis=1)
        assert known.any() and not known[2200:2230].any()
        assert np.array_equal(np.isfinite(v32.channel_tracks(chrom, fitted[0])[:, channel]), known)


def test_swapping_the_samples_changes_nothing(fitted):
    chrom = quiet_pair(np.random.default_rng(3), 2 * SD)["chr1"]
    one, other = (v32.measure({"chr1": own}, fitted[0]) for own in (chrom, replace(chrom, is_a=chrom.is_b, is_b=chrom.is_a)))
    assert one.scale == pytest.approx(other.scale) and one.quiet_bins == other.quiet_bins


def test_more_noise_gives_more_tau_and_then_a_block(fitted):
    """The bounds are wide because 3000 bins are: tau is shrunk by its own variance here. test_pure_noise_is_recovered has 12,000."""
    params, reference, *_ = fitted
    found = [v32.calibrate(quiet_pair(np.random.default_rng(8), factor * SD), params, reference) for factor in (1, 2, 8)]
    assert [own.status for own in found] == ["pass", "pass", "qc_blocked"]
    assert all(1.2 < found[1].tau[channel] < 2.5 and found[0].tau[channel] < found[1].tau[channel] for channel in v32.CHANNELS)


def test_a_short_genome_is_blocked_not_guessed(fitted):
    found = v32.calibrate(quiet_pair(np.random.default_rng(4), n=1200), *fitted[:2])
    assert found.status == "qc_blocked" and "quiet blocks" in found.reasons[0] and found.tau is None


# ── fit ──────────────────────────────────────────────────────────────────────

def test_a_tuning_pair_is_never_its_own_reference(tuning, monkeypatch):
    used, real = [], eg.fit_null_params
    monkeypatch.setattr(eg, "fit_null_params", lambda pairs: (used.append(frozenset(pairs)), real(pairs))[1])
    _, reference, _, default = v32.fit(tuning)
    everyone = frozenset(tuning)
    assert used[0] == everyone and set(used[1:]) == {everyone - {name} for name in tuning}
    reduced, _ = v32._parameters({name: tuning[name] for name in ("T1", "T2")})
    others = v32.reference_of({name: v32.measure(tuning[name], reduced) for name in ("T1", "T2")})
    expected = v32.calibrate(tuning["T0"], reduced, others)
    assert default["pairs"]["T0"]["calibration"]["hat_tau"] == expected.record()["hat_tau"]
    assert set(reference["bs"]["scales"]) == everyone
    assert default["call_threshold"] == max(own["t_j"] for own in default["pairs"].values()) >= eg.PEAK_HEIGHT


def test_a_blocked_tuning_pair_stops_the_fit(tuning):
    loud = {**tuning, "T2": quiet_pair(np.random.default_rng(6), 12 * SD)}
    with pytest.raises(ValueError, match="REFERENCE_QC.*T2"):
        v32.fit(loud)


# ── command line ─────────────────────────────────────────────────────────────

def write_sidecar(table, pair, side, sample, hashes):
    """The record that pair_masked_is.write_pair leaves beside a table."""
    masked_is.sidecar(table).write_text(json.dumps({
        "schema": masked_is.SCHEMA, "mask_mode": masked_is.JOINT, "rules": masked_is.rules(), "pair": pair, "side": side, "sample": sample,
        "chroms": ["chr1"], "cool_sha256": hashes, "table_sha256": masked_is.sha256(table)}))


def hashes_of(root, name):
    return {side: [masked_is.sha256(root / f"{name}_{side}.cool")] for side in "ab"}


def add_sidecars(root, name):
    unit = "Q" if name == "LOUD" else name            # both queries are of the samples Q_rep1 and Q_rep2
    for number, side in enumerate("ab", 1):
        write_sidecar(root / f"{name}_{side}.tsv", name, side, f"{unit}_rep{number}", hashes_of(root, name))


@pytest.fixture(scope="module")
def project(tuning, tmp_path_factory):
    root, rng = tmp_path_factory.mktemp("v32"), np.random.default_rng(9)
    queries = {"Q": quiet_pair(rng, 1.5 * SD, gained=(500, 1500), lost=(2500,)), "LOUD": quiet_pair(rng, 12 * SD)}
    return write_project(root, rng, tuning, queries)


def write_project(root, rng, tuning, queries, gaps=()):
    """Three tuning pairs and the queries on disk. The bins of ``gaps`` have no weight in the matrix of A."""
    rows = [write_pair(root, name, chroms["chr1"], rng) for name, chroms in {**tuning, **queries}.items()]
    for name in (*tuning, *queries) if gaps else ():
        with h5py.File(root / f"{name}_a.cool", "r+") as handle:
            weight = handle["bins/weight"][:]
            weight[list(gaps)] = np.nan
            handle["bins/weight"][:] = weight
    for name in (*tuning, *queries):
        add_sidecars(root, name)
    pd.DataFrame(rows[:3], columns=["pair_id", "is_a", "is_b", "cool_a", "cool_b", "meltron_tables"]
                 ).to_csv(root / "manifest.tsv", sep="\t", index=False)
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
    fit_null(root, "null.json", "lag1")
    return root


def fit_null(root, out, variant):
    v32.main(["fit-null", *map(str, ("--manifest", root / "manifest.tsv", "--null-pairs", root / "pairs.tsv",
              "--sample-units", root / "units.tsv", "--chrom-sizes", root / "sizes", "--pair-qc", root / "qc.json",
              "--target-cis", 300, "--variant", variant, "--out", root / out))])


def run(monkeypatch, project, out, query="Q", **changes):
    """Exit code of one call; its files are in ``out``."""
    codes, real = [], caller.main
    with monkeypatch.context() as patch:
        patch.setattr(caller, "main", lambda: codes.append(real()))
        call(patch, project, out, **{"caller-mode": "v3_2_adaptive", "is-a": project / f"{query}_a.tsv", "is-b": project / f"{query}_b.tsv",
                                     "cool-a": project / f"{query}_a.cool", "cool-b": project / f"{query}_b.cool",
                                     "meltron-tables": project / f"{query}_m.tsv", "is-pair": query, **changes})
    return codes[0]


def test_a_call_carries_its_tau_and_its_mask(project, tmp_path, monkeypatch):
    assert not run(monkeypatch, project, tmp_path / "out")
    loci = pd.read_csv(tmp_path / "out/x_is_change_loci.tsv", sep="\t")
    record = json.loads((tmp_path / "out/x_is_change_loci.ebmg.json").read_text())
    assert (record["caller_mode"], record["caller_version"], record["status"]) == ("v3_2_adaptive", "3.2", "success")
    assert record["is_mask"]["mask_mode"] == masked_is.JOINT and record["calibration"]["status"] == "pass"
    assert record["call_threshold"] == json.loads((project / "null.json").read_text())["default_call"]["call_threshold"]
    for channel, tau in record["calibration"]["tau"].items():
        assert tau > 1 and np.allclose(loci[f"tau_{channel}"], tau)
    called = set((loci.loc[loci["called_default"], "summit"] // RES).astype(int))
    assert {500, 1500, 2500} <= called


@pytest.mark.parametrize("variant", ["second_order", "valid_fraction", "second_order_valid_fraction"])
def test_every_variant_runs_from_the_fit_to_the_call(project, tmp_path, monkeypatch, variant):
    fit_null(project, f"{variant}.json", variant)
    params, null = v32.load_null_params(project / f"{variant}.json")
    assert null["variant"] == variant and bool(null["reference"]) == ("second_order" in variant)
    assert (null["valid_fraction"] is not None) == ("valid_fraction" in variant)
    assert not run(monkeypatch, project, tmp_path / "out", **{"null-params-json": project / f"{variant}.json"})
    record = json.loads((tmp_path / "out/x_is_change_loci.ebmg.json").read_text())
    assert (record["variant"], record["status"]) == (variant, "success")
    assert (record["valid_fraction"] is not None) == ("valid_fraction" in variant)
    tau = set(record["calibration"]["tau"].values())
    assert min(tau) > 1 if "second_order" in variant else tau == {1.0}
    loci = pd.read_csv(tmp_path / "out/x_is_change_loci.tsv", sep="\t")
    assert {500, 1500, 2500} <= set((loci.loc[loci["called_default"], "summit"] // RES).astype(int))


def test_a_blocked_pair_leaves_a_record_and_no_table(project, tmp_path, monkeypatch):
    out = tmp_path / "out"
    assert run(monkeypatch, project, out, "LOUD") == v32.BLOCKED_EXIT == 4
    record = json.loads((out / "x_is_change_loci.ebmg.json").read_text())
    assert record["status"] == "qc_blocked" and record["reasons"] and record["calibration"]["tau"] is None and record["outputs"] == {}
    assert not [path.name for path in out.iterdir() if path.suffix in (".tsv", ".bed")]


def test_a_degenerate_variance_ends_the_call_with_code_4(project, tmp_path, monkeypatch):
    monkeypatch.setattr(v32, "_spread", lambda values: 0.1)
    assert run(monkeypatch, project, tmp_path / "out") == 4
    record = json.loads((tmp_path / "out/x_is_change_loci.ebmg.json").read_text())
    assert record["status"] == "qc_blocked" and "the variance of a noise scale is not finite and positive" in record["reasons"]
    assert not (tmp_path / "out/x_is_change_loci.tsv").exists()


def write_mcool(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    for number, size in enumerate((RES, 5 * RES)):
        starts = np.arange(M * RES // size) * size
        cooler.create_cooler(f"{path}::resolutions/{size}", pd.DataFrame({"chrom": "chr1", "start": starts, "end": starts + size, "weight": 1.0}),
                             pd.DataFrame({"bin1_id": [0], "bin2_id": [0], "count": [1]}), mode="a" if number else "w")


def staged(project, tmp_path, monkeypatch, query, arm):
    """(module v32_dev, one cell of a development arm with its tables and matrices, its split)."""
    from benchmark import v32_dev as dev
    monkeypatch.setattr(dev.v31, "CHROMS", ("chr1",))
    view, split, samples = dev.arm_of("R", arm, tmp_path / "dev", tmp_path / "outputs"), "call_rep1", ("Q_rep1", "Q_rep2")
    view.queries = {split: samples}
    tables = view.tables(split, samples)
    tables[0].parent.mkdir(parents=True)
    for side, sample, table in zip("ab", samples, tables):
        shutil.copyfile(project / f"{query}_{side}.tsv", table)
        write_sidecar(table, split, side, sample, hashes_of(project, query))
        cool, = map(Path, view.balanced(view.results, sample))
        cool.parent.mkdir(parents=True)
        shutil.copyfile(project / f"{query}_{side}.cool", cool)
        write_mcool(view.matched(split) / f"{side.upper()}.mcool")
    return dev, view, split


def test_code_4_goes_from_the_caller_through_the_harness_to_the_evaluation(project, tmp_path, monkeypatch):
    """Caller, snap_adapter as its own process, outcomes.tsv, and the reader of v32_dev.py."""
    from benchmark import schema
    dev, view, split = staged(project, tmp_path, monkeypatch, "LOUD", "M4")
    fit_null(project, "code_4.json", "second_order")
    tables = view.tables(split, view.queries[split])
    code = run(monkeypatch, project, tmp_path / "call", "LOUD", **{"null-params-json": project / "code_4.json",
        "is-a": tables[0], "is-b": tables[1], "is-pair": split, "out-primary": view.loci(split)})
    assert code == 4 and view.check_call(split, code) == "qc_blocked"
    for wrong in (0, 1):
        with pytest.raises(ValueError, match=r"ERROR\[EXIT_CODE\]"):
            view.check_call(split, wrong)

    done = subprocess.run([str(part) for part in dev.cell_command(view, split, "abc")], capture_output=True, text=True)
    assert done.returncode == 4, done.stderr
    path = view.cell(split) / "calls/outcomes.tsv"
    rows = schema.read_table(path)
    assert rows["outcome"].tolist() == ["qc_blocked"] * 2 and rows["exit_code"].tolist() == [4, 4]
    assert not list(path.parent.glob("*.boundary.tsv"))
    view.record_exit(split, done.returncode)
    outcome, reason = view.status(split)
    assert outcome == "qc_blocked" and reason and dev.overall(["pass", outcome]) == "qc_blocked"

    for wrong in (0, 1):
        view.record_exit(split, wrong)
        with pytest.raises(ValueError, match=r"ERROR\[EXIT_CODE\]"):
            view.status(split)
    view.record_exit(split, 4)
    for changes in ({"exit_code": 1}, {"outcome": "success", "exit_code": 0}):
        schema.write_table(rows.assign(**changes), path)
        with pytest.raises(ValueError, match=r"ERROR\[EXIT_CODE\]"):
            view.status(split)


# ── real gaps, from the fit to the evaluation (audit of commit 3f451a1) ──────

GAPS = (*range(200, 230), 800, 801, *range(1100, 1103), 1900, 1901)
BESIDE = 1095             # its 32 kb diamond loses 3 of 8 columns to the gap 1100..1102, which is below the limit of 0.64


def with_gaps(chroms):
    """The gaps as the matrices leave them: no insulation and no weight."""
    chrom = chroms["chr1"]
    tracks = [values.copy() for values in (chrom.is_a, chrom.is_b, chrom.coverage)]
    for values in tracks:
        values[list(GAPS)] = np.nan
    return {"chr1": eg.ChromInput(*tracks, chrom.meltron)}


@pytest.fixture(scope="module")
def gapped(tmp_path_factory):
    rng, root = np.random.default_rng(41), tmp_path_factory.mktemp("gapped")
    query = quiet_pair(rng, 1.5 * SD, gained=(500, BESIDE, 1500), lost=(2500,))
    query["chr1"].is_b[BESIDE - 1:BESIDE + 2, 5:] -= 0.3 * NARROW[:, None]          # so the median changes with the number of scales
    write_project(root, rng, {f"T{k}": with_gaps(quiet_pair(rng)) for k in range(3)}, {"Q": with_gaps(query)}, GAPS)
    fit_null(root, "m6.json", "second_order_valid_fraction")
    return root


def test_real_gaps_from_the_fit_to_the_evaluation(gapped, tmp_path, monkeypatch):
    """One run of arm M6 for the findings P0-1, P0-2 and P1-1. Each block fails on commit 3f451a1."""
    from benchmark.adapters import base, snap_adapter
    dev, view, split = staged(gapped, tmp_path, monkeypatch, "Q", "M6")
    used, real = [], v32._scale_tracks
    monkeypatch.setattr(v32, "_scale_tracks", lambda *args: (used.append((args, real(*args))), used[-1][1])[1])
    tables = view.tables(split, view.queries[split])
    code = run(monkeypatch, gapped, tmp_path / "call", "Q", **{"null-params-json": gapped / "m6.json",
        "is-a": tables[0], "is-b": tables[1], "is-pair": split, "out-primary": view.loci(split)}) or 0
    assert view.check_call(split, code) == "success"
    record, loci = view.run_record(split), pd.read_csv(view.loci(split), sep="\t")
    shares = json.loads((gapped / "m6.json").read_text())["valid_fraction"]["shares"]
    model, path = v32.Model("second_order_valid_fraction", "human", shares), lambda name: str(gapped / name)
    chrom = eg.load_chromosomes(path("Q_a.tsv"), path("Q_b.tsv"), [path("Q_a.cool")], [path("Q_b.cool")], [path("Q_m.tsv")],
                                {"chr1": M * RES})["chr1"]
    masked = [np.where(vf.geometry(chrom)[0] < vf.MIN_FRACTION, np.nan, side) for side in (chrom.is_a, chrom.is_b)]

    # P0-1: the table reports the strength of the masked tracks, also where the unmasked ones give another value
    at = loci.set_index((loci["summit"] // RES).astype(int))
    assert {500, BESIDE, 1500, 2500} <= set(at.index[at["called_default"].astype(bool)])
    for x, row in at.iterrows():
        assert [row["bs_a"], row["bs_b"]] == pytest.approx([v32.strength.boundary_strength(side, x) for side in masked], abs=1e-6)
    assert abs(at.loc[BESIDE, "bs_b"] - v32.strength.boundary_strength(chrom.is_b, BESIDE)) > 0.05

    # P0-2: bins without a score and their halo are no units, neither of the query nor of a tuning pair; R6 still counts them
    domains = pd.read_csv(f"{view.loci(split)}.domains.tsv.gz", sep="\t")
    lost = [*range(158, 179), *range(251, 272)]
    assert domains.loc[lost, "eligible"].eq(0).all() and domains.loc[range(161, 179), "evaluable"].eq(1).all()
    assert record["guard"]["low_valid_fraction_bins"] >= len(lost)
    boundary = v32.strength.BoundaryStrengthSettings()
    assert v32.tuning_scores({"chr1": chrom}, v32.load_null_params(gapped / "m6.json")[0], boundary, model).units == record["units"]["eligible_20kb"]

    # P1-1: the differences behind tau are divided by the P of each diamond, not by its average with the flanks
    share, gain = vf.geometry(chrom)
    (_, _, lambdas), (_, factor) = next(own for own in used if len(own[0]) == 3 and own[0][2] is not None)
    expected = np.sqrt(1 + np.repeat([lambdas[name] for name in v32.CHANNELS[1:]], [3, 3, 4]) * (gain - 1))
    assert (gain[190:200] > 1.1).any() and np.allclose(factor[:, 1:][share >= vf.MIN_FRACTION], expected[share >= vf.MIN_FRACTION])

    # the cell of the harness and the null rate, over both denominators
    monkeypatch.setattr(base, "common_direction", lambda context, chroms, points: (["unresolved"] * len(points), np.zeros(len(points))))
    context = base.Context(view.matched(split) / "A.mcool", view.matched(split) / "B.mcool", *view.harness_name(split), view.cell(split) / "calls",
                           ["chr1"], 1, parameters={"snap_loci": view.loci(split), "snap_is_a": tables[0], "snap_is_b": tables[1], "snap_commit": "x"})
    assert base.run_cell(snap_adapter, context) == "success", context.log_path.read_text()
    view.record_exit(split, 0)
    assert view.status(split) == ("success", "")
    verdict, rate = dev.null_rates(view, split, {"chr1": M * RES}, 0.01)
    assert (rate["units"], rate["baseline_units"]) == (record["units"]["eligible_20kb"], record["units"]["evaluable_20kb"])
    assert rate["units"] < rate["baseline_units"] and rate["baseline_value"] < rate["value"]
    assert rate["value"] == rate["calls"] / rate["units"] and rate["baseline_value"] == rate["calls"] / rate["baseline_units"]
    assert verdict == ("pass" if rate["value"] <= 0.01 else "fail")


@pytest.mark.parametrize("change, message", [("no sidecar", r"ERROR\[IS_MASK\]"), ("v3.1 mode", "not a ebmg_v31_null"), ("gate", "no gate"),
    ("pair", r"ERROR\[IS_MASK\].*pair Q, T0 needed"), ("no pair", r"ERROR\[IS_MASK\].*which pair"),
    ("samples", r"ERROR\[IS_MASK\].*sample Q_rep1, Q_rep2 needed"), ("pair for v3.1", "--is-pair belongs to")])
def test_wrong_inputs_are_refused(project, tmp_path, monkeypatch, change, message):
    changes = {"no sidecar": {"is-a": tmp_path / "legacy.tsv"}, "v3.1 mode": {"caller-mode": "v3_1_1d", "is-pair": None},
               "pair": {"is-pair": "T0"}, "no pair": {"is-pair": None}, "samples": {"samples": ("Q_rep2", "Q_rep1")},
               "pair for v3.1": {"caller-mode": "v3_1_1d"}, "gate": {"gate-mode": "1d_only"}}[change]
    (tmp_path / "legacy.tsv").write_bytes((project / "Q_a.tsv").read_bytes())
    with pytest.raises(ValueError, match=message):
        run(monkeypatch, project, tmp_path / "out", **changes)
    assert not (tmp_path / "out/x_is_change_loci.tsv").exists()


def test_an_edited_parameter_file_is_refused(project, tmp_path):
    record = json.loads((project / "null.json").read_text())
    v32.load_null_params(project / "null.json")
    lower = {**record["reference"], "bs": {**record["reference"]["bs"], "omega2": 1e-6}}
    for change, message in (({"constants": {**record["constants"], "max_tau": 9}}, "other constants"), ({"reference": lower}, "contradicts"),
                            ({"variant": "second_order"}, "other constants"), ({"variant": None}, "does not name a variant"),
                            ({"valid_fraction": {"shares": dict.fromkeys(v32.CHANNELS, 1.0)}}, "needs one lambda"),
                            ({"schema": "ebmg_v31_null_params"}, "is not a"), ({"schema_version": 1}, "is not a"), ({"code_sha256": {}}, "another version")):
        (tmp_path / "edited.json").write_text(json.dumps({**record, **change}))
        with pytest.raises(ValueError, match=message):
            v32.load_null_params(tmp_path / "edited.json")


@pytest.mark.parametrize("value", [0.0, -1e-9, None, float("nan"), float("inf")])
@pytest.mark.parametrize("place", ["log_variances", "scales", "centre_log_variance", "centre", "omega2", "log_variance", "scale"])
def test_frozen_noise_has_to_be_finite_and_positive(project, tmp_path, place, value):
    record = json.loads((project / "null.json").read_text())
    own = record["reference"]["short"]
    if place in ("log_variances", "scales"):
        own[place]["T1"] = value
    elif place in ("log_variance", "scale"):
        record["default_call"]["pairs"]["T1"]["calibration"]["measured"][place]["short"] = value
    else:
        own[place] = value
    (tmp_path / "edited.json").write_text(json.dumps(record))
    with pytest.raises(ValueError, match=r"ERROR\[NOISE_SCALE\].*not finite and positive"):
        v32.load_null_params(tmp_path / "edited.json")


def test_frozen_noise_names_every_pair_and_agrees_with_its_mean(project, tmp_path):
    for change, message in ((lambda own: own.pop("log_variances"), "NOISE_SCALE.*do not name every tuning pair"),
                            (lambda own: own["log_variances"].pop("T2"), "NOISE_SCALE.*do not name every tuning pair"),
                            (lambda own: own["log_variances"].update(T2=own["log_variances"]["T2"] * 2), "contradicts")):
        record = json.loads((project / "null.json").read_text())
        change(record["reference"]["bs"])
        (tmp_path / "edited.json").write_text(json.dumps(record))
        with pytest.raises(ValueError, match=message):
            v32.load_null_params(tmp_path / "edited.json")
