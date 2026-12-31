"""EBMG-GLS caller on synthetic insulation tracks: falsification gates, locked formulas, null fit."""
from dataclasses import replace
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest
from scipy.signal import find_peaks

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import boundary_strength_state as strength
import ebmg_gls_caller as eg

N = 18_000
S = len(eg.SCALES)
SPACING = 85              # beyond the widest detrending window (2 h = 76 bins)
FIRST = 100


def noise(rng, n=N, sd=0.05):
    """Replicate noise: a part shared by all scales, one per band, one per scale, smooth along the genome."""
    parts = rng.standard_normal((n + 4, 1)) + np.repeat(rng.standard_normal((n + 4, 3)), [3, 3, 4], axis=1)
    white = (parts + 0.5 * rng.standard_normal((n + 4, S))) / 1.5
    return sd * sum(white[k:n + k] for k in range(5)) / np.sqrt(5)


NARROW = np.array([0.5, 1.0, 0.5])


def pair(rng, n=N, sites=(), depth=0.0, meltron=None, coverage=None, shape=NARROW):
    """B = A + noise; a site gains a boundary of the given depth (negative: loses one)."""
    is_a = noise(rng, n)
    is_b = is_a + noise(rng, n)
    half = len(shape) // 2
    for site in sites:
        is_b[site - half:site + half + 1] -= depth * shape[:, None]
    return eg.ChromInput(is_a, is_b, coverage, meltron)


def quiet_meltron(rng, n=N, loud=0.10):
    """Most bins have no Meltron window at all, as in a calibrated background."""
    return np.where(rng.random(n) < loud, rng.exponential(4.0, n), 0.0)


@pytest.fixture(scope="module")
def null():
    rng = np.random.default_rng(1)
    pairs = {f"T{k}": {"chr1": pair(rng, meltron=quiet_meltron(rng), coverage=rng.normal(0, 0.4, N))} for k in range(3)}
    params, diagnostics = eg.fit_null_params(pairs)
    return pairs, params, diagnostics


def flat_params(**changes):
    """Unit noise, no strata, gate at M_0 = 5."""
    values = dict(coverage_edges=(), sigma_bs=(1.0,) * 6, sigma_is=((1.0,) * 6,) * S,
                  corr_is=tuple(map(tuple, np.eye(S))), r0=0.0, silent_threshold=0.0, gate="meltron", m0=5.0, tau_m=1.0)
    return eg.NullParams(**{**values, **changes})


# ── falsification gates ──────────────────────────────────────────────────────

def test_gate_1_a_null_shrunk_100_fold_has_no_peak(null):
    """A percentile caller returns the same peaks at any scale; frozen null units must not."""
    pairs, params, _ = null
    counts = []
    for chroms in pairs.values():
        chrom = chroms["chr1"]
        full, _ = eg.call_ebmg_gls_peaks(chroms, params, "1d_only")
        shrunk = replace(chrom, is_a=np.zeros_like(chrom.is_a), is_b=0.01 * (chrom.is_b - chrom.is_a))
        same = replace(shrunk, is_b=100 * shrunk.is_b)
        assert len(full) > 0 and len(eg.call_ebmg_gls_peaks({"chr1": same}, params, "1d_only")[0]) > 0
        for mode in eg.GATE_MODES:
            counts.append(len(eg.call_ebmg_gls_peaks({"chr1": shrunk}, params, mode)[0]))
    print("gate 1: peaks at 0.01x =", counts)
    assert counts == [0] * 6


def density_run(params, n_sites, depth=0.6, shape=NARROW, marked=False):
    """``marked``: Meltron covers every boundary, so the silent zone leaves them out."""
    rng = np.random.default_rng(7)
    sites = FIRST + SPACING * np.arange(n_sites)
    chrom = pair(rng, sites=sites, depth=depth, meltron=quiet_meltron(rng), coverage=np.zeros(N), shape=shape)
    if marked:
        chrom.meltron[(sites[:, None] + np.arange(-12, 13)).ravel()] = 40
    scores = eg.score_chromosome(chrom, params)
    return sites, scores, eg.peaks_of("chr1", scores)


def recalled(peaks, sites):
    gained = peaks.loc[peaks["caller_direction"].eq(1), "bin"].to_numpy()
    return np.array([np.abs(gained - site).min(initial=N) <= 1 for site in sites])


def test_gate_2_many_boundaries_do_not_suppress_each_other(null):
    _, params, _ = null
    (few, sparse, few_peaks), (many, dense, many_peaks) = (density_run(params, k) for k in (10, 200))
    np.testing.assert_array_equal(few, many[:10])
    before, after = sparse.score[few, 1], dense.score[few, 1]
    drift = np.abs(after / before - 1)
    print(f"gate 2: largest score drift {drift.max():.4%}, recall {recalled(few_peaks, few).mean():.0%} -> "
          f"{recalled(many_peaks, few).mean():.0%} (first 10), {recalled(many_peaks, many).mean():.0%} (all 200)")
    assert drift.max() < 0.02
    assert recalled(few_peaks, few).all() and recalled(many_peaks, few).all() and recalled(many_peaks, many).all()


def test_gate_2_limit_wide_weak_boundaries_drift_more_but_are_all_found(null):
    """Known limit: the detrending lobes of many wide boundaries move the silent median a little.

    The 2 percent of gate 2 hold for sharp boundaries only; here the drift is several percent.
    """
    _, params, _ = null
    wide = 1 - np.abs(np.arange(-5, 6)) / 6
    (few, sparse, few_peaks), (many, dense, many_peaks) = (
        density_run(params, k, depth=0.2, shape=wide, marked=True) for k in (10, 200))
    drift = np.abs(dense.z_1d[few, 1] / sparse.z_1d[few, 1] - 1)
    print(f"gate 2 limit: largest drift {drift.max():.4%}, recall {recalled(many_peaks, many).mean():.0%}")
    assert drift.max() < 0.10
    assert recalled(few_peaks, few).all() and recalled(many_peaks, few).all()


# ── raw tracks ───────────────────────────────────────────────────────────────

def test_half_width_per_scale():
    assert [eg.detrend_half_bins(s) for s in eg.SCALES] == [4, 8, 12, 15, 19, 22, 26, 30, 34, 38]
    assert eg.detrend_half_bins(4000) == 2


@pytest.mark.parametrize("scale", eg.SCALES)
def test_a_flat_broad_shift_is_removed(scale):
    h = eg.detrend_half_bins(scale)
    flat = eg.detrend_is(np.full(400, 0.7), scale)
    np.testing.assert_allclose(flat[2 * h:400 - 2 * h], 0, atol=1e-12)
    assert np.isnan(flat[[0, -1]]).all()


def test_a_broad_shift_gives_no_peak_inside():
    is_a = np.random.default_rng(0).normal(0, 0.02, (3000, S))
    is_b = is_a.copy()
    is_b[1000:2000] -= 3.0
    chrom = eg.ChromInput(is_a, is_b, None, np.zeros(3000))
    peaks, _ = eg.call_ebmg_gls_peaks({"chr1": chrom}, flat_params(sigma_bs=(.05,) * 6, sigma_is=((.05,) * 6,) * S), "1d_only")
    assert not peaks["bin"].between(1080, 1920).any()


def test_detrending_matches_the_definition_with_gaps():
    rng = np.random.default_rng(3)
    values = rng.normal(size=200)
    values[rng.random(200) < 0.12] = np.nan
    for scale in (32_000, 120_000):
        h, got = eg.detrend_half_bins(scale), eg.detrend_is(values, scale)
        for x in range(200):
            left, right = ([values[i] if 0 <= i < 200 else np.nan for i in side]
                           for side in (range(x - 2 * h, x - h), range(x + h + 1, x + 2 * h + 1)))
            enough = min(np.isfinite(left).mean(), np.isfinite(right).mean()) >= 0.8 - 1e-12
            expected = values[x] - 0.5 * (np.nanmean(left) + np.nanmean(right)) if enough else np.nan
            np.testing.assert_allclose(got[x], expected, atol=1e-12)


def test_strength_track_equals_the_locked_formula():
    rng = np.random.default_rng(4)
    values = rng.normal(size=(300, S))
    values[rng.random(values.shape) < 0.1] = np.nan
    values[140:150] = np.nan
    bs, share = eg.boundary_strength_track(values, chunk=37)
    checked = 0
    for x in range(300):
        if strength.evaluable(values, x):
            assert bs[x] == pytest.approx(strength.boundary_strength(values, x), abs=1e-12) and share[x] >= 0.8
            checked += 1
    assert checked > 100


def test_the_sign_check_warns_when_the_tracks_disagree(null, monkeypatch):
    pairs, params, diagnostics = null
    assert all(value > 0 for value in diagnostics["sign_check"].values())
    chrom = pairs["T0"]["chr1"]
    assert not eg.call_ebmg_gls_peaks({"chr1": chrom}, params)[1]["warnings"]
    original = eg.boundary_strength_track
    monkeypatch.setattr(eg, "boundary_strength_track", lambda values: (-original(values)[0], original(values)[1]))
    assert "expected a positive value" in eg.call_ebmg_gls_peaks({"chr1": chrom}, params)[1]["warnings"][0]
    empty = eg.ChromInput(np.zeros((500, S)), np.zeros((500, S)), np.zeros(500), np.zeros(500))
    assert not eg.call_ebmg_gls_peaks({"chr1": empty}, params)[1]["warnings"]     # nothing to correlate


# ── fusion ───────────────────────────────────────────────────────────────────

def ill_conditioned():
    """Neighbouring scales correlate at 0.97, as on chr19; inversion then gives negative weights."""
    return np.exp(-0.03 * np.subtract.outer(np.arange(S), np.arange(S)) ** 2)


def test_equal_weights_stay_positive_where_inversion_fails():
    corr = ill_conditioned()
    inverted = np.linalg.solve(corr[6:, 6:] + 0.05 * np.eye(4), np.ones(4))
    assert inverted.min() < 0
    base = np.full((1, S), 1.0)
    reference = eg.fuse_bands(base, corr)[0][0, 1]
    for scale in range(S):
        raised = base.copy()
        raised[0, scale] += 5
        assert eg.fuse_bands(raised, corr)[0][0, 1] >= reference
    only = np.full((1, S), np.nan)
    only[0, 6:] = 2.0
    assert eg.fuse_bands(only, corr)[0][0, 1] == pytest.approx(8 / np.sqrt(corr[6:, 6:].sum()))


def test_missing_scales_use_the_matching_part_of_the_matrix():
    corr = ill_conditioned()
    z = np.full((1, S), np.nan)
    z[0, [6, 9]] = 3.0
    score, support = eg.fuse_bands(z, corr)
    assert score[0].tolist() == [0, pytest.approx(6 / np.sqrt(2 + 2 * corr[6, 9]))]
    assert support[0, 1].tolist() == [False, False, True]


def test_a_band_needs_two_scales_of_one_sign():
    z = np.zeros((3, S))
    z[0, 0] = 9.0                   # one scale only
    z[1, :2] = 0.51
    z[2, 3:6] = [-2, -2, 5]         # two weak scales against one
    score, support = eg.fuse_bands(z, np.eye(S))
    assert score[0].tolist() == [0, 0] and not support[0].any()
    assert score[1, 0] == 0 and score[1, 1] == pytest.approx(1.02 / np.sqrt(3))
    assert support[2, 0, 1] and score[2, 0] == 0        # consistent, but the band sum points the other way


def test_directions_never_mix(null):
    _, params, _ = null
    rng = np.random.default_rng(5)
    is_a = noise(rng) * 0.1
    is_b = is_a.copy()
    is_b[500] -= 1.0
    is_b[700] += 1.0
    chrom = eg.ChromInput(is_a, is_b, np.zeros(N), np.zeros(N))
    peaks, _ = eg.call_ebmg_gls_peaks({"chr1": chrom}, params)
    strongest = peaks.sort_values("locus_score", ascending=False).head(2).set_index("bin")
    assert strongest["caller_direction"].to_dict() == {500: 1, 700: -1}
    assert (np.sign(strongest["delta_bs"]) == strongest["caller_direction"]).all()


def test_kernel_and_gap_weight():
    np.testing.assert_allclose(eg.KERNEL, [0.06136, 0.24477, 0.38774, 0.24477, 0.06136], atol=5e-6)
    assert eg.KERNEL.sum() == pytest.approx(1, abs=1e-15)
    np.testing.assert_allclose(eg.gap_weight(np.array([0, .5, .65, .8, 1])), [0, 0, .5, 1, 1], atol=1e-12)


def test_a_gap_gives_no_peak_and_no_nan(null):
    _, params, _ = null
    rng = np.random.default_rng(6)
    chrom = pair(rng, sites=[1000], depth=1.0, meltron=np.zeros(N))
    chrom.is_a[1010:1100] = np.nan
    coverage = np.zeros(N)
    coverage[2000:2050] = np.nan
    chrom = replace(chrom, coverage=coverage)
    scores = eg.score_chromosome(chrom, params)
    assert np.isfinite(scores.score).all() and (scores.score >= 0).all()
    assert (scores.z_raw[1010:1100] == 0).all() and (scores.z_raw[2000:2050] == 0).all()
    assert scores.w_gap[1000] < 1 and scores.w_gap[500] == 1


def test_a_rejected_bin_leaks_nothing_into_its_neighbours(null):
    """ICE rejected bins 400-404, but the IS table still has numbers there; they may not matter."""
    import call_is_change_loci as caller
    from cworld_is_config import parse_cworld_is_settings
    import yaml
    config = yaml.safe_load((REPO / "config/config.yaml").read_text())
    settings = caller.parse_is_change_settings(config, parse_cworld_is_settings(config))
    _, params, _ = null
    n, masked = 1200, slice(400, 405)
    base = pair(np.random.default_rng(31), n, sites=[394], depth=0.06, meltron=np.zeros(n))
    base.is_b[799:802] -= 0.8 * NARROW[:, None]          # a clear one far away, so that the tables are not empty
    coverage = np.zeros(n)
    coverage[masked] = np.nan
    regions = pd.DataFrame({"region_id": [1], "chrom": "chr1", "region_start": [350 * 4000], "region_end": [450 * 4000]})
    bins = pd.DataFrame({"chrom": "chr1", "start": np.arange(n) * 4000, "available": np.isfinite(coverage)})

    def run(boost, mask):
        is_b = base.is_b.copy()
        is_b[masked] = boost
        chrom = eg.ChromInput(base.is_a, is_b, coverage if mask else np.zeros(n), base.meltron)
        tracks = [caller.index_is_track(pd.DataFrame({
            "chrom": "chr1", "start": np.repeat(np.arange(n) * 4000, S), "IS_distance": np.tile(eg.SCALES, n),
            "IS": values.ravel()})) for values in (base.is_a, is_b)]
        primary, preliminary, *_ = caller.output_rows_v3(
            regions, settings, *tracks, bins, bins, "x", {"chr1": chrom}, {"chr1": n * 4000}, params)
        return primary, preliminary, eg.score_chromosome(chrom, params), eg.fit_null_params({"T": {"chr1": chrom}})[0]

    boosts = (0.0, 0.5, 1.0)
    first, *others = (run(boost, True) for boost in boosts)
    for other in others:
        for table, same in zip(first[:2], other[:2]):
            pd.testing.assert_frame_equal(table, same, check_exact=True)
        np.testing.assert_array_equal(first[2].score, other[2].score)
        np.testing.assert_array_equal(first[2].evaluable, other[2].evaluable)
        assert first[3] == other[3]
    assert len(first[0]) and not first[2].evaluable[masked].any()
    assert first[2].evaluable[370] and not first[2].evaluable[394]     # 5 of its 20 right flank bins are gone
    # Without the mask the same numbers do change the neighbours, so the test can fail.
    open_ = [run(boost, False)[2].score[380:400] for boost in boosts]
    assert not np.allclose(open_[0], open_[2])


def test_masked_intervals_repeat_the_mask():
    coverage = np.zeros(10)
    coverage[[0, 4, 5, 9]] = np.nan
    chrom = eg.ChromInput(np.zeros((10, S)), np.zeros((10, S)), coverage)
    assert eg.masked_intervals({"chr1": chrom}) == {"chr1": [[0, 4000], [16000, 24000], [36000, 40000]]}
    assert np.isnan(chrom.is_a).all(axis=1).tolist() == np.isnan(coverage).tolist()


# ── peaks before the gate ────────────────────────────────────────────────────

def test_peaks_are_called_before_the_gate(null):
    """Gating first multiplies the peak threshold by 1 / psi_min = 5 and empties the null."""
    pairs, params, _ = null
    for chroms in pairs.values():
        silent = {"chr1": replace(chroms["chr1"], meltron=np.zeros(N))}
        gated, _ = eg.call_ebmg_gls_peaks(silent, params)
        plain, _ = eg.call_ebmg_gls_peaks(silent, params, "1d_only")
        assert len(gated) >= 20 and gated["bin"].tolist() == plain["bin"].tolist()
        assert (gated["locus_score"] > 0).all()
        scores = eg.score_chromosome(silent["chr1"], params)
        early = sum(len(find_peaks(scores.score[:, c], height=eg.PEAK_HEIGHT, distance=eg.PEAK_DISTANCE,
                                   prominence=eg.PEAK_PROMINENCE)[0]) for c in (0, 1))
        assert early < len(gated) / 10


def test_one_dimensional_ablation_changes_the_score_only(null):
    pairs, params, _ = null
    full, _ = eg.call_ebmg_gls_peaks(pairs["T1"], params)
    plain, _ = eg.call_ebmg_gls_peaks(pairs["T1"], params, "1d_only")
    same = [column for column in eg.PEAK_COLUMNS if column not in ("locus_score", "psi_m")]
    pd.testing.assert_frame_equal(full[same], plain[same])
    assert (plain["psi_m"] == 1).all() and (plain["locus_score"] == plain["z_1d"]).all()
    np.testing.assert_allclose(full["locus_score"], full["psi_m"] * full["z_1d"], rtol=1e-12)
    assert full["psi_m"].min() < 0.5
    with pytest.raises(ValueError, match="gate_mode"):
        eg.call_ebmg_gls_peaks(pairs["T1"], params, "none")


def test_gate_shape_and_missing_tables(null):
    pairs, params, _ = null
    psi = eg.psi_gate([0, 5, 1000], 5.0, 0.5)
    assert psi[0] == pytest.approx(0.2, abs=1e-4) and psi[1] == pytest.approx(0.6) and psi[2] == 1
    without = {"chr1": replace(pairs["T0"]["chr1"], meltron=None)}
    with pytest.raises(ValueError, match="Meltron"):
        eg.call_ebmg_gls_peaks(without, params)
    assert len(eg.call_ebmg_gls_peaks(without, params, "1d_only")[0])


@pytest.mark.parametrize("offset", [-0.45, -0.2, 0.0, 0.3, 0.45])
def test_parabola_finds_the_summit_within_a_bin(offset):
    x = np.arange(21)
    assert eg.refine_summit(5 - 0.3 * (x - 10 - offset) ** 2, 10) == pytest.approx(offset, abs=1e-12)
    bell = np.exp(-0.5 * ((x - 10 - offset) / 2.0) ** 2)
    assert abs(eg.refine_summit(bell, 10) - offset) * eg.RESOLUTION < 200
    assert eg.refine_summit(np.ones(21), 10) == 0


def test_subbin_summit_is_a_coordinate_inside_the_peak_bin(null):
    pairs, params, _ = null
    peaks, _ = eg.call_ebmg_gls_peaks(pairs["T0"], params)
    offset = peaks["summit_subbin_bp"] - peaks["bin"] * eg.RESOLUTION
    assert offset.between(0, eg.RESOLUTION).all() and offset.nunique() > 10


def test_projection_is_exact_and_keeps_both_directions():
    calls = pd.DataFrame([("chr1", 16_000, 0.3, 2.0), ("chr1", 12_000, 0.2, 3.0), ("chr1", 0, -0.4, 1.0),
                          ("chr1", 20_000, 0.1, 0.5), ("chr1", 40_000, np.nan, 9.0), ("chr1", 60_000, 0.0, 9.0)],
                         columns=["chrom", "summit", "delta_bs", "locus_score"])
    got = eg.project_to_20kb(calls, {"chr1": 30_000})
    assert got[["start", "end", "direction", "locus_score", "delta_bs"]].values.tolist() == [
        [0, 20_000, "strengthened_in_B", 3.0, 0.2], [0, 20_000, "weakened_in_B", 1.0, -0.4],
        [20_000, 30_000, "strengthened_in_B", 0.5, 0.1]]


# ── null fit ─────────────────────────────────────────────────────────────────

def test_silent_zone_keeps_bins_when_the_null_median_is_zero(null):
    _, params, diagnostics = null
    assert diagnostics["meltron_quantiles"]["q50"] == params.silent_threshold == 0
    meltron = np.r_[np.zeros(300), np.full(700, 9.0)]
    silent = eg.silent_bins(meltron, 0.0, 1000)
    assert silent.sum() == 300 and not (meltron < 0).any()
    values = np.r_[np.full(300, 1.0), np.full(700, 5.0)]
    assert eg.silent_median(values, silent) == 1
    values[:101] = np.nan                                  # 199 silent bins left: all bins are used
    assert eg.silent_median(values, silent) == 5
    assert eg.silent_median(np.full(5, np.nan), np.ones(5, bool)) == 0


def with_meltron(pairs, track):
    return {name: {"chr1": replace(chroms["chr1"], meltron=track)} for name, chroms in pairs.items()}


def test_a_weak_meltron_null_clamps_the_gate(null):
    pairs, params, diagnostics = null
    assert params.m0 == diagnostics["meltron_quantiles"]["q99"] > 1 and not diagnostics["warnings"]
    clamped, found = eg.fit_null_params(with_meltron(pairs, np.zeros(N)))
    assert (clamped.m0, clamped.tau_m, clamped.gate) == (5.0, 0.5, "meltron")
    assert any("M_0 is set to 5.0" in text for text in found["warnings"])
    none, found = eg.fit_null_params(with_meltron(pairs, None))
    assert none.gate == "none" and none.silent_threshold is None and any("psi = 1" in text for text in found["warnings"])
    peaks, report = eg.call_ebmg_gls_peaks(pairs["T0"], none)
    assert (peaks["psi_m"] == 1).all() and "exploratory" in report["warnings"][0]


def test_fitted_null_is_standardised(null):
    pairs, params, diagnostics = null
    z = np.concatenate([np.column_stack([s.z_bs, s.z_is]) for s in
                        (eg.score_chromosome(chroms["chr1"], params) for chroms in pairs.values())])
    np.testing.assert_allclose(1.4826 * np.nanmedian(np.abs(z), axis=0), 1, atol=0.03)
    assert 0 < params.r0 < 0.95 and params.r0 == diagnostics["r0_raw"]
    assert len(params.coverage_edges) == 4 and len(params.sigma_bs) == 6


def test_noise_follows_the_coverage_stratum():
    rng = np.random.default_rng(8)
    coverage = rng.normal(size=N)
    loud = coverage < np.quantile(coverage, 0.2)
    chrom = pair(rng, coverage=coverage)
    chrom = replace(chrom, is_b=np.where(loud[:, None], chrom.is_a + 3 * (chrom.is_b - chrom.is_a), chrom.is_b))
    params, _ = eg.fit_null_params({"T": {"chr1": chrom}})
    assert params.sigma_bs[0] > 1.5 * params.sigma_bs[4]
    with pytest.raises(ValueError, match="coverage"):
        eg.score_chromosome(replace(chrom, coverage=None), params, "1d_only")


def test_small_strata_shrink_to_the_global_spread():
    values = np.r_[np.random.default_rng(9).normal(size=5000), np.random.default_rng(10).normal(0, 10, 50)]
    stratum = np.r_[np.zeros(5000, int), np.ones(50, int)]
    sigmas = eg._stratum_sigmas(values, stratum)
    own, overall = eg._spread(values[5000:]), eg._spread(values)
    assert sigmas[1] == pytest.approx(np.sqrt((own ** 2 + overall ** 2) / 2))      # 50 bins against nu_0 = 50
    assert sigmas[2:] == (overall,) * 4


@pytest.mark.parametrize("change", [
    dict(sigma_bs=(0.0,) * 6), dict(sigma_bs=(1.0,) * 5), dict(corr_is=((1.0,) * S,) * 3), dict(r0=0.999),
    dict(tau_m=0.1), dict(m0=None), dict(gate="other"), dict(coverage_edges=(1.0,))])
def test_broken_parameters_are_refused(change):
    eg.check_params(flat_params())
    with pytest.raises(ValueError, match="invalid"):
        eg.check_params(flat_params(**change))


# ── configuration and command line ───────────────────────────────────────────

def test_configuration_defaults_to_v2(tmp_path):
    assert eg.parse_caller_settings({"is_change": {}}) == eg.CallerSettings("v2_region_percentile", None, "ebmg")
    v3 = {"caller_mode": "v3_ebmg_gls", "ebmg_gls": {"null_params_json": "null.json", "gate_mode": "1d_only"}}
    settings = eg.parse_caller_settings({"is_change": v3}, tmp_path)
    assert settings == eg.CallerSettings("v3_ebmg_gls", str(tmp_path.resolve() / "null.json"), "1d_only")
    for broken in ({"caller_mode": "v4"}, {"ebmg_gls": {}}, {**v3, "ebmg_gls": {"psi_min": 0.1}},
                   {**v3, "ebmg_gls": {"gate_mode": "x"}}):
        with pytest.raises(ValueError):
            eg.parse_caller_settings({"is_change": broken})


def test_fit_null_command(tmp_path):
    import cooler
    from knn_background import SAMPLE_UNIT_COLUMNS
    rng, n = np.random.default_rng(11), 1500
    size = n * 4000 - 1000
    (tmp_path / "sizes.tsv").write_text(f"chr1\t{size}\n")
    starts = np.arange(n) * 4000
    bins = pd.DataFrame({"chrom": "chr1", "start": starts, "end": np.minimum(starts + 4000, size)})
    pixels = pd.DataFrame({"bin1_id": [0], "bin2_id": [0], "count": [1]})
    rows, units, roles = [], [], []
    for unit, role in (("T1", "tuning"), ("T2", "tuning"), ("C1", "calibration")):
        chrom = pair(rng, n)
        for side, values in (("a", chrom.is_a), ("b", chrom.is_b)):
            pd.DataFrame({"chrom": "chr1", "viewpoint": np.repeat(starts, S), "IS_distance": np.tile(eg.SCALES, n),
                          "IS": values.ravel()}).to_csv(tmp_path / f"{unit}{side}.tsv", sep="\t", index=False)
            cooler.create_cooler(str(tmp_path / f"{unit}{side}.cool"), bins.assign(weight=rng.lognormal(0, 0.3, n)), pixels)
        pd.DataFrame({"chrom": "chr1", "start": [40_000], "end": [440_000], "meltron_best_score": [30.0]}).to_csv(
            tmp_path / f"{unit}.meltron.tsv", sep="\t", index=False)
        rows.append((unit, f"{unit}a.tsv", f"{unit}b.tsv", f"{unit}a.cool", f"{unit}b.cool", f"{unit}.meltron.tsv"))
        units += [(f"{unit}_{side}", unit, "x", "Hi-C", "1", "NA") for side in "ab"]
        roles.append((unit, f"{unit}_a", f"{unit}_b", role))
    pd.DataFrame(units, columns=SAMPLE_UNIT_COLUMNS).to_csv(tmp_path / "units.tsv", sep="\t", index=False)
    pd.DataFrame(roles, columns=["pair_id", "sample_a", "sample_b", "role"]).to_csv(tmp_path / "pairs.tsv", sep="\t", index=False)

    def fit(chosen, out):
        pd.DataFrame(chosen, columns=["pair_id", "is_a", "is_b", "cool_a", "cool_b", "meltron_tables"]).to_csv(
            tmp_path / "manifest.tsv", sep="\t", index=False)
        eg.main([str(v) for v in ("fit-null", "--manifest", tmp_path / "manifest.tsv", "--null-pairs", tmp_path / "pairs.tsv",
                 "--sample-units", tmp_path / "units.tsv", "--chrom-sizes", tmp_path / "sizes.tsv", "--out", tmp_path / out)])
        return tmp_path / out
    with pytest.raises(ValueError, match=r"CALIBRATION_LEAK.*C1"):
        fit(rows, "leak.json")
    assert not (tmp_path / "leak.json").exists()
    path = fit(rows[:2], "null.json")
    params, record = eg.load_null_params(path)
    assert record["exclusion_units"] == ["T1", "T2"] and record["sample_ids"] == ["T1_a", "T1_b", "T2_a", "T2_b"]
    assert len(record["files"]) == 10 and len(record["code_sha256"]) == 64 and params.silent_threshold == 0
    assert record["diagnostics"]["meltron_quantiles"]["q95"] == 30.0        # 100 of 1500 bins are covered
    eg.refuse_overlap(record, ["Q"], "query accessions")
    with pytest.raises(ValueError, match="TUNING_LEAK.*T1"):
        eg.refuse_overlap(record, ["Q", "T1"], "query accessions")
    with pytest.raises(FileExistsError):
        fit(rows[:2], "null.json")
    for change, message in (({"schema_version": 2}, "version"), ({"code_sha256": "0" * 64}, "another version"),
                            ({"pool_role": "calibration"}, "tuning"), ({"exclusion_units": []}, "which samples"),
                            ({"constants": {}}, "constants")):
        (tmp_path / "bad.json").write_text(json.dumps({**record, **change}))
        with pytest.raises(ValueError, match=message):
            eg.load_null_params(tmp_path / "bad.json")
