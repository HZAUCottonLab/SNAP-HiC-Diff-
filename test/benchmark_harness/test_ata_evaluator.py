import cooler
import numpy as np
import pandas as pd
import pytest

from benchmark import ata_evaluator as ata
from benchmark.schema import read_table
from synthetic_maps import balance, write_cool

SIZES = {"chr1": 30_000_000, "chr2": 24_000_000}
BORDERS = {chrom: list(range(400_000, size, 400_000)) for chrom, size in SIZES.items()}
LOST = {chrom: borders[4::9] for chrom, borders in BORDERS.items()}


@pytest.fixture(scope="module")
def maps(tmp_path_factory):
    """20 kb maps of two replicates; B has lost every ninth border."""
    folder, result = tmp_path_factory.mktemp("ata"), {}
    kept = {chrom: [x for x in BORDERS[chrom] if x not in LOST[chrom]] for chrom in SIZES}
    for seed, (name, borders) in enumerate({"a1": BORDERS, "b1": kept, "a2": BORDERS, "b2": kept}.items()):
        uri = write_cool(folder / f"{name}.cool", SIZES, borders, seed=seed, resolution=20000, max_bins=70,
                         depth=200.0, gaps=[("chr1", 3_040_000, 3_200_000)])
        result[name] = ata.ObservedExpected(balance(uri, tol=1e-3, max_iters=50))
    return result


def called(direction="weakened_in_B"):
    frame = pd.DataFrame([(chrom, border) for chrom in SIZES for border in LOST[chrom]], columns=["chrom", "start"])
    return frame.assign(end=frame["start"] + 20000, point_bp=frame["start"] + 10000, direction=direction,
                        change_class="lost_in_B", score=1.0, rank=np.arange(1, len(frame) + 1))


def brute_contrast(uri, chrom, centre):
    clr = cooler.Cooler(uri)
    import cooltools
    expected = cooltools.expected_cis(clr, ignore_diags=2).query("region1 == @chrom").set_index("dist")["balanced.avg"]
    first = clr.offset(chrom)
    window = clr.matrix(balance=True)[first + centre - 10:first + centre + 11, first + centre - 10:first + centre + 11]
    left, right = range(-5, 0), range(1, 6)
    oe = lambda i, j: window[i + 10, j + 10] / expected[abs(j - i)]
    across = [oe(i, j) for i in left for j in right]
    within = [oe(i, j) for side in (left, right) for i in side for j in side if j - i >= 2]
    return np.log2(np.nanmean(within)) - np.log2(np.nanmean(across))


def test_boundary_contrast_matches_a_direct_calculation(maps):
    fast = ata.boundary_contrast(maps["a1"], "chr2")
    for centre in (40, 47, 100, 333):
        assert fast[centre] == pytest.approx(brute_contrast(maps["a1"].uri, "chr2", centre), abs=1e-9)
    assert np.isnan(fast[:3]).all() and np.isnan(ata.boundary_contrast(maps["a1"], "chr1")[156])
    assert fast[40] > 0.5 > abs(fast[50])


def test_coolpup_pileup_equals_the_mean_of_single_windows(maps):
    points = called().query("chrom == 'chr2'")
    matrix, n = ata.pileup(maps["a1"], points)
    assert matrix.shape == (21, 21) and n == len(points)
    windows = [maps["a1"].square("chr2", b - 10, b + 11) for b in points["point_bp"] // 20000]
    upper = np.triu(np.ones((21, 21), bool), 2)
    assert matrix[upper] == pytest.approx(np.log2(np.nanmean(windows, axis=0))[upper], abs=1e-9)


def test_lost_borders_score_above_matched_background(maps):
    loci = ata.boundary_scores(called(), maps["a2"], maps["b2"], maps["a1"])
    assert loci["matched"].any() and (loci["E"] > 0.5).all()
    summary = ata.summarize(loci, ["E", "E_minus_background", "abs_delta_bc"], SIZES, "point_bp").set_index("metric")
    assert summary.loc["E", "ci_low"] > 0.5
    assert summary.loc["E", "ci_low"] <= summary.loc["E", "value"] <= summary.loc["E", "ci_high"]
    assert summary.loc["E", "n_blocks"] > 5
    flipped = ata.boundary_scores(called("strengthened_in_B"), maps["a2"], maps["b2"], maps["a1"])
    assert (flipped["E"] < -0.5).all()  # a wrong direction is penalised
    assert flipped["abs_delta_bc"].tolist() == loci["abs_delta_bc"].tolist()


def test_locus_without_enough_controls_is_unmatched(maps, monkeypatch):
    monkeypatch.setattr(ata, "MIN_DISTINCT_CONTROLS", 10**6)
    loci = ata.boundary_scores(called(), maps["a2"], maps["b2"], maps["a1"])
    assert not loci["matched"].any() and loci["E_minus_background"].isna().all() and loci["E"].notna().all()


def test_domain_score_separates_domains_from_shifted_intervals(maps):
    real = ata.domain_score(maps["a1"], "chr2", 4_000_000, 4_400_000)
    shifted = ata.domain_score(maps["a1"], "chr2", 4_200_000, 4_600_000)
    assert real > 0.8 and real > shifted + 0.5


@pytest.mark.parametrize("length", [5, 20, 31])
def test_domain_score_track_equals_the_single_domain_score(maps, length):
    track = ata.domain_score_track(maps["a1"], "chr1", length, 40)
    n = len(track)
    for first in (length, 120, 140, 160, 700, n - 2 * length):  # 152 to 160 is a gap
        single = ata.domain_score(maps["a1"], "chr1", first * 20000, (first + length) * 20000)
        assert track[first] == pytest.approx(single, abs=1e-9, nan_ok=True)
    assert np.isfinite(track[700]) and np.isnan(track[[length - 1, n - 2 * length + 1]]).all()


def neutral_domains():
    return pd.DataFrame([(f"{c}:{s}-{s + 400_000}", c, s, s + 400_000) for c in SIZES for s in [0, *BORDERS[c]]],
                        columns=["domain_id", "chrom", "start", "end"])


def called_domains(direction="weakened_in_B"):
    """The domain left of every lost border."""
    lost = {(c, x) for c in SIZES for x in LOST[c]}
    table = neutral_domains()
    table = table[[pair in lost for pair in zip(table["chrom"], table["end"])]].reset_index(drop=True)
    return table.assign(direction=direction, score=1.0, rank=np.arange(1, len(table) + 1))


def scores(maps, calls, neutral, calling="a1", **options):
    return ata.domain_scores(calls, maps["a2"], maps["b2"], maps[calling], neutral, **options)


def test_domain_background_is_subtracted_with_the_direction_sign(maps):
    calls, neutral = called_domains(), neutral_domains()
    loci = scores(maps, calls, neutral)
    good = loci[loci["matched"]]
    assert len(good) >= 5 and (good["n_distinct_controls"] >= 20).all()
    assert good["directed_minus_background"].to_numpy() == pytest.approx(
        -(good["delta_ds"] - good["control_delta_ds"]).to_numpy())
    assert good["abs_minus_background"].to_numpy() == pytest.approx(
        (good["delta_ds"].abs() - good["control_abs_delta_ds"]).to_numpy())
    assert (good["directed_minus_background"] > 0.2).all()
    summary = ata.summarize(loci, ["directed_minus_background", "abs_minus_background"], SIZES, "start")
    assert (summary["ci_low"] > 0).all()
    flipped = scores(maps, called_domains("strengthened_in_B"), neutral)
    assert (flipped.loc[flipped["matched"], "directed_minus_background"] < -0.2).all()
    pd.testing.assert_series_equal(flipped["abs_minus_background"], loci["abs_minus_background"])


def test_domain_background_removes_a_change_shared_by_all_domains(maps, monkeypatch):
    """A constant added to DS_B everywhere is background, so only the raw contrast may move."""
    calls, neutral = called_domains(), neutral_domains()
    plain, track = scores(maps, calls, neutral), ata.domain_score_track
    monkeypatch.setattr(ata, "domain_score_track", lambda oe, *rest: track(oe, *rest) + (oe is maps["b2"]) * 0.3)
    shifted = scores(maps, calls, neutral)
    assert (shifted["delta_ds"] - plain["delta_ds"]).to_numpy() == pytest.approx(0.3)
    assert shifted["directed_minus_background"].to_numpy() == pytest.approx(
        plain["directed_minus_background"].to_numpy(), nan_ok=True)


def test_domain_strata_ignore_the_scoring_matrix_of_a(maps, monkeypatch):
    """Replacing the scoring matrix of A changes the scores but not which controls are eligible."""
    calls, neutral = called_domains(), neutral_domains()
    one = ata.domain_scores(calls, maps["a2"], maps["b2"], maps["a1"], neutral)
    two = ata.domain_scores(calls, maps["b1"], maps["b2"], maps["a1"], neutral)
    assert one["n_control_tads"].tolist() == two["n_control_tads"].tolist()
    assert one["ds_a"].tolist() != two["ds_a"].tolist()


def test_called_domains_are_never_their_own_controls(maps, monkeypatch):
    monkeypatch.setattr(ata, "MIN_DISTINCT_CONTROLS", 1)
    calls = called_domains()
    loci = scores(maps, calls, calls[["domain_id", "chrom", "start", "end"]])
    assert loci["n_control_tads"].eq(0).all()
    # a called domain outside the scored subset is excluded as well
    part = scores(maps, calls.iloc[:1], calls[["domain_id", "chrom", "start", "end"]], called=calls)
    assert part["n_control_tads"].eq(0).all()


def test_added_windows_are_far_from_calls_and_do_not_overlap(maps, monkeypatch):
    seen = []
    original = ata._spaced_windows

    def spy(starts, length, taken):
        seen.append((starts, length, original(starts, length, taken)))
        return seen[-1][2]

    monkeypatch.setattr(ata, "_spaced_windows", spy)
    calls = called_domains().query("chrom == 'chr2'")
    loci = scores(maps, calls, calls[["domain_id", "chrom", "start", "end"]])
    assert seen and loci["n_control_windows"].tolist() == [len(chosen) for _, _, chosen in seen]
    for starts, length, chosen in seen:
        assert length == 20 and (np.diff(chosen) >= length).all()
        for low, high in zip(calls["start"] // 20000, calls["end"] // 20000):
            centre = starts + length / 2
            assert (np.maximum(low - centre, centre - high) >= length).all()
    assert ata._spaced_windows(np.arange(0, 100), 10, [(15, 25)]).tolist() == [0, 25, 35, 45, 55, 65, 75, 85, 95]


def test_domain_without_enough_controls_is_unmatched(maps, monkeypatch):
    monkeypatch.setattr(ata, "MIN_DISTINCT_CONTROLS", 10**6)
    loci = scores(maps, called_domains(), neutral_domains())
    assert not loci["matched"].any()
    assert loci[["directed_minus_background", "abs_minus_background"]].isna().all(axis=None)
    assert loci["directed_delta_ds"].notna().all()


def test_domain_size_limits():
    frame = pd.DataFrame({"chrom": "chr1", "start": [5_000_000] * 4, "end": [5_080_000, 5_100_000, 8_000_000, 8_020_000]})
    assert ata.usable_domains(frame, SIZES)["end"].tolist() == [5_100_000, 8_000_000]


def test_color_scale_is_locked():
    assert ata.color_limits() == {"per_condition": (-1.0, 1.0), "difference_B_minus_A": (-0.5, 0.5)}
    assert ata.clipped_fraction(np.array([-2, 0, 0.5, np.nan, 3]), (-1, 1)) == 0.5


def run(maps, tmp_path, calls, mode, **libraries):
    ids = {"calling_libraries": {"rep1"}, "scoring_libraries": {"rep2"}, **libraries}
    return ata.evaluate(calls, mode=mode, operating_point="unfiltered", calling_a=maps["a1"], scoring_a=maps["a2"],
                        scoring_b=maps["b2"], out_prefix=tmp_path / "x", **ids)


def test_boundary_evaluation_writes_every_file_on_the_locked_scale(maps, tmp_path):
    summary = run(maps, tmp_path, called(), "boundary")
    assert set(summary["metric"]) >= {"E_minus_background", "abs_minus_background"}
    scale = read_table(tmp_path / "x.scale.tsv")
    assert set(zip(scale["matrix"], scale["vmin"], scale["vmax"])) == {
        ("A", -1, 1), ("B", -1, 1), ("B_minus_A", -0.5, 0.5)}
    assert scale.loc[scale["n"] > 0, "clipped_fraction"].between(0, 1).all()
    assert (tmp_path / "x.pdf").read_bytes()[:4] == b"%PDF"
    assert np.load(tmp_path / "x.pileup.npz")["weakened.A"].shape == (21, 21)


def test_rescaled_domain_evaluation(maps, tmp_path):
    with pytest.raises(ValueError, match="neutral TADs"):
        run(maps, tmp_path, called_domains(), "domain")
    summary = run(maps, tmp_path, called_domains(), "domain", neutral=neutral_domains()).set_index("metric")
    # a domain that lost one border loses contrast (DS_B < DS_A), as "weakened" predicts, so d * delta is positive
    assert {"directed_minus_background", "abs_minus_background"} <= set(summary.index)
    assert summary["n_unmatched"].notna().all()
    assert summary.loc["directed_delta_ds", "value"] > 0.3
    assert summary.loc["abs_delta_ds", "value"] > 0.3
    assert np.load(tmp_path / "x.pileup.npz")["weakened.A"].shape == (99, 99)


def test_empty_call_set_is_scored_as_missing_not_as_zero(maps, tmp_path):
    summary = run(maps, tmp_path, called().iloc[:0], "boundary")
    assert summary["value"].isna().all() and summary["n_loci"].eq(0).all()


def test_leakage_stops_the_evaluation(maps, tmp_path):
    with pytest.raises(ValueError, match="leakage"):
        run(maps, tmp_path, called(), "boundary", scoring_libraries={"rep1", "rep2"})
    with pytest.raises(ValueError, match="required"):
        run(maps, tmp_path, called(), "boundary", scoring_libraries=set())
    assert not list(tmp_path.iterdir())


def test_library_lookup_is_exact(tmp_path):
    table = tmp_path / "units.tsv"
    table.write_text("sample_id\tlibrary_ids\ns1\tL1;L2\ns2\tNA\n")
    assert ata.library_ids(["s1"], table) == {"L1", "L2"}
    for name in ("s2", "s3"):
        with pytest.raises(ValueError):
            ata.library_ids([name], table)
