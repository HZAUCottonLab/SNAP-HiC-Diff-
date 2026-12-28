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
    rows = [(f"{c}:{s}", c, s, s + 400_000) for c in SIZES for s in (x - 400_000 for x in LOST[c])]
    domains = pd.DataFrame(rows, columns=["domain_id", "chrom", "start", "end"]).assign(
        direction="weakened_in_B", score=1.0, rank=np.arange(1, len(rows) + 1))
    summary = run(maps, tmp_path, domains, "domain").set_index("metric")
    # a merged domain loses contrast (DS_B < DS_A), which is what "weakened" predicts, so d * delta is positive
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
