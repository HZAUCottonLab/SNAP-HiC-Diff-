"""Do the evaluators give the known answer on data whose truth is known?"""
import cooler
import numpy as np
import pandas as pd
import pytest

from benchmark import cis_depth
from benchmark import gap_evaluator as gap
from benchmark.metrics_evaluator import calibrate_equal_fpr
from synthetic_maps import write_cool

GENOME = {"chr1": 2_000_000, "chr2": 1_200_000}
BORDERS = {"chr1": [1_000_000], "chr2": [600_000]}
SIZES = {"chr1": 40_000_000, "chr2": 25_000_000}
SIZE = 20000


def test_cis_depth_excludes_trans_contacts_and_attrs_sum_does_not(tmp_path):
    uri = write_cool(tmp_path / "g.cool", GENOME, BORDERS, seed=1, trans=30_000)
    clr = cooler.Cooler(uri)
    pixels, chrom = clr.pixels()[:], clr.bins()["chrom"][:].astype(str).to_numpy()
    cis = chrom[pixels["bin1_id"]] == chrom[pixels["bin2_id"]]
    assert cis_depth.cis_contacts(uri) == pixels.loc[cis, "count"].sum()
    assert clr.info["sum"] == cis_depth.cis_contacts(uri) + 30_000 * 7


def test_depth_is_matched_on_cis_even_when_totals_are_equal(tmp_path):
    """B hides its lower cis depth behind trans contacts; matching on the stored total would do nothing."""
    a = write_cool(tmp_path / "a.cool", GENOME, BORDERS, seed=1, depth=60)
    b = write_cool(tmp_path / "b.cool", GENOME, BORDERS, seed=2, depth=25, trans=0)
    cis_a, cis_b = map(cis_depth.cis_contacts, (a, b))
    b = write_cool(tmp_path / "b2.cool", GENOME, BORDERS, seed=2, depth=25, trans=(cis_a - cis_b) // 7)
    assert cooler.Cooler(b).info["sum"] / cooler.Cooler(a).info["sum"] == pytest.approx(1, abs=0.001)
    assert cis_a / cis_b > 2
    p_a, p_b = cis_depth.matching_probabilities(cis_depth.cis_contacts(a), cis_depth.cis_contacts(b))
    assert p_b == 1
    thinned = cis_depth.cis_contacts(cis_depth.downsample_cis(a, tmp_path / "a2.cool", p_a, 11))
    assert max(thinned, cis_b) / min(thinned, cis_b) <= 1.10
    assert thinned / cis_b == pytest.approx(1, abs=0.01)


# ── gap enrichment ───────────────────────────────────────────────────────────

def bins():
    return pd.concat([pd.DataFrame({"chrom": chrom, "start": np.arange(0, size, SIZE)})
                      for chrom, size in SIZES.items()], ignore_index=True).assign(end=lambda x: x["start"] + SIZE)


def gaps(rng, n=60):
    starts = {chrom: rng.integers(0, size // SIZE - 6, n) * SIZE for chrom, size in SIZES.items()}
    intervals = pd.concat([pd.DataFrame({"chrom": c, "start": s, "end": s + 3 * SIZE}) for c, s in starts.items()])
    return gap.gap_tiers(SIZES, "unified_20kb", sequence=intervals)


def points(chosen):
    return chosen.assign(point_bp=chosen["start"] + SIZE // 2)


def union_row(table, flank=20000):
    return table[table["tier"].eq("G1_4_union") & table["flank_bp"].eq(flank)].iloc[0]


def test_random_calls_are_not_enriched_and_their_p_values_are_uniform():
    rng = np.random.default_rng(20261228)
    tiers, universe, rows = gaps(rng), bins(), []
    for _ in range(200):
        calls = points(universe.sample(200, random_state=rng))
        rows.append(union_row(gap.boundary_enrichment(calls, tiers, SIZES, "unified_20kb", universe)))
    table = pd.DataFrame(rows)
    assert table["obs_exp"].mean() == pytest.approx(1, abs=0.03)
    # 200 tests at 0.05: 10 expected, and a binomial 99.9% upper limit of 21. Discreteness makes it conservative.
    assert (table["pvalue"] <= 0.05).sum() <= 21
    assert table["pvalue"].median() > 0.35
    inside = table["obs_exp"].between(table["null_low"], table["null_high"]).mean()
    assert inside >= 0.90
    assert (table["obs_exp_ci_low"] <= 1).mean() >= 0.93  # the E4 rule rarely fails a clean tool


def test_calls_placed_near_gaps_are_strongly_enriched():
    rng = np.random.default_rng(5)
    tiers, universe = gaps(rng, 25), bins()
    flagged = np.concatenate([tiers["G1_4_union"][chrom] for chrom in SIZES])
    calls = pd.concat([universe[flagged].sample(60, random_state=1), universe[~flagged].sample(60, random_state=1)])
    row = union_row(gap.boundary_enrichment(points(calls), tiers, SIZES, "unified_20kb", universe), 0)
    assert row["obs_exp"] > 5 and row["pvalue"] == pytest.approx(2 / 1001)
    assert row["obs_exp_ci_low"] > 1.5 and row["odds_ratio"] > 5


def test_masking_gaps_is_not_rewarded_in_the_tool_universe():
    """A tool that never evaluates gap bins looks depleted against the genome, but neutral against its own units."""
    rng = np.random.default_rng(6)
    tiers, universe = gaps(rng), bins()
    flagged = np.concatenate([tiers["G1_4_union"][chrom] for chrom in SIZES])
    units = universe[~flagged]
    calls = points(units.sample(500, random_state=2))
    own = union_row(gap.boundary_enrichment(calls, tiers, SIZES, "unified_20kb", units))
    genome = union_row(gap.boundary_enrichment(calls, tiers, SIZES, "unified_20kb"))
    assert own["obs_exp"] == pytest.approx(1, abs=0.25)
    assert genome["obs_exp"] < 0.7 and genome["pvalue"] < 0.01


def test_random_domains_are_not_enriched_at_their_endpoints():
    rng = np.random.default_rng(9)
    tiers, rows = gaps(rng), []
    for _ in range(40):
        length = rng.integers(5, 50, 80) * SIZE
        start = rng.integers(0, (SIZES["chr1"] - length) // SIZE + 1) * SIZE  # every position that fits
        domains = pd.DataFrame({"chrom": "chr1", "start": start, "end": start + length})
        rows.append(union_row(gap.domain_enrichment(domains, tiers, SIZES, "unified_20kb", iterations=300)))
    assert np.mean([row["obs_exp"] for row in rows]) == pytest.approx(1, abs=0.06)


# ── equal FPR ────────────────────────────────────────────────────────────────

def test_equal_fpr_holds_on_pairs_that_were_not_used():
    rng = np.random.default_rng(3)
    achieved = []
    for _ in range(100):
        pairs = {name: (rng.gamma(2, 1, rng.poisson(600)), 6000) for name in range(6)}
        achieved.append(calibrate_equal_fpr(pairs, 0.005)["held_out_mean"])
    assert np.mean(achieved) == pytest.approx(0.005, rel=0.15)
