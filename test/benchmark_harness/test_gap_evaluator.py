import gzip

import numpy as np
import pandas as pd
import pytest

from benchmark import gap_evaluator as gap
from benchmark.contract import REPO
from synthetic_maps import balance, write_cool


def bed(*rows):
    return pd.DataFrame(rows, columns=["chrom", "start", "end"])


def test_fasta_n_runs_cross_lines_and_chromosomes(tmp_path):
    path = tmp_path / "g.fa.gz"
    with gzip.open(path, "wt") as handle:
        handle.write(">chr1 test\nNNAC\nGTNN\nnnAA\nCCCN\n>chr2\nNACN\n>chr3\nNN\n")
    result = gap.fasta_n_runs(path, {"chr1", "chr2"})
    assert result.values.tolist() == [["chr1", 0, 2], ["chr1", 6, 10], ["chr1", 15, 16],
                                      ["chr2", 0, 1], ["chr2", 3, 4]]


def test_ucsc_tables(tmp_path):
    (tmp_path / "gap.txt").write_text("585\tchr1\t0\t10000\t1\tN\t10000\ttelomere\tno\n")
    (tmp_path / "cytoBand.txt").write_text("chr1\t0\t50\tp1\tgneg\nchr1\t50\t90\tp11\tacen\n")
    assert gap.ucsc_gap(tmp_path / "gap.txt").values.tolist() == [["chr1", 0, 10000]]
    assert gap.ucsc_centromeres(tmp_path / "cytoBand.txt").values.tolist() == [["chr1", 50, 90]]


def test_covered_fraction_matches_a_base_by_base_count():
    rng, sizes = np.random.default_rng(3), {"chr1": 9_500}
    starts = rng.integers(0, 9_400, 40)
    intervals = bed(*[("chr1", s, min(s + w, 9_500)) for s, w in zip(starts, rng.integers(1, 700, 40))])
    bases = np.zeros(9_500, bool)
    for _, start, end in intervals.itertuples(index=False):
        bases[start:end] = True
    expected = [bases[start:start + 1000].mean() for start in range(0, 9_500, 1000)]
    assert gap.covered_fraction(intervals, sizes, 1000)["chr1"] == pytest.approx(expected)


def test_quarter_rule_and_any_overlap_sensitivity():
    intervals, sizes = bed(("chr1", 0, 4999), ("chr1", 20000, 25000)), {"chr1": 60000}
    assert gap.interval_gap_bins(intervals, sizes, 20000)["chr1"].tolist() == [False, True, False]
    assert gap.interval_gap_bins(intervals, sizes, 20000, True)["chr1"].tolist() == [True, True, False]
    flags = np.array([1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 1], bool)
    assert gap.coarsen_flags(flags, 20000).tolist() == [False, True, True]  # 1/5, 2/5 and 1/1
    assert gap.coarsen_flags(flags, 20000, True).tolist() == [True, True, True]


def test_matrix_tiers_split_one_sided_gaps(tmp_path):
    sizes, borders = {"chr1": 2_000_000}, {"chr1": [1_000_000]}
    shared, only_a = ("chr1", 400_000, 440_000), ("chr1", 1_200_000, 1_260_000)
    a = balance(write_cool(tmp_path / "a.cool", sizes, borders, seed=1, gaps=[shared, only_a]))
    b = balance(write_cool(tmp_path / "b.cool", sizes, borders, seed=2, gaps=[shared]))
    tiers = gap.gap_tiers(sizes, "unified_20kb", uri_a=a, uri_b=b)
    for tier in ("G3_raw_zero", "G4_ice_nan"):
        assert np.flatnonzero(tiers[f"{tier}.both"]["chr1"]).tolist() == [20, 21]
        assert np.flatnonzero(tiers[f"{tier}.A_only"]["chr1"]).tolist() == [60, 61, 62]
        assert not tiers[f"{tier}.B_only"]["chr1"].any()
        assert tiers[tier]["chr1"].sum() == 5
    assert "G1_sequence" not in tiers  # a missing source is not an empty tier
    assert tiers["G1_4_union"]["chr1"].sum() == 5


@pytest.mark.parametrize("track, size", [("unified_20kb", 20000), ("native_4kb", 4000)])
def test_query_width_and_flanks_are_in_bp_on_both_tracks(track, size):
    flags = np.zeros(400_000 // size, bool)
    flags[200_000 // size] = True  # a gap bin that starts at 200 kb
    centre = 200_000 + size // 2
    offsets = np.arange(-100_000, 100_001, size)
    for flank in (0, 20000, 40000):
        near = gap.near_gap(flags, centre + offsets, size, flank)
        assert np.abs(offsets[near]).max() == flank
        assert near.sum() == 2 * flank // size + 1


def test_calls_outside_the_evaluable_units_abort():
    units = bed(("chr1", 0, 20000))
    points = pd.DataFrame({"chrom": ["chr1"], "point_bp": [50000]})
    with pytest.raises(ValueError, match="outside the evaluable"):
        gap.boundary_enrichment(points, {"t": {"chr1": np.zeros(5, bool)}}, {"chr1": 100000}, "unified_20kb", units)


def test_low_expected_counts_are_reported_as_missing():
    flags = np.zeros(500, bool)
    flags[:3] = True
    points = pd.DataFrame({"chrom": "chr1", "point_bp": np.arange(20) * 20000 + 10000})
    row = gap.boundary_enrichment(points, {"t": {"chr1": flags}}, {"chr1": 10_000_000}, "unified_20kb").iloc[0]
    assert row["observed"] == 3 and row["expected"] < 5
    assert np.isnan(row["obs_exp"]) and np.isnan(row["pvalue"])


def test_hypergeometric_draws_match_explicit_placement():
    rng, flags = np.random.default_rng(0), np.zeros(500, bool)
    flags[100:160] = True
    points = pd.DataFrame({"chrom": "chr1", "point_bp": np.arange(0, 500, 5) * 20000 + 10000})
    row = gap.boundary_enrichment(points, {"t": {"chr1": flags}}, {"chr1": 10_000_000}, "unified_20kb").iloc[0]
    explicit = np.array([flags[rng.choice(500, 100, replace=False)].sum() for _ in range(4000)])
    assert row["expected"] == pytest.approx(explicit.mean(), rel=0.03)
    assert row["null_high"] * row["expected"] == pytest.approx(np.percentile(explicit, 97.5), abs=1)


def test_domain_permutation_keeps_length_and_uses_both_endpoints():
    sizes, flags = {"chr1": 20_000_000}, np.zeros(1000, bool)
    flags[::5] = True
    starts = np.arange(0, 100) * 200_000 // 20000 // 5 * 5 * 20000 % 19_000_000
    domains = pd.DataFrame({"chrom": "chr1", "start": starts, "end": starts + 400_000})
    row = gap.domain_enrichment(domains, {"t": {"chr1": flags}}, sizes, "unified_20kb").iloc[0]
    assert row["n_queries"] == 200
    # an endpoint sits on a bin edge, so its centred query covers two bins: 2 of 5 positions hit
    assert row["expected"] == pytest.approx(80, rel=0.05)
    assert row["observed"] == 200 and row["obs_exp"] > 2 and row["pvalue"] < 0.01


def test_null_attribution_separates_calls_in_and_outside_gaps():
    flags = np.zeros(100, bool)
    flags[:10] = True
    tiers = {"G1_4_union": {"chr1": flags}}
    pairs = {name: (pd.DataFrame({"chrom": "chr1", "point_bp": np.array(bins) * 20000 + 10000}), None, tiers)
             for name, bins in {"p1": [0, 1, 50, 60], "p2": [70, 80]}.items()}
    table, summary = gap.null_attribution(pairs, {"chr1": 2_000_000}, "unified_20kb")
    first = table[table["flank_bp"].eq(0)].set_index("pair")
    assert first.loc["p1", ["in_tier", "outside", "share"]].tolist() == [2, 2, 0.5]
    assert first.loc["p1", "rate_ratio"] == pytest.approx((2 / 10) / (2 / 90))
    assert summary.loc[summary["flank_bp"].eq(0), "share_median"].iloc[0] == 0.25


def test_evaluator_has_no_tool_specific_input():
    source = (REPO / "scripts" / "benchmark" / "gap_evaluator.py").read_text()
    for word in ("gaps.tsv", "FP_Bounds_From_Gap", "compute_gap_qc", "SNAP"):
        assert word not in source
