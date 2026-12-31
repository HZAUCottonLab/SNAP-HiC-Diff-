"""Numerical and end-to-end contract for split/fusion candidate summaries."""
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
import yaml

from test_locus_heatmap_isolation import COMPARISON, REPO, _fixture, _fixture_provenance, _run
sys.path.insert(0, str(REPO / "scripts"))
import plot_aggregate_loci as agg
from locus_heatmap_config import parse_locus_heatmap_settings
from locus_heatmap_workflow import normalize_heatmap_cli
from plot_locus_heatmap import BatchCache


def configuration():
    return yaml.safe_load((REPO / "config/config.yaml").read_text())


@pytest.mark.parametrize("step,span,half", [(4000, 200000, 50), (8000, 200000, 25), (4000, 8000, 2)])
def test_grid_and_cli(step, span, half):
    cfg = configuration()
    cfg["resolution"] = step
    cfg["locus_heatmap"].update(resolution=step, context_bp=80000)
    cfg = normalize_heatmap_cli(cfg, {"locus_heatmap": {"aggregate_half_width_bp": str(span)}})
    settings = parse_locus_heatmap_settings(cfg, step)
    assert settings.aggregate_half_bins == half
    assert agg.Group(half).matrices.mean().shape == (3, 2*half+1, 2*half+1)


@pytest.mark.parametrize("span", [0, True, 8001, -4000, 3.5, "4000"])
def test_invalid_span(span):
    cfg = configuration()
    cfg["locus_heatmap"]["aggregate_half_width_bp"] = span
    with pytest.raises(ValueError, match="aggregate_half_width_bp"):
        parse_locus_heatmap_settings(cfg, 4000)


def test_both_chromosome_ends_sparse_zeros_gaps_and_is(tmp_path):
    cfg = configuration()
    cfg["locus_heatmap"].update(aggregate_half_width_bp=8000, max_fill_gap_bins=1)
    settings = parse_locus_heatmap_settings(cfg, 4000)
    # Explicit stored zero differs from an absent pixel.
    matrix = np.arange(49, dtype=float).reshape(7, 7)
    i, j = np.where(matrix != 2)
    oe = tmp_path / "oe.npz"
    sp.save_npz(oe, sp.csr_matrix((matrix[i, j], (i, j)), shape=(7, 7)))
    gaps = tmp_path / "gaps.tsv"
    gaps.write_text("chrom\tbin_start\tbin_end\nchr1\t4000\t8000\nchr1\t12000\t16000\nchr1\t16000\t20000\n")
    cache = BatchCache()
    def get(point):
        return agg.window(cache, "chr1", (None, oe, gaps), 28000, point, settings, np.arange(7.))
    left, a, clipped = get(0)
    assert clipped and np.isnan(left[:2, :]).all() and np.isnan(left[:, :2]).all()
    assert left[2, 2] == 0 and np.isnan(left[2, 4]) and left[4, 2] == 14
    assert np.isnan(left[3, :]).all() and np.isnan(left[:, 3]).all()
    np.testing.assert_allclose(a, [np.nan, np.nan, 0, np.nan, 2])
    right, b, clipped = get(24000)
    assert clipped and np.isnan(right[3:, :]).all() and np.isnan(right[:, 3:]).all()
    np.testing.assert_allclose(b, [np.nan, 5, 6, np.nan, np.nan])
    assert right[2, 2] == 48
    inner, _, clipped = get(12000)
    assert not clipped and np.isnan(inner[2:4, :]).all() and np.isnan(inner[:, 2:4]).all()


def test_paired_delta_not_difference_of_unmatched_means():
    cfg = configuration()
    cfg.update(comparison="demo", sample_a="s1", sample_b="s2", display_labels=["WT", "KO"])
    cfg["locus_heatmap"]["aggregate_half_width_bp"] = 8000
    settings = parse_locus_heatmap_settings(cfg, 4000)
    group = agg.Group(2)
    first = np.full((2, 5, 5), 1.)
    first[1] = 4.
    first[1, 2, 2] = np.nan
    second = np.full_like(first, 50.)
    second[1] = 51.
    second[0, 1, 2] = np.nan
    second[:, 0, 0] = np.nan
    group.add(first, np.ones((2, 5)), (False, True))
    group.add(second, np.full((2, 5), 3.), (False, False))
    mean = group.matrices.mean()
    assert mean[2, 2, 2] == 1 and mean[2, 1, 2] == 3 and mean[2, 0, 0] == 3
    assert mean[2, 2, 2] != mean[1, 2, 2] - mean[0, 2, 2]
    assert np.all(group.profiles.mean() == 2)
    info = group.stats("gained_in_B", 4, cfg, settings)
    assert info["center_3x3_mean_b_minus_a"] == pytest.approx(2)
    assert info["center_3x3_mean_a"] == pytest.approx((8*25.5+1)/9)
    assert info["center_3x3_mean_b"] == pytest.approx((8*27.5+51)/9)
    assert info["n"] == 2 and info["filtered_out_n"] == 2 and info["truncated_n"] == 1
    assert info["finite_observations_b_minus_a"] == 47
    assert info["label_b"] == "KO"


def test_zero_groups_no_cache(tmp_path, monkeypatch):
    cfg = configuration()
    cfg.update(comparison="demo", sample_a="s1", sample_b="s2", display_labels=["WT", "KO"])
    settings = parse_locus_heatmap_settings(cfg, 4000)
    monkeypatch.setattr(agg, "BatchCache", lambda: pytest.fail("no matrices for empty sets"))
    groups = agg.accumulate(pd.DataFrame(), cfg, settings)
    for state, group in groups.items():
        row = group.stats(state, 3, cfg, settings)
        assert row["n"] == 0 and row["center_3x3_mean_a"] is None
        assert row["valid_loci_b_minus_a"] == 0
    path = tmp_path / "empty.pdf"
    agg.plot(groups, cfg, settings, path)
    assert path.read_bytes().startswith(b"%PDF-") and not list(tmp_path.glob("*.png"))


def test_aggregate_real_workflow_and_noop(tmp_path):
    root, cfg, loci, h = _fixture(tmp_path)
    conf = yaml.safe_load(cfg.read_text())
    conf["locus_heatmap"].update(formats=["pdf"], aggregate_half_width_bp=8000,
                                 labels={COMPARISON: ["WT", "KO"]})
    cfg.write_text(yaml.safe_dump(conf))
    _fixture_provenance(root, cfg, loci)
    sp.save_npz(root / "source/oe/L134/L134__chr1_oe.npz", sp.csr_matrix(np.full((8, 8), .75)))
    result, text = _run(root, cfg, h, "aggregate", cluster=False)
    assert result.returncode == 0, text[-2400:]
    summary = h.parent / "locus_summary"
    pdf = summary / "split_fusion_aggregate.pdf"
    tsv = summary / "split_fusion_aggregate_stats.tsv"
    assert pdf.read_bytes().startswith(b"%PDF-") and not list(h.parent.rglob("*.png"))
    rows = pd.read_csv(tsv, sep="\t")
    assert rows.point_state.tolist() == list(agg.STATES) and rows.n.tolist() == [1, 0]
    assert rows.boundary_primary_n.tolist() == [1, 0]
    assert rows.width_bins.eq(5).all() and rows.source.eq("filtered_loci.tsv").all()
    assert rows.label_a.eq("WT").all() and rows.label_b.eq("KO").all()
    assert rows.iloc[0].center_3x3_mean_b_minus_a == pytest.approx(.5)
    assert pd.isna(rows.iloc[1].center_3x3_mean_b_minus_a)
    stamp = (pdf.stat().st_mtime_ns, tsv.stat().st_mtime_ns)
    result, text = _run(root, cfg, h, "aggregate-noop", cluster=False)
    assert result.returncode == 0 and "Nothing to be done" in text, text[-2400:]
    assert stamp == (pdf.stat().st_mtime_ns, tsv.stat().st_mtime_ns)
    assert not (root / "UPSTREAM_SENTINEL").exists()
