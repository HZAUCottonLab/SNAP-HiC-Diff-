"""Compute-node preflight. Only synthetic tables and tiles, no benchmark data."""
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

from benchmark import multitool_figures as f


def test_grouped_ties_and_paired_draws(monkeypatch):
    truth = np.array([True, False, True, False])
    scores = {f.V2: np.array([2., -np.inf, -np.inf, -np.inf]),
              f.DEV31: np.array([1., 0., 1., 0.]), f.BS: np.array([2., 2., 1., 1.])}
    blocks = ["a", "a", "b", "b"]
    monkeypatch.setattr(f.u2, "block_draws", lambda n: np.array([[2, 0], [1, 1], [0, 2]]))
    rows = {(r["tool"], r["reference"]): r for r in f.ap_intervals(truth, scores, blocks)}
    assert rows[f.V2, "absolute"]["value"] == pytest.approx(.75)
    assert rows[f.BS, "absolute"]["value"] == pytest.approx(.5)
    for ref in (f.V2, f.DEV31):
        expected = f.u2.auprc_difference(truth, scores[f.BS], scores[ref], blocks)
        assert rows[f.BS, ref]["finite_draws"] == 3
        for key, value in expected.items():
            assert rows[f.BS, ref][key] == pytest.approx(value)


@pytest.mark.parametrize("split", ["call_rep1", "call_rep2"])
def test_controls_reject_drift(split):
    values = dict(zip((f.V2, f.DEV31), f.CONTROLS[split]))
    f.check_controls(split, values)
    values[f.V2] += .00001
    with pytest.raises(ValueError, match="R2 mismatch"):
        f.check_controls(split, values)


def test_archive_direction_counts_and_scale(tmp_path, monkeypatch):
    monkeypatch.setattr(f, "ROOT", tmp_path)
    scale, arrays = [], {}
    for panel in f.DIRECTIONS:
        for key, lim in f.LIMIT.items():
            a = np.full((21, 21), {"A": -.4, "B": .4, "B_minus_A": .8}[key])
            a[0, 0] = np.nan
            arrays[f"{panel}.{key}"] = a
            scale.append(dict(panel=panel, matrix=key, vmin=-lim, vmax=lim, n=20,
                              clipped_fraction=int(key == "B_minus_A")))
    np.savez(tmp_path / "x.pileup.npz", **arrays)
    f.save(scale, tmp_path / "x.scale.tsv")
    loci = pd.DataFrame(dict(chrom="chr2", point_bp=np.arange(40)*500000,
                             direction=np.repeat(list(f.DIRECTIONS.values()), 20), E=.4, E_minus_background=.2))
    loci.loc[0, "E_minus_background"] = np.nan
    f.save(loci, tmp_path / "x.loci.tsv")
    panels, _ = f.archive_tiles({"source": "x.scale.tsv", "pileup.npz": "x.pileup.npz",
                                 "contract": "test", "commit": "test"}, {"chr2": 30000000})
    assert len(panels) == 6
    lost = panels["weakened", "B_minus_A"][1]
    assert lost["n_plotted"] == lost["n_finite"] == 20
    assert lost["n_matched"] == 19 and lost["insufficient"] and lost["clip"] == 1
    assert lost["value"] == pytest.approx(.2)
    assert not panels["strengthened", "A"][1]["insufficient"]
    assert f.panel_stats(loci.iloc[:0], {}, 0)["insufficient"]
    assert f.panel_stats(loci.iloc[20:], {"chr2": 30000000}, 19)["insufficient"]


def test_reject_wrong_tile_or_sign():
    tiles = {k: np.ones((21, 21)) for k in f.LIMIT}
    with pytest.raises(AssertionError):
        f.check_tiles(tiles)
    tiles["A"] = np.zeros((20, 21))
    with pytest.raises(ValueError, match="grid"):
        f.check_tiles(tiles)


def test_4c_matches_exact_bins_before_filtering():
    first = pd.DataFrame(dict(chrom=["chr1", "chr2"], point_bp=[10000, 10000], E=[.2, np.nan]))
    second = first.assign(chrom=["chr3", "chr2"], E=[.3, .7])
    frame = f.classify_sites({f.V2: first, f.DEV31: second})
    assert frame.subset.tolist() == ["v2_only", "shared", "v3.1_only", "shared"]
    assert frame.loc[frame.subset == "shared", "E"].isna().sum() == 1


def test_4c_uses_split_insulation_and_tool_specific_controls(tmp_path, monkeypatch):
    monkeypatch.setattr(f, "insulation", lambda split, side: tmp_path / (split + side))
    for side, value in (("A", .2), ("B", .6)):
        f.save([dict(chrom="chr1", start=0, log2_insulation_score_100000=value)],
               f.insulation("call_rep2", side))
    sites = pd.DataFrame(dict(chrom=["chr1"], point_bp=[10000], bc_a=[.8], bc_b=[.3], E=[.5]))
    loci = {f.V2: sites.assign(E_minus_background=.1), f.DEV31: sites.assign(E_minus_background=.2)}
    calls = {t: sites[f.KEY].assign(bs_a=.12, bs_b=.03) for t in loci}
    frame = f.diagnostic("call_rep2", loci, calls)
    assert frame.delta_IS_20kb.tolist() == pytest.approx([.4, .4])
    assert frame.tau.tolist() == [.1, .1]
    assert frame["either_BS_ge_0.1"].all() and not frame["either_BS_ge_0.2"].any()
    rows = [r for r in f.describe_sites(frame) if r["chrom"] == "ALL"]
    assert {r["tool"]: r["E_minus_background_mean"] for r in rows} == {f.V2: .1, f.DEV31: .2}


def test_optional_scope(monkeypatch, tmp_path):
    monkeypatch.setattr(f, "MOUSE", tmp_path)
    (tmp_path / "chrom.sizes").write_text("chr2\t100000000\nchr3\t50000000\n")
    with pytest.raises(ValueError, match="chromosome set"):
        f.sizes_for("Nora")
    with pytest.raises(ValueError):
        f.cell("Nora", "call_rep2", f.V2)
    index = pd.DataFrame([dict(dataset="Nora", split="call_rep1", tool=f.V2, source="../outside.tsv")])
    with pytest.raises(ValueError, match="outside archive"):
        f.indexed_tiles(index.set_index(["dataset", "split", "tool"]), "Nora", "call_rep1", f.V2, {})
    assert f.CAP == {"RAD21": 196, "Nora": 75}


@pytest.mark.parametrize("args, expected", [([], "main"), (["--optional-null-and-gap"], "optional")])
def test_entrypoint_requires_preflight_and_isolates_jobs(monkeypatch, tmp_path, args, expected):
    monkeypatch.setattr(f, "INDEX", tmp_path)
    monkeypatch.setattr(sys, "argv", ["figures", *args])
    events = []

    def failure(cmd, **kw):
        assert "pytest" in cmd and kw["check"]
        raise subprocess.CalledProcessError(1, cmd)

    monkeypatch.setattr(f.subprocess, "run", failure)
    monkeypatch.setattr(f, "figures", lambda out: events.append("main"))
    monkeypatch.setattr(f, "optional", lambda out: events.append("optional"))
    with pytest.raises(subprocess.CalledProcessError):
        f.main()
    assert not events
    monkeypatch.setattr(f.subprocess, "run", lambda *a, **kw: events.append("tests"))
    f.main()
    assert events == ["tests", expected]
    assert (tmp_path / "figures_v1" / expected / "COMPLETE").exists()
