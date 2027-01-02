"""Compute-node preflight. Only synthetic tables and tiles, no benchmark data."""
import os
from pathlib import Path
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


def synthetic_archive(tmp_path, losses=20, gains=20):
    scale, arrays = [], {}
    for panel, n, sign in (("weakened", losses, 1), ("strengthened", gains, -1)):
        for key, lim in f.LIMIT.items():
            value = sign * {"A": -.4, "B": .4, "B_minus_A": .8}[key]
            a = np.full((21, 21), value if n else np.nan)
            a[0, 0] = np.nan
            arrays[f"{panel}.{key}"] = a
            scale.append(dict(panel=panel, matrix=key, vmin=-lim, vmax=lim, n=n,
                              clipped_fraction=int(key == "B_minus_A") if n else np.nan))
    np.savez(tmp_path / "x.pileup.npz", **arrays)
    f.save(scale, tmp_path / "x.scale.tsv")
    counts = [losses, gains]
    loci = pd.DataFrame(dict(chrom="chr2", point_bp=np.arange(sum(counts))*500000,
                             direction=np.repeat(["weakened_in_B", "strengthened_in_B"], counts),
                             E=np.repeat([.4, -.4], counts), E_minus_background=np.repeat([.2, -.3], counts)))
    loci.loc[0, "E_minus_background"] = np.nan
    f.save(loci, tmp_path / "x.loci.tsv")
    return f.archive_tiles({"source": "x.scale.tsv", "pileup.npz": "x.pileup.npz",
                            "contract": "test", "commit": "test"}, {"chr2": 30000000})


def test_archive_direction_counts_and_scale(tmp_path, monkeypatch):
    monkeypatch.setattr(f, "ROOT", tmp_path)
    assert f.DIRECTIONS == {"weakened": "weakened_in_B", "strengthened": "strengthened_in_B"}
    panels, loci = synthetic_archive(tmp_path)
    assert len(panels) == 6
    loss, lost = panels["weakened", "B_minus_A"]
    gain, gained = panels["strengthened", "B_minus_A"]
    assert loss[1, 1] == .8 and gain[1, 1] == -.8
    assert lost["n_plotted"] == lost["n_finite"] == 20
    assert lost["n_matched"] == 19 and lost["insufficient"] and lost["clip"] == 1
    assert lost["value"] == pytest.approx(.2)
    assert gained["value"] == pytest.approx(-.3) and not gained["insufficient"]
    assert f.panel_stats(loci.iloc[:0], {}, 0)["insufficient"]
    assert f.panel_stats(loci.iloc[20:], {"chr2": 30000000}, 19)["insufficient"]


def test_draw_low_count_loss_and_missing_gain(tmp_path, monkeypatch):
    from matplotlib.backends.backend_pdf import PdfPages

    class CapturePage(PdfPages):
        def savefig(self, figure, **kwargs):
            self.page = figure
            super().savefig(figure, **kwargs)

    monkeypatch.setattr(f, "ROOT", tmp_path)
    panels, _ = synthetic_archive(tmp_path, losses=19, gains=0)
    rows = [dict(tool=t, default=19, FPR001=2, null_rate=.012, gap_OE=1., AP=.5) for t in f.TOOLS]
    with CapturePage(tmp_path / "page.pdf") as pdf:
        f.draw_page("RAD21", "call_rep1", {t: panels for t in f.TOOLS}, rows, tmp_path, pdf)
    assert (tmp_path / "page.pdf").stat().st_size and (tmp_path / "RAD21_call_rep1.png").stat().st_size
    labels = {t.get_text(): t.get_position()[0] for t in pdf.page.texts}
    axes = [ax for ax in pdf.page.axes if ax.images]
    loss, gain = axes[2], axes[5]
    assert labels["Loss  ·  weakened in B"] < loss.get_position().x1 < labels["Gain  ·  strengthened in B"]
    assert loss.get_position().x1 < gain.get_position().x0
    assert loss.images[0].get_array()[1, 1] == .8 and "plotted 19" in loss.get_title()
    assert "E−bg 0.200" in loss.get_xlabel()
    assert not loss.texts and axes[1].get_xlabel() == "insufficient n"
    assert sum("E−bg" in ax.get_xlabel() for ax in axes) == 16
    assert any("default calls only" in label and "exposed" in label for label in labels)
    assert "19/19 finite E" in labels
    assert pdf.page.axes[3].lines[0].get_xdata()[0] == 1.
    pdf.page.canvas.draw()
    for ax in pdf.page.axes[:5]:
        for text in ax.texts:
            if text.get_ha() == "right" and text.get_position()[0] > 0:
                assert text.get_window_extent().x0 > ax.get_window_extent().x1
    assert np.ma.getmaskarray(gain.images[0].get_array()).all() and "plotted 0" in gain.get_title()
    assert {t.get_text() for t in gain.texts} == {"missing"}
    assert axes[4].get_xlabel() == "insufficient n"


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
    for key in ("TMPDIR", "MPLCONFIGDIR", "PYTEST_DISABLE_PLUGIN_AUTOLOAD"):
        monkeypatch.setenv(key, "unused")
    events = []

    def failure(cmd, **kw):
        assert "pytest" in cmd and kw["check"]
        root = Path(os.environ["TMPDIR"])
        assert root.is_dir() and root.parent == tmp_path / "figures_v2"
        assert root.name.startswith(expected + "_tmp_")
        assert Path(os.environ["MPLCONFIGDIR"]) == root / "mpl"
        assert Path(cmd[cmd.index("--basetemp") + 1]) == root / "pytest"
        raise subprocess.CalledProcessError(1, cmd)

    monkeypatch.setattr(f.subprocess, "run", failure)
    monkeypatch.setattr(f, "figures", lambda out: events.append("main"))
    monkeypatch.setattr(f, "optional", lambda out: events.append("optional"))
    with pytest.raises(subprocess.CalledProcessError):
        f.main()
    assert not events
    first = os.environ["TMPDIR"]
    monkeypatch.setattr(f.subprocess, "run", lambda *a, **kw: events.append("tests"))
    f.main()
    assert events == ["tests", expected]
    assert os.environ["TMPDIR"] != first
    assert (tmp_path / "figures_v2" / expected / "COMPLETE").exists()


def test_nora_e4_exact_selection(tmp_path):
    frame = pd.DataFrame(dict(tool=f.TOOLS, obs_exp=np.arange(8) + .25, split="call_rep1",
                              tier="G1_4_union", flank_bp=0, track="unified_20kb",
                              operating_point="default", universe="tool_evaluable"))
    path = tmp_path / "nora.tsv"
    f.save(pd.concat([frame.assign(flank_bp=20000), frame.assign(tier="G3_raw_zero"),
                      frame.assign(split="null"), frame.assign(track="native_4kb"),
                      frame.assign(operating_point="matched"), frame.assign(universe="common"),
                      frame.iloc[::-1]]), path)
    assert f.nora_values(path).to_dict() == dict(zip(f.TOOLS, frame.obs_exp))
    f.save(frame.iloc[1:], tmp_path / "partial.tsv")
    with pytest.raises(ValueError, match="incomplete Nora"):
        f.nora_values(tmp_path / "partial.tsv")
    f.save(pd.concat([frame, frame]), tmp_path / "duplicated.tsv")
    with pytest.raises(ValueError):
        f.nora_values(tmp_path / "duplicated.tsv")


def test_equal_k_finite_scores_cutoff_ties_and_block_ci():
    truth = np.array([1, 1, 0, 0, 0], bool)
    blocks = np.array(["a", "b", "b", "a", "a"])
    scores = {t: np.array([3., 2., 2., 2., 1.]) for t in f.TOOLS}
    scores[f.V2] = np.array([2., 1., -np.inf, np.nan, 0.])
    rows = {(r["tool"], r["K"]): r for r in f.posthoc.equal_k(truth, scores, blocks)}
    assert set(rows) == {(t, k) for t in f.TOOLS for k in (1, 3)}
    assert rows[f.V2, 3]["value"] == pytest.approx(2/3)
    assert rows[f.V2, 3]["ci_low"] == .5 and rows[f.V2, 3]["ci_high"] == 1.
    tied = rows[f.BS, 3]
    assert tied["tied"] == 3 and tied["tie_slots"] == 2
    assert tied["value"] == pytest.approx((1 + 2/3)/3)
    assert rows[f.BS, 1]["value"] == 1.
    with pytest.raises(ValueError, match="too few"):
        f.posthoc.equal_k(truth, {f.V2: np.full(5, -np.inf)}, blocks)


def test_gap_tiers_and_heldout_missing_sides():
    sites = pd.DataFrame(dict(chrom=["chr2", "chr1", "chr2", "chr1"], point_bp=[10000, 10000, 30000, 30000],
                              bc_a=[np.nan, 1., np.nan, 0.], bc_b=[np.nan, np.nan, 1., 0.]), index=[4, 2, 9, 7])
    tiers = {"G1_4_union": {"chr1": np.array([0, 0]), "chr2": np.array([1, 1])},
             "G3_raw_zero": {"chr1": np.array([0, 0]), "chr2": np.array([1, 0])}}
    tagged = f.posthoc.gap_flags(sites, tiers)
    rows = {r["tier"]: r for r in f.posthoc.tad_counts(tagged, tiers)}
    assert rows["all"] == dict(tier="all", n=4, neither=1, A_only=1, B_only=1, both=1)
    assert rows["G1_4_union"]["A_only"] == rows["outside_union"]["B_only"] == 1
    assert rows["G3_raw_zero"]["both"] == rows["G3_raw_zero"]["n"] == 1


def test_ice_expected_and_chromosome_summary(monkeypatch):
    import cooler
    from types import SimpleNamespace

    class Matrix:
        def extent(self, chrom):
            return (0, 21) if chrom == "chr2" else (21, 42)

        def bins(self):
            w = np.arange(1., 43.)
            w[10] = np.nan
            return pd.DataFrame({"weight": w})

    expected = pd.DataFrame({"region1": np.repeat(["chr1", "chr2"], 21), "dist": np.tile(np.arange(21), 2),
                             "count.sum": 12., "n_valid": 4, "n_total": 6,
                             "count.avg": 2., "balanced.avg": .5})
    oe = SimpleNamespace(clr=Matrix(), expected=expected, ignore=2)
    frame = pd.DataFrame(dict(chrom=["chr2", "chr1", "chr2"], point_bp=[210000, 10000, 10000],
                              split="null", tool="delta", matrix_split="null", role="same_pair", direction="loss"))
    # A 4 kb matrix has five bins for each ATA bin.
    class Fine(Matrix):
        def extent(self, chrom):
            first, last = super().extent(chrom)
            return 5*first, 5*last

        def bins(self):
            return pd.DataFrame({"weight": np.arange(210.)})

    monkeypatch.setattr(cooler, "Cooler", lambda path: Fine())
    f.posthoc.ice_and_expected(frame, oe, "fine", "A")
    assert frame.A_4000_weight.tolist() == [52, 107, 2]
    assert frame.A_20000_nan.tolist() == [True, False, False]
    assert frame.A_20000_low.tolist() == [False, False, True]
    assert frame.A_20000_valid_pairs.tolist() == [190 - 18, 0, 0]
    assert frame.A_20000_expected_counts[0] == 172 * 3  # 12/4 valid, versus 12/6 total
    assert frame.A_20000_balanced_expected[0] == 172 * .5
    assert np.isnan(frame.A_20000_expected_counts[1])
    summary = f.posthoc.is_summary(frame, {})
    row = summary[(summary.direction == "all") & (summary.chrom == "chr2")].iloc[0]
    assert row.n == 2 and row.fraction == pytest.approx(2/3)
    assert row.A_20000_nan == row.A_20000_expected_counts_n == 1
    assert row.A_20000_expected_counts_mean == 172 * 3


def test_rad21_matched_pair_roles(tmp_path, monkeypatch):
    import cooler
    from types import SimpleNamespace
    from benchmark import ata_evaluator as ata, gap_evaluator as gap

    empty = pd.DataFrame({"chrom": []})
    (tmp_path / "evaluation_gn").mkdir()
    empty.to_csv(tmp_path / "evaluation_gn/fasta_N_runs.tsv", sep="\t", index=False)
    monkeypatch.setattr(gap, "ucsc_gap", lambda path: empty)
    monkeypatch.setattr(gap, "ucsc_centromeres", lambda path: empty)
    monkeypatch.setattr(f.schema, "read_bed", lambda path: empty)
    monkeypatch.setattr(cooler, "Cooler", lambda uri: SimpleNamespace(chromnames=["chr1"]))
    monkeypatch.setattr(ata, "ObservedExpected", lambda uri: uri)
    masks, matrices = [], []

    def gap_tiers(*args, uri_a, uri_b, **kwargs):
        masks.append((uri_a, uri_b))
        return {"G1_4_union": {"chr1": np.array([0])}}

    def check_uris(frame, uri20, uri4, side):
        pair, = frame.matrix_split.unique()
        matrices.append((pair, side))
        base = tmp_path / "runs" / pair / "main/matched" / f"{side}.mcool"
        assert (uri20, uri4) == (f"{base}::resolutions/20000", f"{base}::resolutions/4000")

    monkeypatch.setattr(gap, "gap_tiers", gap_tiers)
    monkeypatch.setattr(f.posthoc, "ice_and_expected", check_uris)
    selected = {}
    for split in ("call_rep1", "call_rep2", "null"):
        sites = pd.DataFrame([dict(chrom="chr1", point_bp=10000, direction="loss", rank=1,
                                   score=1., source=split, bc_a=1., bc_b=1.)])
        selected[split] = {tool: sites for tool in f.posthoc.IS_TOOLS}
        if split != "null":
            selected[split]["TADCompare"] = sites
    results = f.posthoc.rad21(selected, tmp_path, tmp_path, {"chr1": 20000})
    folders = [tmp_path / "runs" / pair / "main/matched" for pair in selected]
    assert sorted(masks) == sorted((f"{p}/A.mcool::resolutions/4000", f"{p}/B.mcool::resolutions/4000")
                                  for p in folders)
    assert sorted(matrices) == sorted((pair, side) for pair in selected for side in "AB")
    treatment = {("call_rep1", "call_rep1", "calling"), ("call_rep1", "call_rep2", "scoring"),
                 ("call_rep2", "call_rep2", "calling"), ("call_rep2", "call_rep1", "scoring")}
    expected = treatment | {("null", "null", "same_pair")}
    rows = results["IS_sites"]
    for tool in f.posthoc.IS_TOOLS:
        roles = [(r.split, r.matrix_split, r.role) for r in rows.itertuples() if r.tool == tool]
        assert sorted(roles) == sorted(expected)
    tad = results["TADCompare"]
    assert {(r.split, r.mask_split, r.role) for r in tad.itertuples()} == treatment
    for r in tad.itertuples():
        assert r.scoring_split == {"call_rep1": "call_rep2", "call_rep2": "call_rep1"}[r.split]
    for table, key in [(rows, "matrix_split"), (tad, "mask_split")]:
        for r in table.itertuples():
            assert r.source == r.split
            assert r.matched_folder == tmp_path / "runs" / getattr(r, key) / "main/matched"


def test_redraw_archived_null_with_low_count(tmp_path, monkeypatch):
    monkeypatch.setattr(f, "INDEX", tmp_path)
    monkeypatch.setattr(f, "FOLDS", {"RAD21": ("call_rep1", "call_rep2")})
    folder = tmp_path / "figures_v1/optional"
    folder.mkdir(parents=True)
    (folder / "COMPLETE").touch()
    records = []
    for t in f.TOOLS:
        arrays = {}
        for panel, n in [("weakened", 194), ("strengthened", 2)]:
            for key in f.LIMIT:
                arrays[f"{panel}.{key}"] = np.zeros((21, 21))
                records.append(dict(dataset="RAD21", tool=t, panel=panel, matrix=key, n_plotted=n,
                                    cap=196, insufficient=n < 20, clip=0.))
        np.savez(folder / f"RAD21_{t}.same_pair_null.npz", **arrays)
    f.save(records, folder / "same_pair_null.tsv")
    f.redraw_null(tmp_path)
    assert (tmp_path / "descriptive_same_pair_null.pdf").stat().st_size
    assert (tmp_path / "RAD21_null.png").stat().st_size
