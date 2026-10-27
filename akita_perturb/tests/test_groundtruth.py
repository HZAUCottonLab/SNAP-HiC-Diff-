"""Ground truth and the zero-effect background pool.

Two properties are load-bearing and both are measured rather than assumed:

1. The truth is derived in the COUNT domain the pipeline sees, with the 1/d
   distance trend removed. On the bench20 CTCF pair the raw-count row effect
   selects bins 16-25, 30-41, 252-255 and the per-diagonal O/E effect selects
   10-12, 28-39, 120-126, 252-255 -- the second is the only one that surfaces
   the neighbourhood of the insertion (edit at bin 128). Neither unpadded mask
   contains bin 128; ``build``'s ``pad_bins=2`` is what brings 118-128 over it.
   Both behaviours are pinned here.

2. The background pool is built only from ``random_insert``, the unscored
   class. A class that is both background and test inflates its own p-values,
   so the separation is asserted, not documented.
"""
import os
import sys

import numpy as np
import pandas as pd
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.join(os.path.dirname(HERE), "scripts")
if SCRIPTS not in sys.path:
    sys.path.insert(0, SCRIPTS)

import build_bench_background as bbb  # noqa: E402
import groundtruth as gt  # noqa: E402

BENCH20 = os.path.join(os.path.dirname(HERE), "results", "bench20")
INDEX = os.path.join(BENCH20, "index.tsv")
#: The COMMITTED pairs file belongs to whatever index was generated last, and
#: that is now the 300-locus one. A test that pairs bench20's index with it is
#: asserting against two different datasets, so tests that need pairs derive
#: them from the index they actually use (see `_pairs_for`).
PAIRS = os.path.join(os.path.dirname(HERE), "config", "bench_pairs.yaml")


def _pairs_for(index_path, out_dir):
    """Build pairs+manifest+config for ``index_path`` under ``out_dir``.

    Returns the pairs path. Keeps a test self-contained: the artifacts it
    validates are the ones its own index describes, rather than whichever
    dataset `config/bench_pairs.yaml` currently holds.
    """
    import tempfile

    from make_bench_configs import write_bench_artifacts

    frame = pd.read_csv(index_path, sep="\t")
    written = write_bench_artifacts(frame, out_dir or tempfile.mkdtemp())
    return written["pairs"]

have_bench20 = pytest.mark.skipif(
    not os.path.isfile(INDEX), reason="bench20 index not generated")


# ---------------------------------------------------------------------------
# Synthetic count matrices
# ---------------------------------------------------------------------------

def _counts(n, c=1e6, seed=0):
    """A realistic 1/d count field: counts fall off with |i-j|."""
    rng = np.random.default_rng(seed)
    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    with np.errstate(divide="ignore"):
        base = c / np.maximum(d, 1)
    m = base * np.exp(rng.normal(0, 0.15, size=(n, n)))
    m = (m + m.T) / 2
    m[d < gt.MIN_DISTANCE] = 0
    return np.rint(m).astype(np.int64)


def _write(tmp_path, name, mat):
    from akita_perturb.scripts.reconstruct_counts import write_counts_cool
    path = str(tmp_path / name)
    write_counts_cool(mat, path, bin_size=4096, chrom="chr1", chrom_offset=0)
    return path


# ---------------------------------------------------------------------------
# The statistic
# ---------------------------------------------------------------------------

def test_row_effect_is_mean_absolute_row_difference():
    ctrl = np.zeros((5, 5))
    pert = np.zeros((5, 5))
    pert[2, :] = [1.0, 1.0, 0.0, 1.0, 1.0]
    assert gt.row_effect(ctrl, pert).tolist() == [0.0, 0.0, 0.8, 0.0, 0.0]


def test_row_effect_treats_nan_as_no_observation():
    ctrl = np.array([[0.0, np.nan], [1.0, 0.0]])
    pert = np.array([[1.0, np.nan], [1.0, 0.0]])
    # Row 0: only the finite pixel counts, so the mean is 1.0, not 0.5.
    assert gt.row_effect(ctrl, pert).tolist() == [1.0, 0.0]


def test_per_diagonal_log2_oe_centres_each_diagonal_on_its_own_mean():
    """O/E has arithmetic mean 1 per diagonal -- the pipeline's E convention.

    The log2 of a mean-one set is NOT mean zero (that would need a geometric
    mean), so the check is made in linear space.
    """
    n = 30
    counts = _counts(n)
    oe = gt.per_diagonal_log2_oe(counts)
    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    for k in range(gt.MIN_DISTANCE, n):
        band = oe[d == k]
        band = band[np.isfinite(band)]
        if band.size:
            assert float((2.0 ** band).mean()) == pytest.approx(1.0, abs=1e-9), (
                f"diagonal {k} is not O/E against its own mean"
            )


def test_per_diagonal_log2_oe_keeps_the_band_the_pipeline_masks_empty():
    n = 10
    oe = gt.per_diagonal_log2_oe(_counts(n))
    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    assert np.isnan(oe[d < gt.MIN_DISTANCE]).all()


def test_per_diagonal_log2_oe_rejects_a_non_square_matrix():
    with pytest.raises(ValueError, match="square"):
        gt.per_diagonal_log2_oe(np.zeros((3, 4)))


def test_identical_arms_have_zero_effect():
    c = _counts(30)
    assert np.allclose(gt.row_effect_counts(c, c), 0.0)


def test_effect_ignores_a_pure_rescale_of_the_whole_matrix():
    """A global amplitude change is an O/E level, not a per-bin effect.

    Per-diagonal centring removes it, which is what makes the effect robust to
    the Sinkhorn rescale to a fixed maximum in reconstruct_counts.
    """
    c = _counts(25)
    scaled = np.rint(c.astype(float) * 3.0).astype(np.int64)
    assert np.allclose(gt.row_effect_counts(c, scaled), 0.0, atol=1e-9)


def test_distance_trend_dominates_raw_counts_but_not_the_oe_effect():
    """The measured failure mode, reproduced on a synthetic pair.

    Two changes are applied: a 10% one on a NEAR-diagonal row (where counts are
    ~1/d large) and a 30% one on a FAR row (where they are small). On raw
    counts the small near-diagonal change wins, so a rank threshold would pick
    it and miss the larger real one -- the same effect that, on the bench20
    CTCF pair, makes the raw row effect report the diagonal rather than the
    insertion's neighbourhood (raw: 16-25, 30-41, 252-255; O/E: 10-12, 28-39,
    120-126, 252-255). Per-diagonal O/E removes the trend and the far change
    wins.
    """
    n = 256
    ctrl = _counts(n)
    pert = ctrl.copy()
    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))

    near, far = 100, 200
    sel = d[near] >= gt.MIN_DISTANCE
    pert[near, sel] = np.rint(pert[near, sel] * 1.10)
    pert[sel, near] = pert[near, sel]

    sel = d[far] >= 40
    pert[far, sel] = np.rint(pert[far, sel] * 1.30)
    pert[sel, far] = pert[far, sel]

    raw = np.abs(pert - ctrl).mean(axis=1)
    oe = gt.row_effect_counts(ctrl, pert)
    assert np.argmax(raw) == near, "synthetic setup does not reproduce the bias"
    assert np.argmax(oe) == far


def test_affected_bins_applies_both_bars():
    row = np.array([0.001] * 10 + [0.5] * 2)
    mask, _ = gt.affected_bins_from_effect(row, min_effect=0.02, rel_quantile=0.9)
    assert mask[-2:].all() and not mask[:-2].any(), (
        "the absolute floor must exclude a tiny effect even at high quantile"
    )


def test_affected_bins_returns_nothing_when_the_effect_is_below_the_floor():
    mask, row = gt.affected_bins_from_effect(np.full(10, 0.005), min_effect=0.02)
    assert not mask.any()


def test_merge_runs_bridges_a_one_bin_gap():
    mask = np.array([True, False, True, False, False, True])
    # The 2-bin gap at 3-4 is too wide for max_gap=1 and stays open.
    assert gt.merge_runs(mask).tolist() == [True, True, True, False, False, True]


def test_merge_runs_leaves_a_wide_gap_alone():
    mask = np.array([True, False, False, False, True])
    assert gt.merge_runs(mask).tolist() == [True, False, False, False, True]


def test_regions_reports_genomic_coordinates_with_the_offset():
    mask = np.zeros(10, dtype=bool)
    mask[2:4] = True
    regs = gt.regions(mask, bin_size=100, chrom="chr1", offset=1000)
    assert regs == [{"chrom": "chr1", "start": 1200, "end": 1400}]


def test_regions_padding_widens_the_span_and_clips_at_the_edge():
    mask = np.zeros(10, dtype=bool)
    mask[0] = True
    regs = gt.regions(mask, bin_size=100, chrom="chr1", offset=0, pad_bins=2)
    assert len(regs) == 1
    assert (regs[0]["start"], regs[0]["end"]) == (0, 300)


def test_regions_padding_joins_runs_that_overlap_once_dilated():
    """Padding is dilation, and dilation may merge two regions into one.

    Bins 0 and 5 with pad_bins=2 cover 0-2 and 3-7, which touch -- so the
    output is a single region, not two.
    """
    mask = np.zeros(10, dtype=bool)
    mask[0] = True
    mask[5] = True
    regs = gt.regions(mask, bin_size=100, chrom="chr1", offset=0, pad_bins=2)
    assert [(r["start"], r["end"]) for r in regs] == [(0, 800)]


def test_regions_carries_the_peak_effect_over_its_own_bins_only():
    mask = np.zeros(10, dtype=bool)
    mask[4] = True
    effect = np.arange(10, dtype=float)
    regs = gt.regions(mask, bin_size=100, chrom="chr1", offset=0, pad_bins=1,
                      row_effect=effect)
    # Padding to [3, 6) includes bins 3, 4, 5; the peak inside is 5.0, NOT the
    # global maximum 9.0.
    assert len(regs) == 1
    assert regs[0]["row_effect_max"] == 5.0


def test_regions_returns_empty_for_an_empty_mask():
    assert gt.regions(np.zeros(8, dtype=bool), 100, "chr1", 0) == []


# ---------------------------------------------------------------------------
# build: the path-pair form
# ---------------------------------------------------------------------------

def test_build_accepts_a_path_pair_without_a_sidecar(tmp_path):
    n = 128
    ctrl = _counts(n, seed=1)
    pert = ctrl.copy()
    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    far = d[60] >= 20
    pert[60, far] = np.rint(pert[60, far] * 1.4)
    pert[far, 60] = pert[60, far]

    res = gt.build(_write(tmp_path, "c.cool", ctrl),
                   _write(tmp_path, "p.cool", pert))
    assert res["meta"]["chrom"] == "chr1"
    assert res["meta"]["bin_size"] == 4096
    assert res["n_affected_bins"] > 0
    hit = [r for r in res["regions"] if r["start"] <= 60 * 4096 < r["end"]]
    assert hit, "the changed bin fell outside every truth region"
    assert set(hit[0]) == {"chrom", "start", "end", "row_effect_max"}


def test_build_still_accepts_a_sidecar(tmp_path):
    n = 64
    ctrl = _counts(n)
    pert = ctrl.copy()
    pert[10, 40:] = np.rint(pert[10, 40:] * 2)
    pert[40:, 10] = pert[10, 40:]
    import json
    side = tmp_path / "meta.json"
    side.write_text(json.dumps({"bin_size": 4096, "chrom": "chr1",
                                "start": 5000}))
    res = gt.build(_write(tmp_path, "c.cool", ctrl),
                   _write(tmp_path, "p.cool", pert), str(side))
    assert res["meta"]["start"] == 5000
    assert all(r["start"] >= 5000 for r in res["regions"])


def test_build_reads_genomic_start_from_a_simulate_sidecar(tmp_path):
    """``simulate.py`` writes ``genomic_start``, not ``start``."""
    import json
    side = tmp_path / "meta.json"
    side.write_text(json.dumps({"bin_size": 4096, "chrom": "chr1",
                                "genomic_start": 2_000_000,
                                "genomic_offset": 0}))
    res = gt.build(_write(tmp_path, "c.cool", _counts(32)),
                   _write(tmp_path, "p.cool", _counts(32, seed=9)), str(side))
    assert res["meta"]["start"] == 2_000_000


def test_build_rejects_arms_of_different_shape(tmp_path):
    with pytest.raises(ValueError, match="shape"):
        gt.build(_write(tmp_path, "c.cool", _counts(32)),
                 _write(tmp_path, "p.cool", _counts(40)))


def test_build_reconstructs_a_log2_map_before_differencing(tmp_path):
    """A predicted log2(O/E) map must be reconstructed, not differenced as-is."""
    from akita_perturb.scripts.write_cool import write_cool
    n = 64
    log2oe = np.full((n, n), 0.5)
    log2oe = (log2oe + log2oe.T) / 2
    path = str(tmp_path / "pred.cool")          # value_type defaults to log2_oe
    write_cool(log2oe, "chr1", 0, path, bin_size=4096)

    counts = gt.load_counts(path)
    assert counts.min() >= 0 and counts.dtype == np.float64
    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    assert (counts[d < gt.MIN_DISTANCE] == 0).all(), "diagonal band not masked"


@have_bench20
def test_load_counts_leaves_a_counts_matrix_untouched():
    import cooler
    path = os.path.join(BENCH20, "L00000__ctcf_insert__ctrl.cool")
    assert np.array_equal(gt.load_counts(path),
                          cooler.Cooler(path).matrix(balance=False)[:])


@have_bench20
def test_truth_on_a_real_pair_lands_on_the_edit():
    """The measured acceptance property: an insertion's truth covers its edit.

    L00000's CTCF insertion sits at region_bp 524288 = bin 128 (read from
    ``results/bench20/log2/L00000__ctcf_insert.index.json``, whose ``region_bp``
    is the
    region-relative coordinate -- the sidecar's ``pos`` field is in the EDIT
    WINDOW's coordinates, 589824, and using it directly would test a bin the
    edit is not in).

    This passes WITH ``pad_bins=2``: the unpadded mask stops at bin 126 and the
    padding carries the region to 128. That is by design -- an edit's own bin
    moves less than its neighbourhood -- and ``test_padding_not_signal_reaches_
    the_edit`` below states the dependence explicitly rather than leaving it
    implicit.
    """
    res = gt.build(
        os.path.join(BENCH20, "L00000__ctcf_insert__ctrl.cool"),
        os.path.join(BENCH20, "L00000__ctcf_insert__pert.cool"))
    edit_bp = 524288
    assert any(r["start"] <= edit_bp < r["end"] for r in res["regions"]), (
        f"no truth region covers the edit at {edit_bp}: {res['regions']}"
    )


@have_bench20
def test_padding_not_signal_reaches_the_edit():
    """What the acceptance test above actually depends on.

    Stated as its own property so nobody reads more into the other test than
    the numbers support: the unpadded affected mask on this pair ends at bin
    126 and does not contain the edit at 128. Padding is what closes the gap,
    and if the padding were ever removed the acceptance test would fail for a
    reason that has nothing to do with the statistic.
    """
    ctrl = gt.load_counts(os.path.join(BENCH20, "L00000__ctcf_insert__ctrl.cool"))
    pert = gt.load_counts(os.path.join(BENCH20, "L00000__ctcf_insert__pert.cool"))
    mask, row = gt.affected_bins(ctrl, pert)
    merged = gt.merge_runs(mask)
    edit_bin = 524288 // 4096
    assert not merged[edit_bin], (
        "the unpadded mask now contains the edit bin; the padding caveat in "
        "test_truth_on_a_real_pair_lands_on_the_edit is stale and should go"
    )
    padded = gt.regions(merged, 4096, "chr1", 0, pad_bins=2, row_effect=row)
    assert any(r["start"] // 4096 <= edit_bin <= r["end"] // 4096 - 1
               for r in padded), "padding no longer reaches the edit either"


@have_bench20
def test_identity_pair_has_no_affected_bins():
    res = gt.build(
        os.path.join(BENCH20, "L00000__identity__ctrl.cool"),
        os.path.join(BENCH20, "L00000__identity__pert.cool"))
    assert res["regions"] == []
    assert res["n_affected_bins"] == 0


def test_write_truth_emits_a_header_only_file_for_an_empty_result(tmp_path):
    out = gt.write_truth({"regions": []}, str(tmp_path / "t.tsv"))
    df = pd.read_csv(out, sep="\t")
    assert list(df.columns) == ["chrom", "start", "end", "row_effect_max"]
    assert df.empty


# ---------------------------------------------------------------------------
# The index -> pairs mapping
# ---------------------------------------------------------------------------

def _index(tmp_path, rows):
    path = tmp_path / "index.tsv"
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    return str(path)


def test_pairs_from_index_keys_on_locus_and_class(tmp_path):
    idx = _index(tmp_path, [
        {"locus_id": "L0", "perturbation": "ctcf_insert", "arm": "ctrl",
         "cool_uri": "a.cool", "sample_id": "L0__ctcf_insert__ctrl"},
        {"locus_id": "L0", "perturbation": "ctcf_insert", "arm": "pert",
         "cool_uri": "b.cool", "sample_id": "L0__ctcf_insert__pert"},
    ])
    assert gt.pairs_from_index(idx) == {
        ("L0", "ctcf_insert"): {"ctrl": "a.cool", "pert": "b.cool"}
    }


def test_pairs_from_index_rejects_a_half_written_pair(tmp_path):
    idx = _index(tmp_path, [
        {"locus_id": "L0", "perturbation": "ctcf_insert", "arm": "ctrl",
         "cool_uri": "a.cool", "sample_id": "L0__ctcf_insert__ctrl"},
    ])
    with pytest.raises(ValueError, match="malformed"):
        gt.pairs_from_index(idx)


def test_pairs_from_index_rejects_a_duplicated_arm(tmp_path):
    row = {"locus_id": "L0", "perturbation": "ctcf_insert", "arm": "ctrl",
           "cool_uri": "a.cool", "sample_id": "L0__ctcf_insert__ctrl"}
    idx = _index(tmp_path, [row, dict(row, cool_uri="other.cool"),
                            dict(row, arm="pert", cool_uri="b.cool",
                                 sample_id="L0__ctcf_insert__pert")])
    with pytest.raises(ValueError, match="malformed"):
        gt.pairs_from_index(idx)


# ---------------------------------------------------------------------------
# The truth CLI
# ---------------------------------------------------------------------------

@have_bench20
def test_cli_skips_identity_and_the_unscored_null_pool(tmp_path, capsys):
    rc = gt.main(["--index", INDEX, "--out", str(tmp_path)])
    assert rc == 0
    names = {p[:-4] for p in os.listdir(tmp_path)}
    assert not any("identity" in n for n in names)
    assert not any("random_insert" in n for n in names), (
        "random_insert is the unscored null pool and must not become a truth "
        "class"
    )
    assert any("ctcf_insert" in n for n in names)
    out = capsys.readouterr().out
    assert "skipped (identity, random_insert)" in out
    assert "pairs total" in out


@have_bench20
def test_cli_file_count_is_derived_from_the_index(tmp_path):
    """The count is whatever the index yields -- never a remembered total."""
    pairs = gt.pairs_from_index(INDEX)
    scored = {k for k in pairs if k[1] not in gt.UNSCORED}
    gt.main(["--index", INDEX, "--out", str(tmp_path)])
    assert len(os.listdir(tmp_path)) == len(scored)


@have_bench20
def test_cli_include_null_opt_in_emits_the_null_pool(tmp_path):
    gt.main(["--index", INDEX, "--out", str(tmp_path), "--include-null"])
    assert any("random_insert" in n for n in os.listdir(tmp_path))


# ---------------------------------------------------------------------------
# Background: the null pool must be disjoint from the scored classes
# ---------------------------------------------------------------------------

def _pairs_yaml(tmp_path, entries):
    path = tmp_path / "pairs.yaml"
    lines = ["comparisons:"]
    for name, a, b in entries:
        lines += [f"- name: {name}", f"  sample_a: {a}", f"  sample_b: {b}"]
    path.write_text("\n".join(lines) + "\n")
    return str(path)


def _null_index(tmp_path, loci=("L0", "L1")):
    rows = []
    for loc in loci:
        for arm in ("ctrl", "pert"):
            rows.append({"locus_id": loc, "perturbation": "random_insert",
                         "arm": arm, "cool_uri": f"{loc}.{arm}.cool",
                         "sample_id": f"{loc}__random_insert__{arm}"})
    return _index(tmp_path, rows)


def test_null_comparisons_reads_names_from_the_pairs_file(tmp_path):
    idx = _null_index(tmp_path)
    pairs = _pairs_yaml(tmp_path, [
        ("L0__random_insert__ctrl_vs_pert", "L0__random_insert__ctrl",
         "L0__random_insert__pert"),
        ("L1__random_insert__ctrl_vs_pert", "L1__random_insert__ctrl",
         "L1__random_insert__pert"),
    ])
    assert bbb.null_comparisons(idx, pairs) == [
        "L0__random_insert__ctrl_vs_pert", "L1__random_insert__ctrl_vs_pert"
    ]


def test_null_comparisons_refuses_a_locus_with_no_pair(tmp_path):
    idx = _null_index(tmp_path)
    pairs = _pairs_yaml(tmp_path, [
        ("L0__random_insert__ctrl_vs_pert", "L0__random_insert__ctrl",
         "L0__random_insert__pert"),
    ])
    with pytest.raises(ValueError, match="no pair"):
        bbb.null_comparisons(idx, pairs)


def test_null_comparisons_refuses_a_pair_that_runs_backwards(tmp_path):
    idx = _null_index(tmp_path)
    pairs = _pairs_yaml(tmp_path, [
        ("L0__random_insert__ctrl_vs_pert", "L0__random_insert__pert",
         "L0__random_insert__ctrl"),
    ])
    with pytest.raises(ValueError, match="ctrl -> pert"):
        bbb.null_comparisons(idx, pairs)


def test_null_comparisons_needs_random_insert_rows(tmp_path):
    idx = _index(tmp_path, [
        {"locus_id": "L0", "perturbation": "ctcf_insert", "arm": arm,
         "cool_uri": f"{arm}.cool", "sample_id": f"L0__ctcf_insert__{arm}"}
        for arm in ("ctrl", "pert")
    ])
    pairs = _pairs_yaml(tmp_path, [("x", "a", "b")])
    with pytest.raises(SystemExit, match="no random_insert"):
        bbb.null_comparisons(idx, pairs)


def _metrics(tmp_path, comp, n_rows=3):
    path = tmp_path / "w25" / "window_compare" / comp
    path.mkdir(parents=True, exist_ok=True)
    rows = [{
        "chrom": "chr1", "window_id": i, "window_start": i * 20480,
        "window_end": i * 20480 + 102400, "EC": 0.02, "IB": 0.01, "SP": 0.9,
        "raw_sum_cpm_a": 0.02, "raw_sum_cpm_b": 0.02, "nz_frac_a": 0.9,
        "nz_frac_b": 0.9, "MSE": 0.02, "SSIM": 0.98, "Spearman": 0.95,
        "NCC": 0.99, "tw_statistic": 5.0, "tw_pvalue": 1e-6,
        "comparison": comp, "sample_a": comp.split("_vs_")[0],
        "sample_b": comp.split("_vs_")[0],
    } for i in range(n_rows)]
    pd.concat([pd.DataFrame(rows)]).to_csv(
        path / f"{comp}_window_pair_metrics.tsv", sep="\t", index=False)
    return path / f"{comp}_window_pair_metrics.tsv"


def test_assemble_emits_the_production_column_order(tmp_path):
    comp = "L0__random_insert__ctrl_vs_pert"
    _metrics(tmp_path, comp)
    df = bbb.assemble(str(tmp_path), "w25", [comp])
    assert list(df.columns) == bbb.BACKGROUND_COLUMNS


def test_assemble_raises_when_a_comparison_is_missing(tmp_path):
    comp = "L0__random_insert__ctrl_vs_pert"
    _metrics(tmp_path, comp)
    with pytest.raises(bbb.PartialScaleError, match="1 of 2"):
        bbb.assemble(str(tmp_path), "w25",
                     [comp, "L1__random_insert__ctrl_vs_pert"])


def test_assemble_distinguishes_a_missing_scale_from_a_partial_one(tmp_path):
    """A never-run scale is skippable; a half-built one is not.

    A partial pool is smaller than it looks, which shifts every p-value
    computed against it, so it must be a hard error rather than a warning.
    """
    with pytest.raises(FileNotFoundError) as exc:
        bbb.assemble(str(tmp_path), "w25", ["L0__random_insert__ctrl_vs_pert"])
    assert not isinstance(exc.value, bbb.PartialScaleError)


def test_scale_root_is_independent_of_the_working_directory(tmp_path, monkeypatch):
    config = tmp_path / "c.yaml"
    config.write_text("outdir: some/relative/dir\nresolution: 4096\n")
    root = bbb.scale_root(str(config))
    assert os.path.isabs(root)
    assert root.endswith(os.path.join("some", "relative", "dir",
                                      "window_scales", "r4096"))


def test_check_null_only_rejects_a_scored_comparison():
    df = pd.DataFrame({"comparison": ["L0__random_insert__ctrl_vs_pert",
                                      "L0__ctcf_insert__ctrl_vs_pert"]})
    with pytest.raises(AssertionError, match="non-random_insert"):
        bbb.check_null_only(df, "bg")


def test_check_no_duplicates_rejects_a_repeated_window():
    row = {"comparison": "L0__random_insert__ctrl_vs_pert", "chrom": "chr1",
           "window_start": 0, "window_end": 102400}
    df = pd.DataFrame([row, row])
    with pytest.raises(AssertionError, match="duplicate"):
        bbb.check_no_duplicates(df, "bg")


def test_row_floor_reads_knn_k_and_reports_both_numbers(capsys):
    df = pd.DataFrame({
        "EC": [0.02] * 5, "IB": [0.01] * 5, "SP": [0.9] * 5,
        "MSE": [0.02] * 5, "SSIM": [0.98] * 5, "Spearman": [0.95] * 5,
        "tw_pvalue": [1e-6] * 5, "NCC": [0.99] * 5,
    })
    with pytest.raises(AssertionError, match="knn_k=10"):
        bbb.check_row_floor(df, 10, "bg")
    out = capsys.readouterr().out
    assert "5 rows" in out and "knn_k=10" in out


def test_row_floor_counts_only_finite_rows():
    df = pd.DataFrame({
        "EC": [0.02, np.nan, 0.02], "IB": [0.01] * 3, "SP": [0.9] * 3,
        "MSE": [0.02] * 3, "SSIM": [0.98] * 3, "Spearman": [0.95] * 3,
        "tw_pvalue": [1e-6] * 3, "NCC": [0.99] * 3,
    })
    n_rows, n_finite = bbb.check_row_floor(df, 2, "bg")
    assert (n_rows, n_finite) == (3, 2)


def test_row_floor_allow_short_permits_a_pilot_pool(capsys):
    df = pd.DataFrame({
        "EC": [0.02], "IB": [0.01], "SP": [0.9], "MSE": [0.02],
        "SSIM": [0.98], "Spearman": [0.95], "tw_pvalue": [1e-6], "NCC": [0.99],
    })
    bbb.check_row_floor(df, 100, "bg", allow_short=True)
    assert "not a scoring run" in capsys.readouterr().err


def test_knn_k_is_read_from_the_config_not_assumed():
    config = os.path.join(os.path.dirname(HERE), "config", "bench.yaml")
    if not os.path.isfile(config):
        pytest.skip("bench.yaml not generated")
    import yaml
    with open(config) as f:
        expected = int(yaml.safe_load(f)["knn_empirical_pvalue"]["knn_k"])
    assert bbb.load_knn_k(config) == expected


@have_bench20
def test_end_to_end_background_is_all_null_and_validated(tmp_path):
    """The acceptance test: the pipeline's own validator must accept the pool."""
    sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
    from scripts.validate_knn_background import validate_background

    # Pairs derived from THIS test's index, never the committed file: that one
    # tracks whichever dataset was generated last, so pairing it with bench20's
    # index caught a genuine mismatch (pairs naming L00020, which bench20 does
    # not have) that said nothing about the code.
    pairs = _pairs_for(INDEX, str(tmp_path))
    rc = bbb.main(["--index", INDEX, "--pairs", pairs,
                   "--out-dir", str(tmp_path),
                   "--scales", "w25", "--allow-short"])
    assert rc == 0
    path = tmp_path / "background_w25.tsv"
    bg = pd.read_csv(path, sep="\t")
    assert set(bg["comparison"].astype(str)) and all(
        "random_insert" in c for c in bg["comparison"].astype(str))
    assert list(bg.columns) == bbb.BACKGROUND_COLUMNS
    audit = validate_background(
        path, {"resolution_bp": 4096, "window_bins": 25,
               "window_size_bp": 102400, "step_bins": 5,
               "step_size_bp": 20480}, knn_k=1)
    assert audit["valid_knn_rows"] == len(bg)
