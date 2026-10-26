"""Locus selection and batch simulation for the Akita perturbation benchmark.

The benchmark needs 300 regions on chr1 that together cover the chromosome
without a gap. 300 x 1,048,576 bp is 314.6 Mb against 249 Mb of chr1, so the
regions CANNOT tile contiguously: any layout that keeps them all in-bounds
makes neighbours overlap. What must hold is coverage (no positive gap), not
exact tiling.

The second property under test is the one the receiving pipeline depends on:
every ``cool_uri`` batch_simulate hands back must hold integer counts, not the
log2(O/E) Akita predicts. The pipeline has no Akita branch.
"""
import cooler
import numpy as np
import pytest

from akita_perturb.scripts.select_loci import CHR1_LEN, select_loci

EXPECTED_SPACING = 822_434
EXPECTED_OVERLAP = 226_142


def test_loci_cover_chr1_without_overrun():
    df = select_loci(n=300)
    assert len(df) == 300
    assert df["start"].is_monotonic_increasing
    assert df["end"].max() <= CHR1_LEN


def test_consecutive_loci_are_contiguous_or_overlapping():
    # 300 loci of 1,048,576 bp cannot tile 249 Mb without overlapping:
    # spacing is 822,434 bp, so neighbours overlap by 226,142 bp.
    # What must hold is NO GAP -- every base of chr1 is covered at least once.
    df = select_loci(n=300)
    gaps = df["start"].iloc[1:].to_numpy() - df["end"].iloc[:-1].to_numpy()
    assert (gaps <= 0).all(), "a positive gap leaves chr1 uncovered"


def test_no_locus_overruns_chr1():
    df = select_loci(n=300)
    assert (df["end"] <= CHR1_LEN).all()


def test_geometry_constants_match_the_plan():
    """The plan quotes 822,434 bp spacing and 226,142 bp overlap verbatim."""
    df = select_loci(n=300)
    assert set(df["spacing"].unique()) == {EXPECTED_SPACING}
    overlap = df["end"].iloc[:-1].to_numpy() - df["start"].iloc[1:].to_numpy()
    assert set(overlap.tolist()) == {EXPECTED_OVERLAP}
    assert df["start"].iloc[0] == 2_000_000


def test_columns_and_locus_ids():
    df = select_loci(n=3)
    assert list(df.columns) == ["locus_id", "chrom", "start", "end", "spacing"]
    assert list(df["locus_id"]) == ["L00000", "L00001", "L00002"]
    assert set(df["chrom"]) == {"chr1"}
    assert (df["end"] - df["start"] == 1_048_576).all()


def test_single_locus_does_not_divide_by_zero():
    df = select_loci(n=1)
    assert len(df) == 1
    assert df["spacing"].iloc[0] == 0


@pytest.mark.parametrize("bad", [0, -1])
def test_n_must_be_positive(bad):
    with pytest.raises(ValueError):
        select_loci(n=bad)


def test_undersized_window_predicts_is_448_square(akita_inputs):
    """FIX 3: a deletion shortens the sequence by construction, and
    predict_window used to raise on undersize input, breaking every *_delete
    class end to end. It must pad and return the normal 448x448 map."""
    from akita_perturb.scripts.predict import CORP, SEQ_LEN

    _fa, model, _motif = akita_inputs
    short = "ACGT" * (SEQ_LEN // 4 - 25)  # 1,048,476 bp: 100 bp short
    assert len(short) == SEQ_LEN - 100
    mat = model.predict_window(short)
    assert mat.shape == (CORP, CORP)


def test_n_frac_propagates_to_the_index(tmp_path, akita_inputs):
    """FIX 2: loci inside the centromere are degenerate and Task 7 excludes
    them, so the fraction of N has to reach the index (and, via Task 3, the
    manifest) rather than being dropped here."""
    from akita_perturb.scripts.batch_simulate import batch_simulate

    _fa, model, motif = akita_inputs
    index = batch_simulate(select_loci(n=1), ["ctcf_insert"], str(tmp_path),
                           model=model, motif=motif)
    assert "n_frac" in index.columns
    assert (index["n_frac"] >= 0).all() and (index["n_frac"] <= 1).all()


def test_batch_output_is_counts_not_log_ratio(tmp_path, akita_inputs):
    # A log2(O/E) map has negative pixels by definition; integer counts never do.
    from akita_perturb.scripts.batch_simulate import batch_simulate

    _fa, model, motif = akita_inputs
    index = batch_simulate(select_loci(n=1), ["ctcf_insert"], str(tmp_path),
                           model=model, motif=motif)
    assert len(index) == 2  # ctrl + pert
    assert set(index["arm"]) == {"ctrl", "pert"}
    for cool in index["cool_uri"]:
        px = cooler.Cooler(cool).pixels()[:]["count"]
        assert px.dtype.kind in "iu", f"{cool} holds {px.dtype}, not integer counts"
        assert (px >= 0).all()


def test_all_N_window_reports_n_frac_one():
    """A synthetic gap window must be unambiguously flagged for exclusion."""
    import os
    import tempfile

    import pysam

    from akita_perturb.scripts.batch_simulate import n_fraction

    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "gap.fa")
        with open(path, "w") as f:
            f.write(">chr1\n" + "N" * 20_000 + "\n")
        pysam.faidx(path)
        fa = pysam.FastaFile(path)
        assert n_fraction(fa, "chr1", 0, 20_000) == 1.0
        fa.close()


def test_ctcf_delete_is_no_longer_an_identity_copy(tmp_path, akita_inputs):
    """FIX 1: with a PWM scan the class has to actually change the map.

    Before, the exact-consensus search found nothing on real chr1 and
    simulate_region silently reused the control, so the perturbed arm was
    bit-identical to its control -- a scored class reporting perfect
    specificity and zero sensitivity by construction.
    """
    from akita_perturb.scripts.batch_simulate import batch_simulate

    _fa, model, motif = akita_inputs
    index = batch_simulate(select_loci(n=1), ["ctcf_delete"], str(tmp_path),
                           model=model, motif=motif)
    pair = index[index["locus_id"] == "L00000"]
    assert len(pair) == 2, "L00000 has a CTCF site; it must not be skipped"
    ctrl = cooler.Cooler(pair[pair["arm"] == "ctrl"]["cool_uri"].iloc[0])
    pert = cooler.Cooler(pair[pair["arm"] == "pert"]["cool_uri"].iloc[0])
    a = ctrl.matrix(balance=False)[:]
    b = pert.matrix(balance=False)[:]
    assert not np.array_equal(a, b), "ctcf_delete left the map unchanged"
    assert (b != a).sum() > a.size // 100, "change is too small to be an edit"


def test_class_that_cannot_apply_is_skipped_not_duplicated(tmp_path, capsys,
                                                           monkeypatch,
                                                           akita_inputs):
    """A skipped class writes no pair; it must not fall back to a control copy."""
    import akita_perturb.scripts.simulate as simulate_mod
    from akita_perturb.scripts.batch_simulate import batch_simulate

    _fa, model, motif = akita_inputs
    # simulate.py imported delete_ctcf by name, so patch the dispatch table it
    # actually calls.
    monkeypatch.setitem(simulate_mod.PERTURBATIONS, "ctcf_delete",
                        lambda *a, **k: (None, None))
    index = batch_simulate(select_loci(n=1), ["ctcf_delete"], str(tmp_path),
                           model=model, motif=motif)
    assert len(index) == 0, "a skipped class must not yield a pair"
    out = capsys.readouterr().out
    assert "0/1 loci applied, 1 skipped" in out, out
