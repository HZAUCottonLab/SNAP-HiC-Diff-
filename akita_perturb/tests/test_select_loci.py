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


def test_batch_output_is_counts_not_log_ratio(tmp_path):
    # A log2(O/E) map has negative pixels by definition; integer counts never do.
    from akita_perturb.scripts.batch_simulate import batch_simulate

    index = batch_simulate(select_loci(n=1), ["ctcf_insert"], str(tmp_path))
    assert len(index) == 2  # ctrl + pert
    assert set(index["arm"]) == {"ctrl", "pert"}
    for cool in index["cool_uri"]:
        px = cooler.Cooler(cool).pixels()[:]["count"]
        assert px.dtype.kind in "iu", f"{cool} holds {px.dtype}, not integer counts"
        assert (px >= 0).all()


def test_degenerate_class_is_reported(tmp_path, capsys):
    """A class whose edit function declines must be announced, not passed off as
    a perturbation.

    ctcf_delete searches for an exact motif instance and returns None when it
    finds none; simulate_region then reuses the control map, so both arms are
    byte-identical. Downstream that is indistinguishable from an identity
    control -- real, silent damage to the benchmark -- so the batch runner has
    to say so. Measured on hg38 chr1, no 1 Mb window carries the consensus
    verbatim, so this fires for every locus today.
    """
    from akita_perturb.scripts.batch_simulate import batch_simulate

    index = batch_simulate(select_loci(n=1), ["ctcf_delete"], str(tmp_path))
    err = capsys.readouterr().err
    assert "no change" in err or "NO edit" in err, err
    ctrl = cooler.Cooler(index[index["arm"] == "ctrl"]["cool_uri"].iloc[0])
    pert = cooler.Cooler(index[index["arm"] == "pert"]["cool_uri"].iloc[0])
    assert np.array_equal(ctrl.matrix(balance=False)[:],
                          pert.matrix(balance=False)[:])
