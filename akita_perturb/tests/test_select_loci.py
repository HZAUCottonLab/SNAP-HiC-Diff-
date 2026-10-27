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


def test_single_site_edit_reaches_every_bin(tmp_path, akita_inputs,
                                            monkeypatch):
    """The edit must reach the whole region, not just one window's valid span.

    Two windows cover a 1 Mb region at -FLANK and +FLANK, and BOTH fetches
    contain the centre, but only the first window's VALID span does. Editing
    just that one left the region's last 131,072 bp carrying no local
    perturbation -- the second window's exclusive tail came back as the
    control, so the pair differed there only by the counts conversion's global
    rescale. A sequence-sensitive fake model makes that visible: if every
    window that can hold the site is edited, every stitched bin must differ.
    """
    from akita_perturb.scripts import simulate as simulate_mod

    fa, _real, motif = akita_inputs

    import hashlib

    def fake_predict(seq):
        # Every bin depends on the whole window's sequence, so an edit
        # anywhere changes every bin of that window. The digest is injective
        # (with overwhelming probability) and the per-bin ramp keeps the
        # coarsened mean different for different bases; a mod-k fake would
        # collide 1/k of the time and hide a real difference.
        # 448x448 pseudo-random values seeded by the sequence. Coarsened
        # means of four independent draws agree with probability ~2**-24 per
        # bin, so an unchanged bin means an unedited window, not a collision.
        seed = int.from_bytes(hashlib.sha256(seq.encode()).digest()[:4], "big")
        return np.random.default_rng(seed).random(
            (448, 448), dtype=np.float32)

    monkeypatch.setattr(
        simulate_mod, "dispatch_table",
        lambda: {"ctcf_delete": lambda seq, m, pos=None, rng=None: (
            seq[:pos] + "N" * 19 + seq[pos + 19:],
            {"type": "ctcf_delete", "pos": pos, "len": 19, "n_hits": 1})})

    out = str(tmp_path / "pair")
    meta = simulate_mod.simulate_region(
        chrom="chr1", start=2_000_000, length=1_048_576, perturb="ctcf_delete",
        out=out, fasta=None, motif_path=None, weights=None, target="HFF",
        seed=0, pseudo_coord=True, perturb_bp=None,
        model=type("M", (), {"predict_window": staticmethod(fake_predict)})(),
        fa=fa, motif=motif)
    assert len(meta["edits"]) == 1, meta["edits"]
    a = cooler.Cooler(out + ".ctrl.cool").matrix(balance=False)[:]
    b = cooler.Cooler(out + ".pert.cool").matrix(balance=False)[:]
    assert not np.any(np.isnan(a)), "uncovered bins would hide a missing edit"
    # The stitcher accumulates SQUARE blocks, so rows 0-31 x cols 224-255 are
    # never touched by either window and stay 0 in both maps. Compare only
    # the bins the control actually covers, i.e. where a is non-zero or on
    # the diagonal (the diagonal is 0 for a square block too, but a deleted
    # 131 kb tail would show up as an uncovered column).
    covered = a != 0
    assert covered.any(), "the control covers nothing; the fixture is wrong"
    differ = a != b
    assert differ[covered].all(), (
        f"{int((~differ & covered).sum())} covered bins carry no local "
        f"perturbation"
    )
    # The point of the fix: the second window's exclusive tail (bins 224-255)
    # is covered by window 2 only, so it is exactly where editing one window
    # left the control untouched.
    # Diagonal bins are 0 by construction (a square block has no diagonal
    # entry), so they cannot differ; everything off-diagonal in the tail can.
    tail = differ[224:, 224:][~np.eye(32, dtype=bool)]
    assert tail.all(), (
        f"the second window's exclusive tail differs on only "
        f"{int(tail.sum())} of {tail.size} off-diagonal bins -- the edit did "
        f"not reach it"
    )


def test_supplied_model_is_not_replaced_by_a_real_one(tmp_path, akita_inputs,
                                                      monkeypatch):
    """I1: a supplied model must be the object used, even with no FASTA.

    The old ``if fa is None or model is None or motif is None`` loader threw
    the supplied objects away as soon as one was missing, so a test that
    passed a fake model but no ``fa`` silently paid 1.5 s of real Akita
    weights and got a real network back.
    """
    import akita_perturb.scripts.batch_simulate as batch_mod

    _fa, _real, motif = akita_inputs
    used = []

    class FakeModel:
        def __init__(self):
            self.calls = 0

        def predict_window(self, seq):
            self.calls += 1
            used.append(seq)
            return np.zeros((448, 448), dtype=np.float32)

    fake = FakeModel()
    real_akita = []

    def fail_load(*a, **k):
        real_akita.append(1)
        raise AssertionError("a supplied model must not be replaced")

    import akita_perturb.scripts.predict as predict_mod
    monkeypatch.setattr(predict_mod, "Akita", fail_load)

    index = batch_mod.batch_simulate(
        select_loci(n=1), ["ctcf_insert"], str(tmp_path),
        model=fake, motif=motif)  # no fa: it must open and close its own
    assert fake.calls > 0, "the supplied model was never called"
    assert not real_akita, "batch_simulate loaded a real Akita anyway"
    assert len(index) == 2


def test_real_model_tail_is_not_a_constant_rescale(tmp_path, akita_inputs):
    """I2 on the real model: the tail must not be a pure global rescale.

    The real network's response decays to exactly 0 about 700 kb from the
    edit, so the far tail is bit-identical whatever the wiring -- that part
    is physics, not a bug. What the wiring controls is the NEAR part of the
    tail in the second window (bins 128-192 of its coarse map, i.e. global
    bins 160-224): when only one window was edited those bins came back as
    the control, so the whole tail differed from it by a constant Sinkhorn
    rescale (std ~3e-5). The test therefore asserts the tail is NOT a
    constant and that a substantial part of it changed -- not that every bin
    did.
    """
    from akita_perturb.scripts.batch_simulate import batch_simulate

    fa, model, motif = akita_inputs
    index = batch_simulate(select_loci(n=1), ["ctcf_delete"], str(tmp_path),
                           fa=fa, model=model, motif=motif)
    pair = index[(index["locus_id"] == "L00000")
                 & (index["perturbation"] == "ctcf_delete")]
    assert len(pair) == 2
    a = cooler.Cooler(pair[pair["arm"] == "ctrl"]["cool_uri"].iloc[0]) \
        .matrix(balance=False)[:]
    b = cooler.Cooler(pair[pair["arm"] == "pert"]["cool_uri"].iloc[0]) \
        .matrix(balance=False)[:]
    # The second window's exclusive tail, off-diagonal (a square block has no
    # diagonal entries, so those bins are 0 in both maps).
    off = ~np.eye(32, dtype=bool)
    x = a[224:, 224:].astype(np.float64)
    y = b[224:, 224:].astype(np.float64)
    covered = off & (x > 0)
    assert covered.any(), "the tail is uncovered; the fixture is wrong"
    ratio = y[covered] / x[covered]
    assert ratio.std() > 1e-4, (
        f"the tail differs from the control by a constant factor only "
        f"(median {np.median(ratio):.6f}, std {ratio.std():.2e}); the edit "
        f"did not reach the second window"
    )
    # And the difference is substantial, not a handful of rounding-level
    # cells: editing both windows changes most of the covered tail.
    assert (x[covered] != y[covered]).mean() > 0.5, (
        f"only {float((x[covered] != y[covered]).mean()):.0%} of the tail "
        f"changed; the second window's edit did not take"
    )


def test_resume_reuses_a_complete_pair_without_touching_the_model(
        tmp_path, akita_inputs):
    """R26: a killed 300-locus run must not cost 5 h of CPU to repeat.

    The second call is handed a model that raises on ANY forward pass, so the
    only way it can return the same two samples is by reading them off disk.
    """
    from akita_perturb.scripts.batch_simulate import batch_simulate

    _fa, model, motif = akita_inputs
    first = batch_simulate(select_loci(n=1), ["ctcf_insert"], str(tmp_path),
                           model=model, motif=motif, verbose=False)
    assert len(first) == 2

    class ExplodingModel:
        def predict_window(self, seq):
            raise AssertionError("resume re-ran the model")

    second = batch_simulate(select_loci(n=1), ["ctcf_insert"], str(tmp_path),
                            model=ExplodingModel(), motif=motif, resume=True,
                            verbose=False)
    assert sorted(second["sample_id"]) == sorted(first["sample_id"])
    assert sorted(second["cool_uri"]) == sorted(first["cool_uri"])


def test_resume_recomputes_a_pair_missing_one_artifact(tmp_path, akita_inputs):
    """A half-written pair is not complete: resume must rebuild it."""
    import os

    from akita_perturb.scripts.batch_simulate import batch_simulate

    _fa, model, motif = akita_inputs
    first = batch_simulate(select_loci(n=1), ["ctcf_insert"], str(tmp_path),
                           model=model, motif=motif, verbose=False)
    victim = [p for p in first["cool_uri"] if p.endswith("__pert.cool")][0]
    os.remove(victim)

    class ExplodingModel:
        def predict_window(self, seq):
            raise AssertionError("resume re-ran the model")

    with pytest.raises(AssertionError, match="resume re-ran the model"):
        batch_simulate(select_loci(n=1), ["ctcf_insert"], str(tmp_path),
                       model=ExplodingModel(), motif=motif, resume=True,
                       verbose=False)
