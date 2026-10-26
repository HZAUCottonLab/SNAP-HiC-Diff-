"""PWM-based CTCF scanning and deletion.

``delete_ctcf`` used to search for the exact 19 bp consensus with ``str.find``
and return ``(None, None)`` when it was absent -- which, measured on hg38 chr1,
was EVERY 1 Mb window. ``simulate_region`` then silently reused the control
map, so the class scored as an identity control pretending to be a
perturbation. These tests pin the replacement: a log-odds PWM scan finds real
sites, and the delete removes exactly the bases it reports.
"""
import numpy as np
import pytest

from akita_perturb.scripts.perturb import (
    MOTIF_REL_THRESHOLD,
    _dedupe_overlaps,
    _pwm_from_motif,
    delete_ctcf,
    read_meme,
    read_meme_pwm,
    read_motif,
    revcomp,
    scan_pwm_hits,
)

MEME = "akita_perturb/ref/ctcf_jaspar.meme"


@pytest.fixture(scope="module")
def pwm():
    return read_meme_pwm(MEME)


@pytest.fixture(scope="module")
def consensus():
    return read_meme(MEME)


def _plant(seq, site, offset):
    """Put ``site`` into ``seq`` at ``offset`` and return the new sequence."""
    return seq[:offset] + site + seq[offset + len(site):]


def _background(n, seed=0):
    rng = np.random.default_rng(seed)
    return "".join(rng.choice(list("ACGT"), size=n))


def _raw_probabilities(path=MEME):
    lines = open(path).read().splitlines()
    i = next(k for k, ln in enumerate(lines)
             if ln.startswith("letter-probability matrix"))
    rows = []
    for row in lines[i + 1:]:
        parts = row.split()
        if len(parts) != 4:
            break
        rows.append([float(x) for x in parts])
    return np.asarray(rows)


def test_pwm_is_log_odds_against_uniform_background(pwm):
    alphabet, log_odds = pwm
    assert alphabet == "ACGT"
    assert log_odds.shape == (19, 4)
    assert np.isfinite(log_odds).all()
    # The matrix IS log2(P/0.25) of the file's own frequencies (floored at
    # the documented 1e-3 pseudocount) -- not merely "some numbers", which a
    # tautology like allclose(log2(.25), log2(.25)) would also have accepted.
    raw = _raw_probabilities()
    assert np.allclose(log_odds, np.log2(np.maximum(raw, 1e-3) / 0.25))
    # Each column must favour at least one base over background, and no
    # column may be uniform (a zero-information column would mean the parser
    # silently dropped a row).
    assert (log_odds.max(axis=1) > 0).all(), "some column favours nothing"
    assert (log_odds.max(axis=1) - log_odds.min(axis=1) > 0).all()
    # Probabilities of each column sum to 1 in the source file.
    assert np.allclose(raw.sum(axis=1), 1.0, atol=2e-3)


def test_consensus_unchanged_by_the_pwm_sibling(consensus):
    """read_meme must keep its old contract; the PWM loader is a sibling."""
    assert isinstance(consensus, str) and len(consensus) == 19
    assert set(consensus) <= set("ACGT")


def test_scan_finds_a_planted_perfect_site(pwm, consensus):
    offset = 50_000
    seq = _plant(_background(100_000), consensus, offset)
    hits = scan_pwm_hits(seq, pwm, min_distance=0)
    starts = [h["start"] for h in hits]
    assert offset in starts, f"planted site at {offset} missed: {starts[:10]}"
    planted = next(h for h in hits if h["start"] == offset)
    assert planted["strand"] == "+"
    # The consensus is near-palindromic, so a second, equally strong site can
    # appear one motif-width upstream on the reverse strand. What must hold is
    # that nothing scores better than the perfect site.
    assert planted["score"] == max(h["score"] for h in hits)


def test_scan_finds_a_planted_reverse_complement(pwm, consensus):
    offset = 30_000
    seq = _plant(_background(100_000), revcomp(consensus), offset)
    hits = scan_pwm_hits(seq, pwm, min_distance=0)
    assert any(h["start"] == offset and h["strand"] == "-" for h in hits), \
        [h for h in hits if abs(h["start"] - offset) < 5]


def test_scan_on_random_dna_returns_few_nothing_near_the_threshold(pwm):
    """The threshold has to be selective, or every window has "sites"."""
    hits = scan_pwm_hits(_background(1_000_000, seed=3), pwm)
    assert len(hits) < 2000, f"{len(hits)} hits in random DNA is not selective"


def test_delete_removes_exactly_the_bases_it_reports(consensus):
    offset = 60_000
    seq = _plant(_background(120_000), consensus, offset)
    mutated, edit = delete_ctcf(seq, read_motif(MEME), pos=len(seq) // 2)
    assert edit is not None, "a planted site must be found by the PWM scan"
    assert edit["type"] == "ctcf_delete"
    i, ln = edit["pos"], edit["len"]
    assert ln == len(consensus)
    assert mutated == seq[:i] + "N" * ln + seq[i + ln:]
    assert len(mutated) == len(seq)
    # The planted site is the strongest by construction, so the delete must
    # remove EXACTLY it -- an assertion that allowed +/-1 or +/-4 could not
    # tell the planted site from a shifted near-palindromic copy.
    assert i == offset, (i, offset)
    assert edit["strand"] == "+"


def test_delete_returns_none_when_no_site_qualifies():
    """No hit in range -> (None, None); the caller decides to skip, not to fake."""
    seq = "A" * 200_000
    mutated, edit = delete_ctcf(seq, read_motif(MEME), pos=len(seq) // 2)
    assert mutated is None and edit is None


def test_delete_reports_hits_per_window(consensus):
    """The scan reports how many sites it saw, so the count is auditable."""
    seq = _plant(_background(100_000), consensus, 40_000)
    seq = _plant(seq, consensus, 70_000)
    hits = scan_pwm_hits(seq, read_meme_pwm(MEME), min_distance=0)
    assert len(hits) >= 2
    assert hits[0]["score"] >= MOTIF_REL_THRESHOLD * max(h["score"] for h in hits)


def test_motif_string_is_usable_as_a_plain_string(consensus):
    """read_motif keeps string behaviour so insert_ctcf is untouched."""
    m = read_motif(MEME)
    assert isinstance(m, str)
    assert m == consensus
    assert _pwm_from_motif(m)[1].shape == (19, 4)
    with pytest.raises(TypeError):
        _pwm_from_motif("ACGT" * 5)  # a bare consensus carries no frequencies


def test_overlapping_matches_are_deduped_to_one_site():
    """M5: one physical site can light up both strands and a shifted copy.

    Counting raw matches would report several boundaries where the sequence
    has one, so ``n_hits`` counts deduped sites. The dedupe keeps the
    strongest member of each overlapping cluster.
    """
    W = 19
    hits = [
        {"start": 100, "end": 100 + W, "strand": "+", "score": 22.0},
        {"start": 102, "end": 102 + W, "strand": "-", "score": 21.0},  # overlaps
        {"start": 108, "end": 108 + W, "strand": "+", "score": 20.0},  # overlaps
        {"start": 500, "end": 500 + W, "strand": "+", "score": 19.0},  # separate
    ]
    kept = _dedupe_overlaps(hits, W)
    assert [h["start"] for h in kept] == [100, 500]
    assert kept[0]["score"] == 22.0, "the strongest member must survive"


def test_n_hits_counts_deduped_sites_on_real_sequence(consensus):
    """The edit's n_hits is the deduped site count, not the raw match count."""
    offset = 40_000
    seq = _plant(_background(120_000), consensus, offset)
    pwm = read_meme_pwm(MEME)
    _mutated, edit = delete_ctcf(seq, read_motif(MEME), pos=len(seq) // 2)
    assert edit is not None
    raw = scan_pwm_hits(seq, pwm, min_distance=100_000, centre=len(seq) // 2)
    raw = [h for h in raw
           if abs((h["start"] + h["end"]) // 2 - len(seq) // 2) <= 100_000]
    deduped = _dedupe_overlaps(raw, 19)
    assert edit["n_hits"] == len(deduped)
    assert len(deduped) <= len(raw)
