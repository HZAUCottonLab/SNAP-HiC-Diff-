#!/usr/bin/env python3
"""Sequence perturbations that mimic TAD rearrangements.

Each function takes a 1 Mb DNA string and returns ``(mutated, edit)`` where
``edit`` is a dict describing what changed and where (tile-relative bp).
All edits are deliberately small relative to 1 Mb so that a single window
captures both the perturbation and its downstream effect.
"""
import numpy as np


def read_meme(path):
    """Read the first motif from a MEME-format file and build a consensus string."""
    lines = open(path).read().splitlines()
    alphabet, counts = None, []
    in_core = False
    for i, ln in enumerate(lines):
        if ln.startswith("ALPHABET"):
            alphabet = ln.split("=")[1].strip()
        if ln.strip() == "MOTIF MA0139.1 CTCF":
            in_core = True
            continue
        if in_core and ln.startswith("letter-probability matrix"):
            for row in lines[i + 1:]:
                parts = row.split()
                if len(parts) != 4:
                    break
                try:
                    counts.append([float(x) for x in parts])
                except ValueError:
                    break
            break
    if not counts:
        raise ValueError(f"could not parse motif from {path}")
    mat = np.array(counts)
    idx = mat.argmax(axis=1)
    return "".join(alphabet[i] for i in idx)


def revcomp(seq):
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def read_meme_pwm(path):
    """Read the first motif from a MEME file as a log-odds PWM.

    Returns ``(alphabet, log_odds)`` where ``log_odds[k, b]`` is
    ``log2(P(b | k) / 0.25)``: the columns come from the file's
    letter-probability matrix and the background is the uniform 0.25 that the
    file itself declares. A base at background frequency therefore contributes
    exactly 0, and a column contributes at most log2(0.99/0.25) = +1.99 bits.

    Zero probabilities get a 1e-3 pseudocount. They are real (the JASPAR matrix
    has several) and without a floor one forbidden base would send the score to
    -infinity and make the threshold meaningless.

    Kept separate from :func:`read_meme`, which returns only the consensus
    string used for insertion; callers that need to SCAN sequence need the
    frequencies, not the argmax.
    """
    lines = open(path).read().splitlines()
    alphabet, freqs = None, []
    in_core = False
    for i, ln in enumerate(lines):
        if ln.startswith("ALPHABET"):
            alphabet = ln.split("=")[1].strip()
        if ln.strip().startswith("MOTIF"):
            in_core = True
            continue
        if in_core and ln.startswith("letter-probability matrix"):
            for row in lines[i + 1:]:
                parts = row.split()
                if len(parts) != 4:
                    break
                try:
                    freqs.append([float(x) for x in parts])
                except ValueError:
                    break
            break
    if not freqs:
        raise ValueError(f"could not parse motif from {path}")
    if alphabet is None:
        raise ValueError(f"no ALPHABET line in {path}")
    probs = np.asarray(freqs, dtype=np.float64)
    probs = np.maximum(probs, 1e-3)
    return alphabet, np.log2(probs / 0.25)


class Motif(str):
    """The consensus string plus the PWM it was derived from.

    ``insert_ctcf`` wants a string to splice in; ``delete_ctcf`` wants
    frequencies to scan with. Subclassing ``str`` means existing callers that
    expect a plain consensus keep working unchanged, while the scan gets what
    it needs from the same object.
    """

    def __new__(cls, consensus, pwm):
        obj = super().__new__(cls, consensus)
        obj.pwm = pwm
        return obj


def read_motif(path):
    """Read a MEME motif as a :class:`Motif` (consensus text + PWM)."""
    alphabet, log_odds = read_meme_pwm(path)
    consensus = read_meme(path)
    return Motif(consensus, (alphabet, log_odds))


# A hit must score at least 80 % of the BEST SCORE IN THIS WINDOW. The paper's
# CTCF analysis uses exactly this relative cut (it is robust to the absolute
# scale of a PWM), and it is what keeps the rule meaningful when a window's
# sequence differs from the motif's training background.
MOTIF_REL_THRESHOLD = 0.8

# ...but relative alone is degenerate on a window with no sequence: the peak is
# 0, so every position "matches 80 % of the peak" and an all-N gap would report
# a site. The relative cut also stops being selective when the window peak is
# itself noise -- a window peaking at 21.6 sets a cut of 17.3, and random DNA
# puts positions above 17.5 per 1 Mb. So there is an absolute floor too.
#
# This floor is a TRADE, not a clean separation. The real and random score
# distributions overlap and no threshold removes the overlap:
#
#   random 1 Mb windows : ~17.0-24.0, median ~19, max 23.95 (seed 505)
#   real chr1 loci      : p10 22.13, p25 22.47, p50 22.59, p75 23.25,
#                         p90 23.35, max ~23.4
#
# Two consequences, both accepted rather than argued away:
#
# * Roughly 4 % of random windows can still emit a spurious site. A
#   ctcf_delete drawn there is a NEAR-NULL perturbation -- it edits a
#   sequence that happened to score, not a bound CTCF site. Measured against
#   its own control such a pair lands in the 0.85-0.90 delta band: it looks
#   like a weak/no-op perturbation, not a false detection, and Task 7 can
#   exclude it on the delta gate.
# * Raising the floor to clear the random maximum would empty the class. Of
#   40 real chr1 loci only 7 (17.5 %) carry any site at all, and the floor
#   costs them sharply: 21.5 -> 7/40 loci keep a site, 23.0 -> 3/40,
#   24.0 -> 0/40. A floor at 24.0 deletes nothing anywhere and the class
#   stops existing.
#
# 21.5 is the largest floor measured that leaves the class populated. It keeps
# the strongest site within each 100 kb band, so where a locus does qualify the
# edit still removes a real site.
MOTIF_MIN_SCORE = 21.5

# Delete only a site this close to the requested position. Further out the edit
# leaves the 1 Mb region the model scores and the pair stops measuring "a
# boundary was removed here".
MOTIF_SEARCH_BP = 100_000

_BASE_IDX = np.full(256, -1, dtype=np.int16)
for _i, _b in enumerate("ACGT"):
    _BASE_IDX[ord(_b)] = _i
    _BASE_IDX[ord(_b.lower())] = _i


def scan_pwm_hits(seq, pwm, min_distance=None, rel_threshold=None, centre=None):
    """Score every position of ``seq`` on both strands against a log-odds PWM.

    ``pwm`` is ``(alphabet, log_odds)`` as returned by :func:`read_meme_pwm`;
    the alphabet must be ACGT (bisulfite or amino-acid MEME files are not
    supported). Positions whose window contains a non-ACGT base score only 0
    from it, so ``N`` runs cannot beat the threshold.

    Returns a list of dicts ``{start, end, strand, score}`` sorted by start,
    where ``start``/``end`` are 0-based offsets in ``seq`` and strand is "+" or
    "-". ``min_distance`` restricts the scan to ``±min_distance`` around the
    sequence centre.

    ``centre`` moves that band: the edit site is not always the sequence
    centre (a 1 Mb region's edit window starts at ``-FLANK``, so its centre
    sits ``FLANK`` bases into the window). The peak that sets the relative
    cut is measured inside the band, so the cut stays "80 % of the best site
    the caller asked about" rather than of a site that is out of reach.
    """
    alphabet, log_odds = pwm
    if alphabet != "ACGT":
        raise ValueError(f"only ACGT motifs are supported, got {alphabet!r}")
    text = seq.upper()
    n = len(text)
    w = log_odds.shape[0]
    if n < w:
        return []
    rel = MOTIF_REL_THRESHOLD if rel_threshold is None else rel_threshold

    def _scores(dna):
        """Forward-strand score of the matrix at every offset of ``dna``."""
        idx = _BASE_IDX[np.frombuffer(dna.encode("ascii", "replace"),
                                      dtype=np.uint8)]
        valid = idx >= 0
        s = np.zeros(len(dna) - w + 1, dtype=np.float64)
        for k in range(w):
            col = np.where(valid[k:k + len(s)], idx[k:k + len(s)], -1)
            s += np.where(col >= 0, log_odds[k][np.maximum(col, 0)], 0.0)
        return s

    fwd = _scores(text)
    rev = _scores(text.encode("ascii", "replace").translate(_COMPLEMENT)[::-1]
                  .decode("ascii"))

    # A reverse-strand hit occupying ``[p, p + w)`` of the reversed text starts
    # at ``n - (p + w)`` on the forward strand, so the two index spaces run
    # opposite ways. Bands are therefore cut in FORWARD coordinates and
    # converted here; the earlier version compared a reversed index against a
    # forward bound and silently dropped every reverse hit.
    lo, hi = 0, n - w + 1
    # ``min_distance`` is a radius around the centre in bp. 0 means "no
    # restriction", not "only the 19 bp at the centre": callers use 0 to ask
    # for a whole-window scan.
    if min_distance:
        mid = n // 2 if centre is None else int(centre)
        lo = max(0, mid - int(min_distance) - w + 1)
        hi = min(n - w + 1, mid + int(min_distance) + 1)
    if hi <= lo:
        return []

    rev_lo, rev_hi = max(0, n - w + 1 - hi), n - w + 1 - lo
    peak = max(float(fwd[lo:hi].max(initial=0)),
               float(rev[rev_lo:rev_hi].max(initial=0)))
    if peak <= 0:
        return []
    cut = max(rel * peak, MOTIF_MIN_SCORE)

    # One entry per forward start; both strands can light up the same window,
    # in which case the stronger orientation wins.
    best = {}
    for p in np.flatnonzero(fwd[lo:hi] >= cut):
        start = lo + int(p)
        best[start] = {"start": start, "end": start + w, "strand": "+",
                       "score": float(fwd[start])}
    for p in np.flatnonzero(rev[rev_lo:rev_hi] >= cut):
        rp = rev_lo + int(p)
        start = n - (rp + w)
        score = float(rev[rp])
        cand = {"start": start, "end": start + w, "strand": "-",
                "score": score}
        if start not in best or score > best[start]["score"]:
            best[start] = cand
    return [best[s] for s in sorted(best)]


_COMPLEMENT = bytes.maketrans(b"ACGTNacgtn", b"TGCANtgcan")


def _pwm_from_motif(motif):
    """Get ``(alphabet, log_odds)`` out of whatever motif object a caller has.

    Accepts a :class:`Motif`, a ``(alphabet, log_odds)`` tuple, or nothing at
    all (in which case the packaged JASPAR CTCF matrix is loaded). A bare
    consensus string is rejected: it carries no base frequencies, and scanning
    with an argmax-only substitute would be a different, undocumented motif.
    """
    if motif is None:
        import os
        here = os.path.dirname(os.path.abspath(__file__))
        return read_meme_pwm(os.path.join(here, "..", "ref",
                                          "ctcf_jaspar.meme"))
    if isinstance(motif, Motif):
        return motif.pwm
    if (isinstance(motif, tuple) and len(motif) == 2
            and isinstance(motif[0], str)):
        return motif
    raise TypeError(
        "delete_ctcf needs base frequencies, not a consensus string; "
        "load the motif with perturb.read_motif(path) (or pass "
        "read_meme_pwm(path)) and use read_meme() only for insertion"
    )


def _pick_site(rng, length, pos=None):
    return length // 2 if pos is None else int(pos)


def insert_ctcf(seq, motif, pos=None, rng=None):
    """Insert a CTCF motif at a chosen position to test the model response."""
    rng = rng or np.random.default_rng(0)
    site = _pick_site(rng, len(seq), pos)
    m = motif if rng.random() < 0.5 else revcomp(motif)
    return seq[:site] + m + seq[site:], {
        "type": "ctcf_insert", "pos": site, "len": len(m), "seq": m}


def _dedupe_overlaps(hits, width, min_overlap=None):
    """Drop hits that overlap a stronger one, strongest first.

    The same physical site can be reported more than once: both strands can
    light up one motif, and a near-palindromic matrix scores a shifted copy of
    a site almost as well. For counting and for choosing "the" site, those are
    one event. Hits are considered strongest first, so the survivor is always
    the best-scoring member of its cluster.
    """
    if min_overlap is None:
        min_overlap = max(1, width // 2)
    kept = []
    for h in sorted(hits, key=lambda x: -x["score"]):
        if all(min(h["end"], k["end"]) - max(h["start"], k["start"]) < min_overlap
               for k in kept):
            kept.append(h)
    return sorted(kept, key=lambda x: x["start"])


def delete_ctcf(seq, motif, pos=None, rng=None, search_bp=MOTIF_SEARCH_BP):
    """Mask the strongest CTCF PWM match within ``search_bp`` of ``pos``.

    The previous implementation searched for the exact 19 bp consensus with
    ``str.find`` and returned ``(None, None)`` when it was absent. On hg38 that
    was every 1 Mb window -- a real transcription-factor site almost never
    matches the consensus verbatim, so the class silently degenerated into an
    identity control while still being scored as a perturbation.

    Hits come from :func:`scan_pwm_hits`: both strands, log-odds PWM, and a cut
    at ``MOTIF_REL_THRESHOLD`` of the best score in this window. A hit's bases
    are replaced with an equal-length run of ``N``. This is motif ablation,
    preserving sequence length and coordinates; it is not physical excision.
    PWM matches do not establish experimental CTCF occupancy or boundaries.
    The historical machine key remains ``ctcf_delete``. ``delete_random``
    instead excises 100 bp and the predictor pads to its fixed input length.

    Returns ``(None, None)`` when no site qualifies. That is a SKIP, not a
    silent no-op: the caller must drop this locus from this class rather than
    emit a pair whose two arms are the same matrix.

    ``n_hits`` in the returned edit is the number of DISTINCT sites within
    ``search_bp``: hits from the two strands, or a shifted copy of one site,
    are merged by :func:`_dedupe_overlaps` before both counting and choosing.
    It is therefore a site count, not a raw per-offset match count.
    """
    pwm = _pwm_from_motif(motif)
    site = _pick_site(rng, len(seq), pos) if pos is not None else len(seq) // 2
    w = pwm[1].shape[0]

    hits = scan_pwm_hits(seq, pwm, min_distance=search_bp, centre=site)
    hits = [h for h in hits if abs((h["start"] + h["end"]) // 2 - site)
            <= search_bp]
    hits = _dedupe_overlaps(hits, w)
    if not hits:
        return None, None
    # Nearest wins; among equally near sites the stronger one is the boundary
    # the benchmark means to remove.
    best = min(hits, key=lambda h: (abs((h["start"] + h["end"]) // 2 - site),
                                    -h["score"]))
    i = best["start"]
    return seq[:i] + "N" * w + seq[i + w:], {
        "type": "ctcf_delete", "pos": i, "len": w,
        "strand": best["strand"], "score": best["score"],
        "n_hits": len(hits)}


def _jittered_site(rng, length, pos, unit=1024):
    """Pick a site near ``pos`` so the edit stays where the caller asked.

    A uniform draw over the whole 1 Mb would put most edits outside the region
    being scored, which makes the control measure something other than "a small
    edit at this locus".
    """
    base = _pick_site(rng, length, pos)
    if pos is None:
        return base
    jitter = int(rng.integers(-unit, unit + 1))
    return int(np.clip(base + jitter, 0, length - 1))


def delete_random(seq, rng=None, size=100, pos=None):
    """Delete a random fragment near ``pos`` -- canonical small-effect control."""
    rng = rng or np.random.default_rng(0)
    site = _jittered_site(rng, len(seq) - size, pos)
    return seq[:site] + seq[site + size:], {
        "type": "random_delete", "pos": int(site), "len": size}


def insert_random(seq, rng=None, size=100, pos=None):
    """Insert a random fragment near ``pos`` -- the paper's near-null control."""
    rng = rng or np.random.default_rng(0)
    site = _jittered_site(rng, len(seq), pos)
    frag = "".join(rng.choice(list("ACGT"), size=size))
    return seq[:site] + frag + seq[site:], {
        "type": "random_insert", "pos": int(site), "len": size}


def shuffle(seq, block=1000, rng=None):
    """Block-shuffle the sequence -- destroys motifs, near-null control."""
    rng = rng or np.random.default_rng(0)
    out = list(seq)
    starts = list(range(0, len(seq) - block, block))
    order = rng.permutation(len(starts))
    for dst, src in zip(starts, order):
        out[dst:dst + block] = seq[starts[src]:starts[src] + block]
    return "".join(out), {"type": "shuffle", "pos": 0, "len": len(seq)}


def identity(seq, rng=None):
    """Null control: no change at all. Measures the tool's own false-positive rate."""
    return seq, {"type": "identity", "pos": 0, "len": 0}
