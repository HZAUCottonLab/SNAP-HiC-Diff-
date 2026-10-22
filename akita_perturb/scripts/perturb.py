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


def _pick_site(rng, length, pos=None):
    return length // 2 if pos is None else int(pos)


def insert_ctcf(seq, motif, pos=None, rng=None):
    """Insert a CTCF motif at a chosen position -- creates a new boundary."""
    rng = rng or np.random.default_rng(0)
    site = _pick_site(rng, len(seq), pos)
    m = motif if rng.random() < 0.5 else revcomp(motif)
    return seq[:site] + m + seq[site:], {
        "type": "ctcf_insert", "pos": site, "len": len(m), "seq": m}


def delete_ctcf(seq, motif, pos=None, rng=None, min_hit=12):
    """Delete the CTCF motif instance nearest ``pos`` (either orientation)."""
    rng = rng or np.random.default_rng(0)
    site = _pick_site(rng, len(seq), pos)
    best, best_d = None, None
    for m in (motif, revcomp(motif)):
        i = seq.find(m)
        while i != -1:
            d = abs(i - site)
            if best_d is None or d < best_d:
                best, best_d = (i, len(m)), d
            i = seq.find(m, i + 1)
    if best is None:
        return None, None
    i, ln = best
    return seq[:i] + "N" * ln + seq[i + ln:], {
        "type": "ctcf_delete", "pos": i, "len": ln}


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
