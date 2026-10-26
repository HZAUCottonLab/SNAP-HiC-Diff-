#!/usr/bin/env python3
"""Akita inference: 1 Mb sequence window -> 448x448 log2(O/E) map.

Design notes
------------
* The 2019 checkpoint's head is
  ``Cropping2D(32) -> UpperTriu(diagonal_offset=2) -> Dense(5)``.
  Output length is therefore ``triu(448, 2) = 99681`` and the vector must be
  re-inflated into 448x448 before any downstream use.
* Model output is **log2(O/E)** per target, already distance-normalised. It is
  NOT a count matrix, which is why the receiving pipeline must skip ICE.
* Coarsening 2048 -> 4096 bp uses the MEAN over each 2x2 block. Summing log
  ratios would multiply the field by four.
"""
import os
import sys

os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "vendor", "basenji"))
sys.path.insert(0, os.path.dirname(__file__))

import numpy as np
import tensorflow as tf

import akita_compat
from reconstruct import from_triu

BIN = 2048
SEQ_LEN = 1_048_576          # 512 bins at 2048 bp
CORP = 448                   # after Cropping2D(32)
FLANK = 32 * BIN             # 65536 bp cropped from each side
TARGETS = ["HFF", "H1hESC", "GM12878", "IMR90", "HCT116"]

_BASES = np.zeros(256, dtype=np.int8)
for i, b in enumerate("ACGT"):
    _BASES[ord(b)] = i
for i, b in enumerate("acgt"):
    _BASES[ord(b)] = i


def one_hot(seq):
    arr = np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)
    idx = _BASES[arr]
    oh = np.zeros((1, len(arr), 4), dtype=np.float32)
    ok = np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8) != ord("N")
    rows = np.arange(len(arr))[ok & (idx >= 0)]
    oh[0, rows, idx[rows]] = 1.0
    return oh


class Akita:
    def __init__(self, weights, target="HFF", threads=None):
        if target not in TARGETS:
            raise ValueError(f"target must be one of {TARGETS}")
        self.target = target
        self.tidx = TARGETS.index(target)
        if threads:
            tf.config.threading.set_intra_op_parallelism_threads(threads)
        self.model = tf.keras.models.load_model(
            weights, custom_objects=akita_compat.custom_objects(), compile=False)

    def predict_window(self, seq_1mb):
        """Return 448x448 log2(O/E) for one 1 Mb window.

        Akita's input length is fixed, so a perturbed sequence is brought back
        to ``SEQ_LEN`` SYMMETRICALLY AROUND ITS CENTRE. The edit site sits at
        the window centre by construction, so keeping the centre fixed keeps the
        edit in place and moves each flank by at most ``|len - SEQ_LEN| / 2`` bp
        -- far below one 2048 bp fine bin, so no bin sees a different base.

        Both directions matter. An insertion makes the sequence longer and the
        excess is cropped. A DELETION makes it shorter, and that case used to
        raise ``ValueError`` outright, which broke every ``*_delete`` window
        end to end. A short window is padded with ``N`` at the centre instead:
        N is the one-hot "unknown" input the chromosome edges already use, and
        it only ever substitutes for bases the caller removed.
        """
        excess = len(seq_1mb) - SEQ_LEN
        if excess > 0:
            left = excess // 2
            seq_1mb = seq_1mb[left:left + SEQ_LEN]
        elif excess < 0:
            left = (-excess) // 2
            right = -excess - left
            seq_1mb = "N" * left + seq_1mb + "N" * right
        if len(seq_1mb) != SEQ_LEN:
            raise ValueError(f"expected {SEQ_LEN} bp, got {len(seq_1mb)}")
        oh = one_hot(seq_1mb)
        y = self.model(oh, training=False)
        y = y.numpy() if hasattr(y, "numpy") else np.asarray(y)
        vec = y[0, :, self.tidx]
        return from_triu(vec, CORP, 2)


def coarsen_2x2(mat):
    """2048 bp -> 4096 bp by block mean. Input must be a log-ratio field."""
    n = mat.shape[0] // 2 * 2
    m = mat[:n, :n]
    return (m[0::2, 0::2] + m[0::2, 1::2] + m[1::2, 0::2] + m[1::2, 1::2]) / 4.0
