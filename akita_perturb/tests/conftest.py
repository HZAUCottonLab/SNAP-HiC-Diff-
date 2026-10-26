"""Shared fixtures for the akita_perturb tests.

Loading the Akita checkpoint costs ~500 MB of resident memory and several
seconds. A handful of tests each need a real forward pass, so loading per test
means four or five model copies in one pytest process -- enough to get the
whole session SIGKILLed on the shared login node -- and it dominates runtime.
One session-scoped load, handed to every test that needs it, fixes both.
"""
import os

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
WEIGHTS = os.path.join(os.path.dirname(HERE), "weights", "model_best_v1.h5")
FASTA = os.path.join(os.path.dirname(HERE), "ref", "hg38.fa")
MOTIF = os.path.join(os.path.dirname(HERE), "ref", "ctcf_jaspar.meme")


@pytest.fixture(scope="session")
def akita_inputs():
    """(fa, model, motif) loaded once for the whole test session."""
    import sys

    sys.path.insert(0, os.path.join(os.path.dirname(HERE), "scripts"))
    sys.path.insert(0, os.path.join(os.path.dirname(HERE), "vendor", "basenji"))

    from perturb import read_motif
    from predict import Akita

    import pysam

    fa = pysam.FastaFile(FASTA)
    model = Akita(WEIGHTS, target="HFF")
    motif = read_motif(MOTIF)
    yield fa, model, motif
    fa.close()
