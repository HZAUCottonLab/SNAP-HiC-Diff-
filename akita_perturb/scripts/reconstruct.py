"""Reconstruct a symmetric 2D contact map from an Akita upper-triangle vector."""
import numpy as np


def triu_indices(seq_len, diagonal_offset):
    return np.triu_indices(seq_len, diagonal_offset)


def from_triu(vec, seq_len=448, diagonal_offset=2):
    """Unroll -> symmetric square map.

    Akita's head order is Cropping2D -> UpperTriu(diagonal_offset=2) -> Dense,
    so the vector length must equal the upper-triangle count of the CROPPED map.
    """
    iu = triu_indices(seq_len, diagonal_offset)
    expected = len(iu[0])
    if vec.shape[0] != expected:
        raise ValueError(f"vector length {vec.shape[0]} != expected {expected} "
                         f"for seq_len={seq_len}, offset={diagonal_offset}")
    mat = np.zeros((seq_len, seq_len), dtype=vec.dtype)
    mat[iu] = vec
    return mat + mat.T - np.diag(np.diag(mat))


if __name__ == "__main__":
    for L in (448,):
        for off in (2,):
            n = len(np.triu_indices(L, off)[0])
            print(f"seq_len={L} offset={off} -> triu length={n}")
    print("observed model output length: 99681")
