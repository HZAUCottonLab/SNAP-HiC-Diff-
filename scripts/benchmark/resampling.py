"""Block bootstrap shared by the evaluators."""
import numpy as np

from benchmark.contract import load_contract

BLOCK_BP = 5_000_000
SHORT_CHROMOSOME_BP = 20_000_000


def block_labels(chroms, positions, chrom_sizes, short_as_one=True):
    """5 Mb blocks; a chromosome shorter than 20 Mb is one block."""
    return np.array([
        f"{chrom}:0" if short_as_one and chrom_sizes[chrom] < SHORT_CHROMOSOME_BP
        else f"{chrom}:{int(position) // BLOCK_BP}"
        for chrom, position in zip(chroms, positions)
    ], dtype=object)


def bootstrap_ratio(numerator, denominator, blocks, iterations=None, seed=None):
    """Sum(numerator)/sum(denominator) with a percentile 95% interval over resampled blocks.

    Fewer than two blocks cannot be resampled: the interval is then missing, never zero-width.
    """
    settings = load_contract()["ata"]["bootstrap"]
    iterations = settings["iterations"] if iterations is None else iterations
    seed = settings["seed"] if seed is None else seed
    numerator, denominator = np.asarray(numerator, float), np.asarray(denominator, float)
    keep = np.isfinite(numerator) & np.isfinite(denominator)
    names, index = np.unique(np.asarray(blocks, dtype=str)[keep], return_inverse=True)
    result = {"value": np.nan, "ci_low": np.nan, "ci_high": np.nan, "n": int(keep.sum()), "n_blocks": len(names)}
    if not len(names):
        return result
    top = np.bincount(index, numerator[keep], len(names))
    bottom = np.bincount(index, denominator[keep], len(names))
    if bottom.sum() > 0:
        result["value"] = top.sum() / bottom.sum()
    if len(names) < 2:
        return result
    weights = np.random.default_rng(seed).multinomial(len(names), np.full(len(names), 1 / len(names)), iterations)
    totals = weights @ bottom
    draws = (weights @ top)[totals > 0] / totals[totals > 0]
    if len(draws):
        result["ci_low"], result["ci_high"] = np.percentile(draws, [2.5, 97.5])
    return result


def bootstrap_mean(values, blocks, iterations=None, seed=None):
    return bootstrap_ratio(values, np.ones(len(values)), blocks, iterations, seed)
