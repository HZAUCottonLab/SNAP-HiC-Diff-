import cooler
import numpy as np
import pytest

from benchmark import cis_depth
from synthetic_maps import write_cool

SIZES = {"chr1": 2_000_000, "chr2": 1_200_000}
BORDERS = {"chr1": [1_000_000], "chr2": [600_000]}


@pytest.fixture(scope="module")
def genome(tmp_path_factory):
    return write_cool(tmp_path_factory.mktemp("depth") / "g.cool", SIZES, BORDERS, seed=4, trans=20_000)


def pixels(uri):
    return cooler.Cooler(str(uri)).pixels()[:]


def test_probabilities_thin_only_the_deeper_sample():
    assert cis_depth.matching_probabilities(100, 105) == (1.0, 1.0)
    assert cis_depth.matching_probabilities(100, 400) == (1.0, 0.25)
    assert cis_depth.matching_probabilities(600, 400, target=300) == (0.5, 0.75)
    with pytest.raises(ValueError, match="ratio stays above"):
        cis_depth.matching_probabilities(100, 400, target=300)


def test_chunk_size_does_not_change_cis_pixels(genome):
    clr = cooler.Cooler(genome)
    whole, small = (np.concatenate([part[2] for part in cis_depth.iter_cis_pixels(clr, "chr1", size)])
                    for size in (10**7, 999))
    assert np.array_equal(whole, small)


def test_thinning_is_reproducible_and_independent_of_other_chromosomes(genome, tmp_path):
    runs = [cis_depth.downsample_cis(genome, tmp_path / f"{name}.cool", 0.4, seed, chroms)
            for name, seed, chroms in (("x", 5, None), ("y", 5, None), ("z", 6, None), ("one", 5, ["chr2"]))]
    x, y, z, one = map(pixels, runs)
    assert x.equals(y) and not x.equals(z)
    alone = cooler.Cooler(str(runs[0])).matrix(balance=False).fetch("chr2")
    assert np.array_equal(alone, cooler.Cooler(str(runs[3])).matrix(balance=False).fetch("chr2"))


def test_thinning_never_adds_contacts_and_has_binomial_noise(genome, tmp_path):
    out = cis_depth.downsample_cis(genome, tmp_path / "d.cool", 0.3, 9)
    before = cooler.Cooler(genome).matrix(balance=False).fetch("chr1")
    after = cooler.Cooler(str(out)).matrix(balance=False).fetch("chr1")
    assert (after <= before).all()
    high = np.triu(before) >= 20
    z = (after[high] - 0.3 * before[high]) / np.sqrt(0.21 * before[high])
    assert abs(z.mean()) < 0.1 and z.std() == pytest.approx(1, abs=0.1)


def test_balanced_input_values_are_refused(tmp_path):
    with pytest.raises(ValueError, match="not integers"):
        cis_depth._integer_counts(np.array([1.5, 2.0]))


def test_equal_inputs_get_independent_streams(genome, tmp_path):
    report = cis_depth.prepare_pair(genome, genome, tmp_path, chroms=["chr1"],
                                    target=cis_depth.cis_contacts(genome) // 2)
    assert report["probability"]["A"] == pytest.approx(0.5, abs=1e-4)
    a, b = (pixels(f"{tmp_path}/{label}.mcool::resolutions/4000") for label in "AB")
    assert not a.equals(b)
