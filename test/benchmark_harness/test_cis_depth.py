import json

import cooler
import h5py
import numpy as np
import pandas as pd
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


# ── depth_match_scope ────────────────────────────────────────────────────────

@pytest.fixture(scope="module")
def uneven(tmp_path_factory):
    """Equal genome-wide depth, but B holds far more of its contacts on chr2."""
    folder = tmp_path_factory.mktemp("uneven")
    a = write_cool(folder / "a.cool", SIZES, BORDERS, seed=4)
    b = write_cool(folder / "b.cool", SIZES, BORDERS, seed=5)
    parts = [cis_depth.downsample_cis(b, folder / f"{chrom}.cool", keep, 3, [chrom])
             for chrom, keep in (("chr1", 0.5), ("chr2", 1.0))]
    merged = [pixels(part) for part in parts]
    offset = cooler.Cooler(str(parts[0])).info["nbins"]
    merged[1][["bin1_id", "bin2_id"]] += offset
    out = folder / "uneven.cool"
    cooler.create_cooler(str(out), cooler.Cooler(b).bins()[["chrom", "start", "end"]][:],
                         pd.concat(merged, ignore_index=True), dtypes={"count": "int32"})
    return a, str(out)


def test_scope_follows_the_requested_chromosomes():
    assert cis_depth.default_scope(["chr19"], ["chr19", "chr20"]) == "per_chrom"
    assert cis_depth.default_scope(["chr19", "chr20"], ["chr19", "chr20", "chrY"]) == "genome_wide"
    assert cis_depth.default_scope(["only"], ["only"]) == "genome_wide"
    assert cis_depth.scope_limit("per_chrom") == 1.05 and cis_depth.scope_limit("genome_wide") == 1.10


def test_per_chrom_scope_equalises_the_one_chromosome(uneven, tmp_path):
    wide = cis_depth.prepare_pair(*uneven, tmp_path / "wide", chroms=["chr2"], scope="genome_wide")
    narrow = cis_depth.prepare_pair(*uneven, tmp_path / "narrow", chroms=["chr2"], scope="per_chrom")
    assert wide["matched_ratio_on_chroms"] > 1.10
    assert narrow["matched_ratio_on_chroms"] <= 1.05
    assert narrow["depth_match_scope"] == "per_chrom" and narrow["max_ratio"] == 1.05
    assert narrow["scope_cis_contacts"] == {
        label: cis_depth.cis_contacts(uri, ["chr2"]) for label, uri in zip("AB", uneven)}


def test_per_chrom_scope_needs_exactly_one_chromosome(uneven, tmp_path):
    for chroms in (None, ["chr1", "chr2"]):
        with pytest.raises(ValueError, match="exactly one chromosome"):
            cis_depth.prepare_pair(*uneven, tmp_path / "x", chroms=chroms, scope="per_chrom")
    with pytest.raises(ValueError, match="unknown depth_match_scope"):
        cis_depth.prepare_pair(*uneven, tmp_path / "x", chroms=["chr1"], scope="per_genome")


def test_a_library_is_thinned_identically_in_every_comparison(uneven, tmp_path):
    """WT2 is A in one comparison and B in another; its matched matrix must not change."""
    a, b = uneven
    target = cis_depth.cis_contacts(a, ["chr1"]) // 3
    for name, pair in (("ab", (a, b)), ("ba", (b, a))):
        cis_depth.prepare_pair(*pair, tmp_path / name, chroms=["chr1"], target=target, scope="per_chrom")
    first, second = (pixels(f"{tmp_path}/{path}.mcool::resolutions/4000") for path in ("ab/A", "ba/B"))
    assert first.equals(second)


# ── a failure leaves nothing that looks finished ─────────────────────────────

def one_chromosome(genome, folder, **options):
    return cis_depth.prepare_pair(genome, genome, folder, chroms=["chr1"], scope="per_chrom", **options)


@pytest.mark.parametrize("broken, message", [("ratio", "ratio stays above"), ("balance", "balancing died")])
def test_a_failed_pair_leaves_neither_a_record_nor_matrices(genome, tmp_path, monkeypatch, broken, message):
    balanced = []

    def balance(*args, **kwargs):
        balanced.append(args)
        raise RuntimeError("balancing died")
    monkeypatch.setattr(cis_depth, "balance", balance)
    if broken == "ratio":                       # the probabilities pass, but the thinned depths do not match
        monkeypatch.setattr(cis_depth, "matching_probabilities", lambda *args: (1.0, 0.5))
    with pytest.raises((ValueError, RuntimeError), match=message):
        one_chromosome(genome, tmp_path)
    assert len(balanced) == (broken == "balance")                              # the ratio is checked before balancing
    assert not [p.name for p in tmp_path.iterdir() if "depth.json" in p.name or p.suffix in (".mcool", ".cool")]
    with pytest.raises(ValueError, match=r"MATCHED_DEPTH.*lacks depth.json, A.mcool, B.mcool"):
        cis_depth.verify_matched(tmp_path, target=None, chroms=["chr1"])


@pytest.mark.parametrize("name", ["depth.json", "A.mcool", "B.mcool"])
def test_an_older_result_is_neither_reused_nor_touched(genome, tmp_path, name):
    (tmp_path / name).write_text("older")
    with pytest.raises(FileExistsError, match="never overwritten"):
        one_chromosome(genome, tmp_path)
    assert [p.name for p in tmp_path.iterdir()] == [name] and (tmp_path / name).read_text() == "older"


def test_a_matched_pair_is_verified_before_use(genome, tmp_path):
    target = cis_depth.cis_contacts(genome, ["chr1"]) // 2
    report = one_chromosome(genome, tmp_path, target=target)
    good = dict(target=target, chroms=["chr1"], inputs=[genome, genome])
    assert cis_depth.verify_matched(tmp_path, **good) == json.loads(json.dumps(report))
    for change, message in (({"target": target + 1}, "made for"), ({"chroms": ["chr2"]}, "made for"),
                            ({"inputs": [genome, "other"]}, "made from")):
        with pytest.raises(ValueError, match=rf"ERROR\[MATCHED_DEPTH\].*{message}"):
            cis_depth.verify_matched(tmp_path, **{**good, **change})
    for state in (True, False):
        with h5py.File(tmp_path / "B.mcool", "r+") as handle:
            handle["resolutions/20000/bins/weight"].attrs["converged"] = state
        with h5py.File(tmp_path / "A.mcool", "r+") as handle:
            handle["resolutions/20000/bins/weight"].attrs["converged"] = True
        if state:
            cis_depth.verify_matched(tmp_path, **good, converged_at=20000)
    with pytest.raises(ValueError, match=r"ERROR\[ICE_NOT_CONVERGED\].*B.mcool"):
        cis_depth.verify_matched(tmp_path, **good, converged_at=20000)
    for bad in (4000, 20000):                  # each resolution is looked at, whichever fails
        for side in "AB":
            with h5py.File(tmp_path / f"{side}.mcool", "r+") as handle:
                for resolution in (4000, 20000):
                    handle[f"resolutions/{resolution}/bins/weight"].attrs["converged"] = (side, resolution) != ("A", bad)
        with pytest.raises(ValueError, match=rf"ERROR\[ICE_NOT_CONVERGED\] .*: A.mcool at {bad} bp$"):
            cis_depth.verify_matched(tmp_path, **good, converged_at=(4000, 20000))
        cis_depth.verify_matched(tmp_path, **good, converged_at=24000 - bad)
    record = tmp_path / "depth.json"
    record.write_text(json.dumps({**report, "matched_ratio_on_chroms": 1.2}))
    with pytest.raises(ValueError, match="depth ratio 1.2"):
        cis_depth.verify_matched(tmp_path, **good)
