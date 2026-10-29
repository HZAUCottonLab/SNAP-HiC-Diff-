"""Contracts for immutable compare-only configs, with the full 1226-pair cohort."""
from collections import Counter
from copy import deepcopy
import csv
from pathlib import Path

import pytest
import yaml

from akita_perturb.scripts.prepare_batch_comparisons import REPO, prepare_batch_comparisons


def _read(path):
    return yaml.safe_load(Path(path).read_text())


def _write(path, value):
    Path(path).write_text(yaml.safe_dump(value, sort_keys=False))


@pytest.fixture
def cohort(tmp_path):
    root = tmp_path / "support_v2"
    (root / "config").mkdir(parents=True)
    rows, pairs = [], []
    deletion_loci = {0, 7, 18, *range(20, 43)}
    for i in range(300):
        locus = f"L{i:05d}"
        classes = ["identity", "random_insert", "random_delete", "ctcf_insert"]
        if i in deletion_loci:
            classes.append("ctcf_delete")
        for perturbation in classes:
            # Sample identities deliberately cannot be reconstructed from the name.
            arms = {arm: f"sample-{len(pairs)}-{arm}" for arm in ("ctrl", "pert")}
            for arm, sample in arms.items():
                rows.append(dict(locus_id=locus, perturbation=perturbation,
                                 arm=arm, sample_id=sample))
            pairs.append(dict(name=f"{locus}__{perturbation}__ctrl_vs_pert",
                              sample_a=arms["ctrl"], sample_b=arms["pert"],
                              annotations={"retain": [i, perturbation]}))
    with (root / "index.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    pairs.reverse()  # Selection must preserve source ordering, not sort/recreate rows.
    pairs_doc = {"metadata": {"accepted": True}, "comparisons": pairs}
    _write(root / "config/bench_pairs.yaml", pairs_doc)
    config = dict(manifest="unchanged/full_manifest.tsv", outdir="unchanged/runs",
                  resolution=4096, window_analysis={"window_bins": [25, 50, 75, 100, 125]},
                  window_compare={"pairs_file": str(root / "config/bench_pairs.yaml"),
                                  "thresholds": {"coverage": 0.8}},
                  qc={"dynamic_raw_sum_cpm_pct": 0})
    _write(root / "config/bench.yaml", config)
    return root, rows, pairs_doc, config


def test_all_fifteen_batches_exact_union_and_config_equivalence(cohort):
    root, _, source_pairs, source_config = cohort
    originals = {p: p.read_bytes() for p in root.rglob("*") if p.is_file()}
    generated = prepare_batch_comparisons(root)
    all_pairs = []
    for batch, result in enumerate(generated):
        document = _read(result["pairs"])
        selected = document["comparisons"]
        loci = {f"L{i:05d}" for i in range(batch * 20, (batch + 1) * 20)}
        assert selected == [p for p in source_pairs["comparisons"]
                            if p["name"].split("__")[0] in loci]
        assert document["metadata"] == source_pairs["metadata"]
        config = _read(result["config"])
        configured_pairs = Path(config["window_compare"]["pairs_file"])
        if not configured_pairs.is_absolute():
            configured_pairs = REPO / configured_pairs
        assert configured_pairs.resolve() == Path(result["pairs"]).resolve()
        config["window_compare"]["pairs_file"] = source_config["window_compare"]["pairs_file"]
        assert config == source_config
        all_pairs.extend(selected)
    assert len(generated) == 15
    assert len(all_pairs) == 1226
    assert Counter(p["name"] for p in all_pairs) == Counter(p["name"] for p in source_pairs["comparisons"])
    assert all(p.read_bytes() == content for p, content in originals.items())


def test_requested_exclusive_range_and_source_sample_identities(cohort, tmp_path):
    root, _, pairs, _ = cohort
    probe = tmp_path / "independent_probe"
    generated = prepare_batch_comparisons(root, 0, 1, probe)
    assert len(generated) == 1
    selected = _read(generated[0]["pairs"])["comparisons"]
    assert len(selected) == 83
    assert selected == [p for p in pairs["comparisons"]
                        if int(p["name"][1:6]) < 20]
    assert not (probe / "b01.yaml").exists()
    assert not (root / "config/batches").exists()


@pytest.mark.parametrize("mutation,match", [
    ("omitted", "missing comparisons"),
    ("mismatched", "sample identities"),
    ("swapped", "sample identities"),
    ("duplicate", "duplicate comparison"),
    ("unexpected", "unexpected comparison"),
])
def test_invalid_full_pair_records_fail_before_output(cohort, mutation, match):
    root, _, document, _ = cohort
    document = deepcopy(document)
    if mutation == "omitted":
        document["comparisons"].pop()
    elif mutation == "mismatched":
        document["comparisons"][0]["sample_b"] = "missing-sample"
    elif mutation == "swapped":
        pair = document["comparisons"][0]
        pair["sample_a"], pair["sample_b"] = pair["sample_b"], pair["sample_a"]
    elif mutation == "duplicate":
        document["comparisons"].append(document["comparisons"][0])
    else:
        document["comparisons"][0]["name"] = "L99999__identity__ctrl_vs_pert"
    _write(root / "config/bench_pairs.yaml", document)
    with pytest.raises(ValueError, match=match):
        prepare_batch_comparisons(root, 0, 1)
    assert not (root / "config/batches").exists()


@pytest.mark.parametrize("mutation,match", [
    ("omitted", "2452-sample"),
    ("duplicate", "duplicate index"),
    ("sample_alias", "duplicate index"),
    ("missing_arm", "missing index arm"),
])
def test_invalid_index_is_rejected(cohort, mutation, match):
    root, rows, _, _ = cohort
    if mutation == "omitted":
        rows.pop()
    elif mutation == "duplicate":
        rows.append(rows[0])
    elif mutation == "sample_alias":
        rows[1]["sample_id"] = rows[0]["sample_id"]
    else:
        rows[1]["perturbation"] = "unpaired-class"
    with (root / "index.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    with pytest.raises(ValueError, match=match):
        prepare_batch_comparisons(root, 0, 1)


def test_identical_files_keep_mtime_and_any_conflict_prevents_new_files(cohort):
    root, _, _, _ = cohort
    generated = prepare_batch_comparisons(root, 1, 2)
    paths = [Path(generated[0][key]) for key in ("pairs", "config")]
    before = {path: (path.stat().st_mtime_ns, path.read_bytes()) for path in paths}
    prepare_batch_comparisons(root, 1, 2)
    assert before == {path: (path.stat().st_mtime_ns, path.read_bytes()) for path in paths}
    # b00 would be new, but the conflict in later b01 must abort the whole request.
    paths[1].write_text("existing: different\n")
    with pytest.raises(FileExistsError, match="refusing to replace"):
        prepare_batch_comparisons(root, 0, 2)
    assert paths[1].read_text() == "existing: different\n"
    assert not paths[1].with_name("b00_pairs.yaml").exists()


@pytest.mark.parametrize("start,end", [(-1, 1), (0, 16), (1, 1), (2, 1)])
def test_invalid_batch_ranges_fail(cohort, start, end):
    with pytest.raises(ValueError, match="exclusive END"):
        prepare_batch_comparisons(cohort[0], start, end)
