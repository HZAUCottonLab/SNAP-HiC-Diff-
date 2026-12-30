"""QC of replicate pairs: metrics on small matrices, limits, and the exclusion list."""
import ast
import json
from pathlib import Path
import sys

import cooler
import numpy as np
import pandas as pd
import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import pair_qc as qc

LIMITS = yaml.safe_load((REPO / "docs/benchmark/benchmark_contract.yaml").read_text())["v3_1_validation"]["pair_qc"]["limits"]
GOOD = {"decay_log2": 0.1, "cis_fraction_difference": -0.02, "one_sided_mask_fraction": 0.01}
ROW = ("P1", "structure_qc", "inversion breakpoint at HC04_A08:49.54 Mb", "qc/L319.md", "2026-12-30")


def write_cool(path, near=1.0, rejected=(), n=600):
    """A 4 kb matrix with P(s) = 1/s; ``near`` multiplies the contacts below 100 kb."""
    one, two = np.triu_indices(n)
    use = two - one <= 520
    one, two = one[use], two[use]
    count = 6000 / (two - one + 1)
    count = np.where(two - one < 25, near * count, count).round().astype(int)
    bins = pd.DataFrame({"chrom": "chr1", "start": np.arange(n) * 4000, "end": np.arange(1, n + 1) * 4000, "weight": 1.0})
    bins.loc[list(rejected), "weight"] = np.nan
    cooler.create_cooler(str(path), bins, pd.DataFrame({"bin1_id": one, "bin2_id": two, "count": count}))
    return str(path)


def write_genome(path, trans):
    bins = pd.DataFrame({"chrom": ["chr1", "chr1", "chr2"], "start": [0, 10, 0], "end": [10, 20, 10]})
    cooler.create_cooler(str(path), bins, pd.DataFrame({"bin1_id": [0, 0, 2], "bin2_id": [1, 2, 2], "count": [60, trans, 20]}))
    return str(path)


def test_the_metrics_read_the_matrices(tmp_path):
    a = write_cool(tmp_path / "a.cool", rejected=(5, 6))
    same = qc.measure([a], [write_cool(tmp_path / "b.cool", rejected=(6, 7, 8))])
    assert same["decay_log2"] == 0 and same["cis_fraction_difference"] is None
    assert same["one_sided_mask_fraction"] == pytest.approx(3 / 599)       # bin 6 is missing in both
    steep = qc.measure([a], [write_cool(tmp_path / "c.cool", near=2.0)],
                       total_a=write_genome(tmp_path / "ga.cool", 20), total_b=write_genome(tmp_path / "gb.cool", 80))
    assert steep["decay_log2"] == pytest.approx(1, abs=0.05)
    assert steep["cis_fraction_difference"] == pytest.approx(0.8 - 0.5)
    regions = [{"chrom": "chr1", "start": s * 4000, "end": (s + 300) * 4000, "group": g} for s, g in ((0, "A"), (300, "D"))]
    assert set(qc.measure([a], [a], regions)["decay_log2_by_group"]) == {"A", "D"}


def test_a_matrix_without_contacts_fails_closed(tmp_path):
    bins = pd.DataFrame({"chrom": ["chr1", "chr2"], "start": [0, 0], "end": [10, 10]})
    empty = pd.DataFrame({"bin1_id": [], "bin2_id": [], "count": []}, dtype=int)
    cooler.create_cooler(str(tmp_path / "empty.cool"), bins, empty)
    assert qc.cis_fraction(tmp_path / "empty.cool") is None
    a = write_cool(tmp_path / "a.cool")
    found = qc.measure([a], [a], total_a=write_genome(tmp_path / "g.cool", 20), total_b=tmp_path / "empty.cool")
    assert found["cis_fraction"] == [pytest.approx(0.8), None] and found["cis_fraction_difference"] is None
    assert qc.judge(found, LIMITS) == ("fail", ["cis_fraction_difference was not measured"])


def test_depth_alone_does_not_fail_a_pair():
    counts = np.outer([1, 2, 3], np.geomspace(1000, 10, 12))
    assert qc.decay_difference(counts, 7 * counts) == pytest.approx(0, abs=1e-12)
    assert qc.decay_difference(counts, np.where(np.arange(12) == 3, 0, counts)) is None


@pytest.mark.parametrize("changes, exclusion, status, reason", [
    ({}, None, "pass", None),
    ({"cis_fraction_difference": 0.1128}, None, "pass", None),      # GM12878_bio3_bio5
    ({"cis_fraction_difference": -0.1600}, None, "pass", None),     # K562_bio1_bio2
    ({"decay_log2": 0.51}, None, "fail", "decay_log2"),
    ({"cis_fraction_difference": -0.201}, None, "fail", "cis_fraction_difference"),
    ({"one_sided_mask_fraction": 0.051}, None, "fail", "one_sided"),
    ({"cis_fraction_difference": None}, None, "fail", "not measured"),
    ({"decay_log2": float("nan")}, None, "fail", "decay_log2"),
    ({}, dict(zip(qc.EXCLUSION_COLUMNS, ROW)), "excluded", "49.54 Mb"),
])
def test_the_verdict(changes, exclusion, status, reason):
    found, reasons = qc.judge({**GOOD, **changes}, LIMITS, exclusion)
    assert found == status and (reason in reasons[0] if reason else reasons == [])


def test_a_pair_leaves_only_with_evidence_from_a_matrix_or_metadata(tmp_path):
    def write(*rows):
        pd.DataFrame(rows, columns=qc.EXCLUSION_COLUMNS).to_csv(tmp_path / "x.tsv", sep="\t", index=False)
        return tmp_path / "x.tsv"
    assert qc.read_exclusions(write(ROW))["P1"]["evidence"] == "structure_qc"
    assert qc.read_exclusions(write()) == {}
    for evidence in ("score", "peak_count", "t_j", "loo"):
        with pytest.raises(ValueError, match="scores"):
            qc.read_exclusions(write((ROW[0], evidence, *ROW[2:])))
    for broken in ((*ROW[:2], "", *ROW[3:]), (*ROW[:4], "yesterday")):
        with pytest.raises(ValueError):
            qc.read_exclusions(write(broken))
    with pytest.raises(ValueError, match="one complete row"):
        qc.read_exclusions(write(ROW, ROW))


def test_command_line_and_isolation(tmp_path):
    write_cool(tmp_path / "a.cool"), write_cool(tmp_path / "b.cool")
    genome = write_genome(tmp_path / "g.cool", 20)
    pd.DataFrame([(name, "a.cool", "b.cool") for name in ("P1", "P2", "P3")], columns=["pair_id", "cool_a", "cool_b"]
                 ).to_csv(tmp_path / "m.tsv", sep="\t", index=False)
    pd.DataFrame([("P1", genome, genome), ("P2", genome, genome), ("P3", genome, "NA")],
                 columns=["pair_id", "total_a", "total_b"]).to_csv(tmp_path / "t.tsv", sep="\t", index=False)
    pd.DataFrame([ROW], columns=qc.EXCLUSION_COLUMNS).to_csv(tmp_path / "x.tsv", sep="\t", index=False)
    qc.main([*map(str, ("--manifest", tmp_path / "m.tsv", "--totals", tmp_path / "t.tsv", "--exclusions", tmp_path / "x.tsv",
                        "--out", tmp_path / "qc.json"))])
    record = json.loads((tmp_path / "qc.json").read_text())
    assert {name: own["status"] for name, own in record["pairs"].items()} == {"P1": "excluded", "P2": "pass", "P3": "fail"}
    assert record["schema"] == qc.SCHEMA and record["limits"] == LIMITS and len(record["pairs"]["P2"]["matrices"]["a"]) == 1
    imported = {name.name for node in ast.walk(ast.parse(Path(qc.__file__).read_text())) if isinstance(node, ast.Import)
                for name in node.names} | {node.module for node in ast.walk(ast.parse(Path(qc.__file__).read_text()))
                                           if isinstance(node, ast.ImportFrom)}
    assert not [name for name in imported if "caller" in name or "detection" in name or "fdr" in name]
