"""Unit tests of the replicate identity QC. They run inside its job, before any real data is read."""
from pathlib import Path
import sys
import zipfile

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import replicate_identity_qc as qc

CHROM = np.repeat(["c1", "c2", "c3", "c4"], 5)


def block_sums(f, depth=4000.0, far=0.05):
    """Noise-free sums of loci with carrier fractions f"""
    f = np.atleast_1d(f).astype(float)
    total = np.zeros((len(f), 6))
    total[:, qc.AV] = total[:, qc.CR] = far * depth
    total[:, qc.BV] = total[:, qc.AR] = depth
    total[:, qc.OV] = f * depth + (1 - f) * far * depth
    total[:, qc.OR] = (1 - f) * depth + f * far * depth
    return np.repeat(np.repeat(total[:, :, None, None] / 25, 5, axis=2), 5, axis=3)


def decide(f1, f2, others=None, chrom=CHROM):
    f1, f2 = np.asarray(f1, float), np.asarray(f2, float)
    if others is None:
        others = np.repeat((f1 < 0.5).astype(float)[:, None], 10, axis=1)
    shift, var, p = qc.difference(f1, np.repeat(f1[:, None], 10, 1), f2, np.repeat(f2[:, None], 10, 1))
    return qc.judge(f1, f2, var, p, chrom, others)


def test_fraction_is_exact_without_noise_and_nan_when_unmeasured():
    truth = np.array([0, 0.25, 0.5, 1])
    sums, share = block_sums(truth), np.ones((4, 2))
    f, left, v, s = qc.fractions(sums, share)
    assert f == pytest.approx(truth) and v + s == pytest.approx(np.ones(4))
    assert left.shape == (4, 10) and qc.jackknife(left) == pytest.approx(np.zeros(4), abs=1e-20)
    share[0, 0] = 0.4
    sums[1] /= 1000                         # too few expected contacts
    sums[2, [qc.OV, qc.OR]] = 0             # neither junction has contacts, as in a deleted region
    assert np.isnan(qc.fractions(sums, share)[0]).tolist() == [True, True, True, False]


def test_verdicts():
    base = np.tile([0, 0, 1, 1, 0.0], 4)
    assert decide(base, base)["verdict"] == "consistent"
    shifted = base.copy()
    shifted[[0, 5]] = 0.5                   # c1 and c2
    result = decide(base, shifted)
    assert (result["verdict"], result["n_shifted_events"], result["n_shifted_chromosomes"]) == ("discordant", 2, 2)
    one = base.copy()
    one[[0, 1]] = 0.5                       # one chromosome is neither a pass nor a discordance
    assert decide(base, one)["reason"] == "shift_on_one_chromosome_only"
    assert decide(base, one)["verdict"] == "not_testable"


def test_missing_evidence_is_never_a_pass():
    base = np.tile([0, 0, 1, 1, 0.0], 4)
    few = np.where(np.arange(20) < 4, base, np.nan)
    assert decide(few, few)["reason"] == "too_few_informative_events"
    assert decide(base, base, chrom=np.repeat("c1", 20))["verdict"] == "not_testable"
    twins = np.repeat(base[:, None], 10, axis=1)        # nobody else differs, so no mixture could be seen
    assert decide(base, base, others=twins)["reason"] == "detection_limit_too_high"
    nothing = np.full(20, np.nan)
    assert decide(nothing, nothing)["verdict"] == "not_testable"


def test_weak_mixture_is_withheld_and_its_source_is_found():
    rng = np.random.default_rng(1)
    base, others = np.tile([0, 0, 1, 1, 0.0], 4), rng.integers(0, 2, (20, 10)).astype(float)
    mixed = 0.85 * base + 0.15 * others[:, 3]
    result = decide(base, mixed, others)
    assert (result["verdict"], result["reason"]) == ("not_testable", "possible_low_level_mixture")
    assert (result["best_source"], result["contaminated"]) == (3, "rep2")
    assert result["mixture_fraction"] == pytest.approx(0.15)
    assert decide(mixed, base, others)["contaminated"] == "rep1"


def test_patterns():
    rng = np.random.default_rng(2)
    base, others = np.tile([0, 0, 1, 1, 0.0], 4), rng.integers(0, 2, (20, 10)).astype(float)

    def found(f2):
        shift, var, p = qc.difference(base, np.repeat(base[:, None], 10, 1), f2, np.repeat(f2[:, None], 10, 1))
        result = qc.judge(base, f2, var, p, CHROM, others)
        assert result["verdict"] == "discordant"
        return qc.patterns(result, base, f2, var, p)
    assert found(others[:, 3]) == ["sample_swap"]
    half = found((base + others[:, 3]) / 2)
    assert "bulk_mixture_with_panel_accession" in half and "single_heterozygous_plant" in half
    uneven = base.copy()
    uneven[[0, 1, 5, 6, 10, 11]] = [0.3, 0.9, 0.3, 0.9, 0.6, 0.3]
    assert "residual_segregation" in found(uneven)


def test_inflation_is_never_below_one():
    z, mean = np.random.default_rng(3).normal(size=2000), np.r_[np.zeros(1000), np.ones(1000)]
    low, high = qc.inflation_factors(z * np.r_[np.full(1000, 0.1), np.full(1000, 2.0)], np.ones(2000), mean)
    assert low == 1 and high == pytest.approx(4, rel=0.25)


def test_inflation_leaves_out_the_flagged_and_the_tested_accession():
    accessions = ["L319", "A", "B", "C"]
    shift = np.ones((4, 40)) * np.array([[100.0], [10.0], [1.0], [1.0]])
    table = qc.inflation_table(shift, np.ones((4, 40)), np.ones((4, 40)), accessions)
    assert table[1, 1, 1] == pytest.approx(1 / 0.455)               # A does not see itself, and nobody sees L319
    assert table[2, 2, 1] == pytest.approx(50.5 / 0.455) and (table[..., 0] == 1).all()
    assert table[1, 2].tolist() == table[2, 1].tolist()


def test_null_loci_keep_away_from_calls_gaps_and_each_other():
    loci = qc.merge_calls([call("L319", 3_000_000, 5_000_000), call("L319", 8_000_000, 9_000_000, "+-", chrom="HC04_A01")])
    ends = [("HC04_A08", 3_000_000), ("HC04_A08", 5_000_000), ("HC04_A01", 8_000_000), ("HC04_A01", 9_000_000)]
    gaps, sizes = [("HC04_A08", 7_000_000)], {"HC04_A01": 12_000_000, "HC04_A08": 12_000_000}
    found = qc.null_loci(loci, ends, gaps, sizes)
    assert found.equals(qc.null_loci(loci, ends, gaps, sizes))      # reproducible
    assert (found.pos2 - found.pos1).tolist() == [1_000_000, 2_000_000] and found.junctions.tolist() == ["+-", "++/--"]
    for row in found.itertuples():
        taken = np.array([p for c, p in ends + gaps if c == row.chrom])
        assert min(abs(taken - row.pos1).min(), abs(taken - row.pos2).min()) >= qc.EVENT_BP
    # Crowded chromosome: the pseudo-locus moves to the other one.
    crowded = [("HC04_A08", p) for p in range(0, 12_000_000, 300_000)]
    assert set(qc.null_loci(loci, ends + crowded, gaps, sizes).chrom) == {"HC04_A01"}


def test_null_control_sees_local_structure_that_clipping_hides():
    accessions, loci = [f"X{i}" for i in range(36)], pd.DataFrame({"locus": [f"N{i}" for i in range(20)], "chrom": CHROM})
    sums, share = np.stack([block_sums(np.zeros(20), depth=40_000)] * 72), np.ones((72, 20, 2))
    ones = np.ones((36, 36, 2))

    def gates(sums):
        checks, rows, parts = qc.null_control(sums, share, loci, accessions, ones)
        return {c["control"]: c["result"] for c in checks if c["result"] != "report"}, parts
    clean, parts = gates(sums)
    names = [f"null_loci_state_{state}_discordant_accessions" for state in ("0.0", "0.5")]
    assert clean == dict(zip(names, ["PASS", "PASS"]))
    assert parts.f_rep1[parts.state == 0.5].to_numpy() == pytest.approx(0.5, abs=0.05)
    sums[1::2, ::5, qc.OR] *= 4             # rep2 has denser local contacts at one locus per chromosome
    local, parts = gates(sums)
    assert local == dict(zip(names, ["PASS", "FAILED"]))
    assert parts.raw_s_shift[parts.state == 0].max() > 2 and parts["shift"][parts.state == 0].abs().max() < 0.01


def null_rows(evaluable, discordant):
    return pd.DataFrame(dict(accession=[f"X{i}" for i in range(36)], evaluable=np.arange(36) < evaluable,
                             verdict=np.where(np.arange(36) < discordant, "discordant", "not_testable")))


@pytest.mark.parametrize("evaluable, discordant, result", [
    (10, 0, "NOT EVALUABLE"), (29, 1, "NOT EVALUABLE"), (30, 1, "PASS"), (36, 1, "PASS"), (36, 2, "FAILED"), (10, 2, "FAILED")])
def test_null_gate_counts_accessions(evaluable, discordant, result):
    gate = qc.null_gate("x", null_rows(evaluable, discordant))
    assert (gate["result"], gate["n"]) == (result, evaluable)
    assert ("X35" in gate["value"]) == (evaluable < 36) and ("(X0" in gate["value"]) == (discordant > 0)


def test_null_guard_withholds_both_kinds_of_verdict():
    table = pd.DataFrame(dict(accession=["X0", "X1", "X34", "X35"], reason="r",
                              verdict=["consistent", "discordant", "consistent", "discordant"]))
    first, second = null_rows(36, 0), null_rows(35, 1)      # one state is enough: X0 shifts and X35 is not evaluable
    qc.null_guard(table, pd.concat([first, second], ignore_index=True))
    assert table.verdict.tolist() == ["not_testable", "discordant", "consistent", "not_testable"]
    assert table.reason.tolist() == ["null_control_shift", "r", "r", "null_control_not_evaluable"]
    assert table.verdict_before_null_guard.tolist() == ["consistent", "discordant", "consistent", "discordant"]
    qc.null_guard(table := table[["accession"]].assign(verdict=["discordant", "discordant", "consistent", "consistent"], reason="r"),
                  second)
    assert table.verdict[[0, 3]].tolist() == ["not_testable"] * 2


@pytest.mark.parametrize("position, bin_", [(1_499_999, 149), (1_500_000, 150), (1_509_999, 150), (1_510_000, 151)])
def test_windows_on_both_sides_of_a_bin_edge(position, bin_):
    matrix, asked = object.__new__(qc.Matrix), []

    def quadrant(chrom, rows, cols, distance):
        asked.append((rows, cols))
        return (np.ones((10, 10)),) * 4
    matrix.quadrant = quadrant
    matrix.score(pd.DataFrame([dict(chrom="c1", pos1=position, pos2=9_000_000, junctions="+-")]))
    left, right = asked[1]                  # the reference junction at pos1
    assert left.max() == bin_ - qc.GAP and right.min() == bin_ + qc.GAP


def test_blend_hits_the_requested_contact_share():
    rng = np.random.default_rng(4)
    a, b = np.ceil(block_sums([0.0, 1.0], depth=50_000)), np.ceil(block_sums([1.0, 1.0], depth=100_000))
    for fraction in (0.0, 0.25, 0.5):       # library b is twice as deep
        f = qc.fractions(qc.blend(a, b, fraction, 1e6, 2e6, rng), np.ones((2, 2)))[0]
        assert f == pytest.approx([fraction, 1], abs=0.02)


def call(accession, p1, p2, kind="++/--", probability=0.99, chrom="HC04_A08", resolution=2000):
    return dict(accession=accession, chrom=chrom, pos1=p1, pos2=p2, kind=kind, probability=probability, resolution=resolution)


def test_merging_calls_into_loci_and_events():
    calls = [
        call("L319", 49_556_000, 64_186_000), call("H1396", 49_560_000, 64_180_000, "--", resolution=10_000),
        call("L319", 78_226_000, 96_444_000, "++"), call("H1396", 78_220_000, 96_440_000, "--"),
        call("L021", 64_250_000, 70_000_000, "+-"), call("L021", 5_000_000, 9_000_000, probability=0.6)]
    gaps = [("HC04_A08", 70_050_000)]
    loci = qc.merge_calls(calls, gaps)
    # The third locus is a tie in resolution and probability, so the smaller pos1 represents it, in any row order.
    assert loci[["pos1", "junctions", "n_callers"]].values.tolist() == [
        [49_556_000, "++/--", 2], [64_250_000, "+-", 1], [78_220_000, "++/--", 2]]
    assert loci.equals(qc.merge_calls(calls[::-1], gaps))
    assert loci.event[0] == loci.event[1] != loci.event[2]
    assert loci.known.tolist() == [True, True, True] and loci.near_gap.tolist() == [False, True, False]
    surer = qc.merge_calls([call("L319", 78_226_000, 96_444_000, probability=0.999), call("H1396", 78_220_000, 96_440_000)])
    assert surer.pos1.tolist() == [78_226_000]          # probability comes before position


def test_reading_calls_checks_the_coordinates(tmp_path):
    header = "chrom1 pos1 chrom2 pos2 ++ +- -+ -- ++/-- +-/-+".split() + ["original resolution", "fine-mapped resolution"]
    rows = [[c, int(p), c, int(p) + 1_000_000, 0, 1, 0, 0, 0, 0, 5000, 2000] for c, p in qc.KNOWN]
    rows.append(["HC04_A01", 5_000_000, "HC04_A01", 7_000_000, 0, 0, 1, 0, 0, 0, 5000, 2000])
    pd.DataFrame(rows, columns=header).to_csv(tmp_path / "X.SV_calls.txt", sep="\t", index=False)
    calls, check, ends = qc.read_calls(tmp_path, {"HC04_A01": 119_507_322, "HC04_A08": 126_387_757})
    assert len(calls) == 7 and len(ends) == 16 and check["n_calls"] == 8 and min(check["calls_near_known_breakpoints"]) == 1
    with pytest.raises(ValueError, match="not in L128 coordinates"):
        qc.read_calls(tmp_path, {"HC04_A01": 119_507_322, "HC04_A08": 50_000_000})


def test_locus_status_and_event_choice():
    f = np.zeros((72, 7))
    f[10:14] = 1
    f[0:2, 1] = 1                           # both replicates of the reference carry locus 1
    f[0, 2] = 1                             # one replicate only: contamination of the reference must stay visible
    f[10:14, 3] = 0
    f[:2, 5] = [np.nan, 1]                  # one missing replicate of the reference: unmeasured, not a carrier
    f[10:, 6] = 1
    f[2:10, 6] = np.tile([0, 1], 4)         # reference and 4 half accessions: 6 replicates, but 1 accession, are non-carriers
    v = np.where(f > 0.5, 1.0, 0.0)
    loci = pd.DataFrame({"near_gap": [False] * 4 + [True, False, False], "event": [0, 0, 1, 2, 3, 4, 5]})
    status = qc.classify_loci(loci, f, v, ["L128"] + [f"X{i}" for i in range(35)])
    assert status.tolist() == ["used", "L128_carrier", "used", "not_polymorphic", "reference_gap",
                               "unmeasured_in_L128", "not_polymorphic"]
    f[1, 5], f[0, 5] = np.nan, 1            # the other replicate missing
    assert qc.classify_loci(loci, f, v, ["L128"] + [f"X{i}" for i in range(35)])[5] == "unmeasured_in_L128"
    f[12:20, 6] = 0                         # 1 + 4 accessions, both replicates
    assert qc.classify_loci(loci, f, v, ["L128"] + [f"X{i}" for i in range(35)])[6] == "used"
    sums = np.ones((72, 7, 6, 5, 5))
    assert qc.pick_events(loci, status == "used", f, sums).tolist() == [0, 2]


def test_fingerprint_finds_mates_across_batches():
    rng = np.random.default_rng(5)
    absent = np.repeat(rng.random((3000, 12)) < 0.3, 2, axis=1)
    batches = ["old", "new"] * 12
    batch_effect = np.where(np.array(batches) == "old", 1, -1) * rng.normal(0, 0.5, (3000, 1))
    weights = 2.0 ** (4 * absent + batch_effect + rng.normal(0, 0.3, (3000, 24)))
    weights[rng.random(weights.shape) < 0.01] = np.nan
    table = qc.fingerprint(weights, batches)
    assert (table["rank"] == 1).all() and (table.rank_same_batch == 1).all()
    swapped = weights[:, [0, 3, 2, 1, *range(4, 24)]]
    assert (qc.fingerprint(swapped, batches).rank_same_batch[:4] > 1).all()


def test_batches_come_from_the_library_table_and_mismatches_are_noted():
    tables = {"old": {"L1A": 1000, "L2A": 500}, "new": {"L1B": 800, "L2B": 700}}
    found = qc.library_batches(["L1_rep1", "L1_rep2", "L2_rep1", "L3_rep1"],
                               {"L1_rep1": 1000, "L1_rep2": 800, "L2_rep1": 450, "L3_rep1": 1}, tables)
    assert found["L1_rep1"] == ("old", "count matches") and found["L1_rep2"][0] == "new"
    assert found["L2_rep1"][0] == "old" and found["L2_rep1"][1].startswith("by name only")
    assert found["L3_rep1"][0] == "unknown"


def test_xlsx_reader(tmp_path):
    ns = 'xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"'
    with zipfile.ZipFile(tmp_path / "a.xlsx", "w") as archive:
        archive.writestr("xl/sharedStrings.xml", f"<sst {ns}><si><t>name</t></si></sst>")
        archive.writestr("xl/worksheets/sheet1.xml", f'<worksheet {ns}><sheetData><row r="1"><c r="A1" t="s"><v>0</v></c>'
                         '<c r="B1"><v>12</v></c><c r="C1" t="inlineStr"><is><t>L1A</t></is></c></row></sheetData></worksheet>')
    assert list(qc.read_xlsx(tmp_path / "a.xlsx")) == [{"A": "name", "B": "12", "C": "L1A"}]


def test_decay_curve_recovers_a_power_law():
    d = np.maximum(np.arange(2000), 1.0)
    curve = qc.smooth_decay(200 / d * 50, np.full(2000, 50.0))
    assert curve[1:1500] == pytest.approx(200 / d[1:1500], rel=0.03)


def test_an_existing_result_is_not_overwritten(tmp_path, monkeypatch):
    (tmp_path / "REPORT.md").write_text("old")
    monkeypatch.setattr(sys, "argv", ["qc", "--outdir", str(tmp_path)])
    with pytest.raises(SystemExit, match="not empty"):
        qc.main()


def test_partial_files_are_reused_and_passed_on(tmp_path):
    old, new = tmp_path / "old", tmp_path / "new"
    old.mkdir(), new.mkdir()
    saved = dict(sums=np.ones((2, 6, 5, 5)), share=np.ones((2, 2)), weight=np.ones(9), total=7)
    np.savez_compressed(old / "X_rep1.npz", key="k", **saved)
    task = ("X_rep1", tmp_path / "no_matrix.mcool", None, str(new / "X_rep1.npz"), old)
    sample, result, _ = qc.score_sample((*task, "k"))       # the matrix does not exist, so it cannot have been read
    assert sample == "X_rep1" and result["total"] == 7 and result["sums"].shape == (2, 6, 5, 5)
    assert [p.name for p in new.iterdir()] == ["X_rep1.npz"]
    qc.score_sample((*task[:4], None, "k"))                 # the copy is enough for the next run
    with pytest.raises(OSError):
        qc.score_sample((*task, "another key"))


def test_main_writes_every_file_after_scoring(tmp_path, monkeypatch):
    """The path after scoring, with the real text and Excel inputs and simulated counts. It looks for crashes only."""
    rng, genotypes, provenance = np.random.default_rng(6), {}, tmp_path / "code.json"

    def score(task):
        sample, targets = task[0], task[2]
        null = targets.locus.str.startswith("NULL").to_numpy()
        source = {"L319_rep2": "L230_rep1"}.get(sample, sample).split("_")[0]       # one swapped replicate
        f = genotypes.setdefault(source, rng.integers(0, 2, len(targets)) * (source != "L128")) * ~null
        share = np.ones((len(targets), 2))
        share[0] = 0                                        # one locus is unmeasured everywhere
        weight = np.where(np.random.default_rng(len(source)).random(3000) < 0.1, np.nan, rng.lognormal(0, 0.5, 3000))
        return sample, dict(sums=np.rint(block_sums(f)), share=share, weight=weight, total=10**8), 0.0

    class Serial:
        def __init__(self, processes): pass
        def __enter__(self): return self
        def __exit__(self, *error): pass
        def imap_unordered(self, function, tasks): return map(function, tasks)
    provenance.write_text('{"commit": "%s", "uncommitted_changes": false}' % ("0" * 40))
    monkeypatch.setenv(qc.VARIABLE, str(provenance))
    monkeypatch.setattr(sys, "argv", ["qc", "--outdir", str(tmp_path / "out")])
    monkeypatch.setattr(qc, "score_sample", score)
    monkeypatch.setattr(qc, "Pool", Serial)
    monkeypatch.setattr(qc, "synthetic_control", lambda: [qc.control("x", 0.0, "<= 1", True)])
    monkeypatch.setattr(qc, "exit_code", lambda results: 0)
    qc.main()
    names = {p.name for p in (tmp_path / "out").iterdir()}
    assert names >= {"REPORT.md", "provenance.json", "control_results.tsv", "control_pairs.tsv", "loci.tsv", "null_loci.tsv",
                     "null_accessions.tsv", "null_locus_differences.tsv", "accession_verdicts.tsv", "locus_fractions.tsv",
                     "flagged_accessions.tsv"}
    verdicts = pd.read_csv(tmp_path / "out" / "accession_verdicts.tsv", sep="\t").set_index("accession")
    assert len(verdicts) == 36 and verdicts.verdict_before_null_guard["L319"] == "discordant"


def test_failed_and_not_evaluable_controls_are_separate_and_both_block():
    assert qc.control("x", 0.5, "<= 0.1", False, 10)["result"] == "FAILED"
    assert qc.control("x", 0.0, "<= 0.1", True, 9)["result"] == "NOT EVALUABLE"
    assert qc.control("x", float("nan"), "<= 0.1", False)["result"] == "NOT EVALUABLE"
    assert qc.control("x", 0.5, "reported", None, 3)["result"] == "report"
    assert qc.exit_code(["PASS", "report"]) == 0
    assert qc.exit_code(["PASS", "NOT EVALUABLE"]) == qc.CONTROL_NOT_EVALUABLE != 0
    assert qc.exit_code(["NOT EVALUABLE", "FAILED"]) == qc.CONTROL_FAILED != 0


def test_flagged_accessions_are_never_passed_by_default():
    names = list(qc.EARLIER)
    verdicts = pd.DataFrame(dict(accession=names, verdict="not_testable", reason="r", n_events=1, n_chromosomes=1))
    per_locus = pd.DataFrame(dict(accession=names[:2], chrom="HC04_A08", known=True, locus="SV1", f_rep1=[0.98, 0.98],
                                  f_rep2=[0.52, 0.95], shift=[-0.46, -0.03], why="informative"))
    table = qc.flagged_table(verdicts, verdicts, per_locus).set_index(["accession", "chrom"])
    assert set(table.index.get_level_values(0)) == set(names) and table.primary.str.contains("not a pass").all()
    assert table.reproduced["L319", "HC04_A08"].startswith("yes") and table.reproduced["L230", "HC04_A08"].startswith("no")
    assert table.reproduced["L211", "HC04_A08"] == "not measured"
