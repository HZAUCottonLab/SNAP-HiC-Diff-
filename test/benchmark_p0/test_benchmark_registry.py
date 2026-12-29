"""The sample table and the contract describe the same external samples."""
import csv
from collections import Counter
from itertools import combinations
from pathlib import Path
import re
import sys

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import knn_background as kb

TABLE = REPO / "config" / "benchmark_sample_units.tsv"
CONTRACT = yaml.safe_load((REPO / "docs/benchmark/benchmark_contract.yaml").read_text())
EXTERNAL = CONTRACT["samples"]["external_inputs"]
HUMAN = CONTRACT["background"]["pools"]["human_hic"]
FLY = CONTRACT["background"]["pools"]["drosophila_microc"]


@pytest.fixture(scope="module")
def rows():
    with TABLE.open() as handle:
        return {row["sample_id"]: row for row in csv.DictReader(handle, delimiter="\t")}


def libraries(row):
    return row["library_ids"].split(";")


def test_external_samples_are_registered(rows):
    counts = Counter(row["species"] for row in rows.values())
    assert counts == {"cotton": 373, "human": 18, "mouse": 4, "drosophila": 16}
    units = {species: {row["exclusion_unit"] for row in rows.values() if row["species"] == species}
             for species in counts}
    assert units["human"] == {"GM12878", "IMR90", "K562", "HFFc6", "HAP1", "HCT116"}
    assert units["mouse"] == {"dCTCF", "dRAD21"}
    assert units["drosophila"] == {"WT", "SF1_del", *FLY["null_genotypes_for_wt_vs_sf1"]}
    for one, other in combinations(units, 2):
        assert not units[one] & units[other]


def test_all_libraries_of_a_cell_line_share_one_unit():
    units = kb.read_sample_units(TABLE)
    assert kb.units_for(units, [f"GM12878_bio{n}" for n in (3, 5, 6, 7)]) == ["GM12878"]
    assert kb.units_for(units, [s for s in units if s.startswith("HCT116")]) == ["HCT116"]
    assert kb.units_for(units, ["WT1", "WT2", "SF1_del1", "SF1_del2"]) == ["SF1_del", "WT"]


def test_no_library_is_registered_twice(rows):
    external = [row for row in rows.values() if row["species"] != "cotton"]
    seen = Counter(library for row in external for library in libraries(row))
    assert "NA" not in seen and max(seen.values()) == 1


def test_human_pairs_match_the_table(rows):
    pairs = HUMAN["registered_pairs"]
    assert len(pairs) == HUMAN["pairs_without_hct116"] == 6
    assert not any("HCT116" in pair["exclusion_unit"] for pair in pairs)
    for pair in [*pairs, HUMAN["hct116_null_pair"]]:
        cell, first, second = re.fullmatch(r"(.+)_(bio\d)_(bio\d)", pair["id"]).groups()
        for side, replicate in (("a", first), ("b", second)):
            row = rows[f"{cell}_{replicate}"]
            assert row["exclusion_unit"] == pair["exclusion_unit"]
            assert row["protocol"] == "in situ Hi-C" and row["species"] == "human"
            if side in pair:
                assert libraries(row) == pair[side]


def test_drosophila_background_pairs_avoid_the_tested_genotypes(rows):
    pairs = FLY["registered_pairs"]
    assert len(pairs) == 6
    assert [pair["exclusion_unit"] for pair in pairs] == FLY["null_genotypes_for_wt_vs_sf1"]
    tested = {rows[s]["exclusion_unit"] for s in ("WT1", "WT2", "SF1_del1", "SF1_del2")}
    for pair in pairs:
        assert {rows[s]["exclusion_unit"] for s in pair["samples"]} == {pair["exclusion_unit"]}
        assert pair["exclusion_unit"] not in tested


def test_the_contract_and_the_specification_are_both_v1_1_5():
    from benchmark.contract import SUPPORTED_VERSION
    text = (REPO / "docs/benchmark/p0_bugfix_and_background_spec.md").read_text()
    assert CONTRACT["contract"]["version"] == CONTRACT["changelog"][-1]["version"] == SUPPORTED_VERSION == "1.1.5"
    assert "- 版本：1.1.5" in text
    assert EXTERNAL["manifest_sha256"] in text
    assert CONTRACT["background"]["rebuild"]["status"] == "blocked"


def test_v1_1_2_locks():
    tools, rules = CONTRACT["tools"], CONTRACT["tool_common_rules"]
    control = tools["cooltools_delta_IS_4kb"]
    assert control["role"] == "resolution_control" and control["excluded_from"] == ["holm_family", "min_N"]
    chess = tools["CHESS"]["thresholds"]
    assert chess["never"].startswith("the comparison itself") and "median" in chess["aggregation"]
    assert "HCT116_RAD21_UT_bio1_bio2" in chess["human_hct116"]["applies_to"]
    assert chess["human_hct116"]["reference_pairs"] == ["HFFc6_bio1_bio2"]
    assert "statistic" in tools["DiffDomain"]["ties"]
    assert "DS_B(calling) - DS_A(calling)" in rules["domain_direction_rule"]["rule"]
    domain = CONTRACT["ata"]["matched_background"]["domain"]
    assert domain["never_match_on"] == "any scoring matrix" and len(domain["match_on"]) == 3
    assert domain["window_step_bp"] == 20000


def test_v1_1_3_locks():
    depth, chess = CONTRACT["samples"]["depth_matching"], CONTRACT["tools"]["CHESS"]["thresholds"]
    assert depth["scopes"]["per_chrom"]["max_ratio"] == 1.05
    assert depth["scopes"]["genome_wide"]["max_ratio"] == depth["max_cis_depth_ratio"] == 1.10
    targets = depth["pilot_common_targets"]
    assert targets["human_chr19"] == {"scope": "per_chrom", "cis_contacts": 12047421, "set_by": "HCT116_RAD21_UT_bio2"}
    assert targets["drosophila_genome"]["scope"] == "genome_wide"
    # Only null pairs that reach the common depth can set the Drosophila thresholds.
    needed = targets["drosophila_genome"]["cis_contacts"] / 1.10 / 1e6
    deep = [pair["exclusion_unit"] for pair in FLY["registered_pairs"] if min(pair["cis_contacts_m"]) >= needed]
    assert chess["drosophila_wt_vs_sf1"]["reference_pairs"] == deep == ["Dfd_3Ins", "Scr_DTE", "AntpDTE1"]


def test_v1_1_4_locks_match_the_code():
    import locus_fdr
    from benchmark.adapters import diffdomain_isolate, hicdifferentialtad_adapter
    limits = CONTRACT["background"]["support_check"]["depth_and_distance"]
    assert tuple(limits["rho_pass"]) == kb.RHO_PASS
    assert tuple(limits["rho_conditional"]) == kb.RHO_CONDITIONAL
    assert limits["max_pair_ratio"] == kb.MAX_PAIR_RATIO
    assert limits["joint_in_box_pass"] == kb.MIN_JOINT_IN_BOX
    assert limits["distance_ratio"]["pass"] == kb.R_PASS
    assert limits["distance_ratio"]["conditional"] == kb.R_CONDITIONAL
    locus = CONTRACT["candidate_gate"]["locus_level_confirmation"]
    assert locus["min_null_pairs"] == locus_fdr.MIN_PAIRS
    assert (locus_fdr.RHO_FALLBACK, locus_fdr.PSEUDO_FALLBACK) == (0.25, 0.10)
    assert locus["two_fold"].startswith("adaFilter") and "ordered" in locus["f_pseudo"]
    assert locus["fallback"]["method"] == "BH on max(p1, p2)"
    assert locus["fallback"]["triggers"] == ["rho >= 0.25", "f_pseudo > 0.10"]
    assert CONTRACT["samples"]["depth_matching"]["common_depth_D_star"]["cotton_cis_contacts"] == 300_000_000
    tools = CONTRACT["tools"]
    assert tools["hicDifferentialTAD"]["threads"]["value"] == hicdifferentialtad_adapter.THREADS == 1
    workaround = tools["DiffDomain"]["empty_subdiagonal"]
    assert diffdomain_isolate.EMPTY_MESSAGE in workaround["upstream_bug"]
    assert diffdomain_isolate.EMPTY_STATUS in workaround["rule"]
    assert {"failed_domains", "total_domains"} <= set(workaround["recorded"])


def test_v1_1_5_locks_match_the_code():
    import ebmg_gls_caller as ebmg
    from benchmark.adapters import snap_adapter
    from benchmark.run_pilot import ADAPTERS
    tools = CONTRACT["tools"]
    snap, ablation = tools["SNAP-HiC-Diff"], tools["SNAP-HiC-Diff_1D"]
    assert set(snap["caller_modes"]) - {"rule"} == set(ebmg.CALLER_MODES)
    assert snap["caller_modes"][ebmg.CALLER_V2]["status"] == "default" and ebmg.CallerSettings().mode == ebmg.CALLER_V2
    v3 = snap["v3_ebmg_gls"]
    constants = v3["constants"]
    assert constants["peak"] == {"height": ebmg.PEAK_HEIGHT, "distance_bins": ebmg.PEAK_DISTANCE,
                                 "prominence": ebmg.PEAK_PROMINENCE}
    assert (constants["psi_min"], constants["n_strata"], constants["nu_0"]) == (ebmg.PSI_MIN, ebmg.N_STRATA, ebmg.NU_0)
    assert str(ebmg.MIN_SILENT_BINS) in constants["silent_rule"] and "<=" in constants["silent_rule"]
    assert str(ebmg.M0_FALLBACK) in constants["m0"] and str(ebmg.MIN_NULL_Q99) in constants["m0"]
    assert v3["required_ablation"] == snap_adapter.ABLATION_TOOL and {snap_adapter.TOOL, snap_adapter.ABLATION_TOOL} <= set(ADAPTERS)
    assert ablation["role"] == "ablation_baseline" and ablation["excluded_from"] == ["holm_family", "min_N"]
    assert set(ADAPTERS) == set(tools)
    assert "S6 calibration pairs" in v3["null_parameters"]["never"]


def test_v3_is_unconfirmed_and_its_exposure_is_disclosed():
    v3, plan = CONTRACT["tools"]["SNAP-HiC-Diff"]["v3_ebmg_gls"], CONTRACT["v3_confirmation"]
    assert v3["chr19_exposure"]["status"].startswith("exposed") and "chr19" in CONTRACT["contract"]["prior_exposure_disclosure"]
    assert set(plan["gates"]) == {"cotton_null_calibration", "mouse_drad21_microc"}
    # The mouse gate cannot open while the contract knows no mouse Micro-C replicate pair.
    assert CONTRACT["background"]["pools"]["mouse_microc"]["tier"] == "FAIL"
    assert plan["gates"]["mouse_drad21_microc"]["status"].startswith("blocked")
    with (REPO / "config/confirmatory_null_pairs.tsv").open() as handle:
        roles = Counter(row["role"] for row in csv.DictReader(handle, delimiter="\t"))
    assert roles == {"calibration": 26, "tuning": 6}
    assert (REPO / v3["specification"]).is_file()


def test_the_contract_screen_matches_the_configuration():
    config = yaml.safe_load((REPO / "config/config.yaml").read_text())
    gate = CONTRACT["candidate_gate"]
    assert gate["knn_screen"]["values"] == config["candidate_screen"]
    assert gate["meltron"]["score_threshold"] == config["meltron"]["score_threshold"]
    assert gate["meltron"]["score_threshold"] == config["is_change"]["meltron_score_threshold"]


def test_every_external_matrix_is_registered_once(rows):
    """Compare with the manifest itself where the pinned version is available."""
    manifest = Path(EXTERNAL["manifest"])
    if not manifest.is_file() or kb.sha256(manifest) != EXTERNAL["manifest_sha256"]:
        pytest.skip("the pinned external manifest is not available here")
    with manifest.open() as handle:
        matrices = [r for r in csv.DictReader(handle, delimiter="\t") if r["file_path"].endswith(".mcool")]
    assert len(matrices) == EXTERNAL["mcool_files"] == 36

    registered = {row["library_ids"]: name for name, row in rows.items() if row["species"] != "cotton"}
    pools = {"mESC_RAD21_UT_pool": "mESC_RAD21_UT_pool", "mESC_RAD21_AID_pool": "mESC_RAD21_AID_pool"}
    matched, cis = set(), {}
    for record in matrices:
        stem = Path(record["file_path"]).name.split(".")[0]
        libraries_key = record["accession"].split("/")[-1].replace("+", ";")
        name = pools.get(stem) or registered[libraries_key]
        matched.add(name)
        depth = re.search(r"cis-only contacts (\d+), cis\+trans (\d+)", record["notes"])
        cis[name] = int(depth[1])
        assert cis[name] < int(depth[2])
    assert len(matched) == 36
    assert set(registered.values()) - matched == {"WT1", "SF1_del1"}  # downloaded before this manifest

    for pair in HUMAN["registered_pairs"]:
        cell, first, second = pair["id"].rsplit("_", 2)
        a, b = cis[f"{cell}_{first}"], cis[f"{cell}_{second}"]
        assert pair["cis_contacts_m"] == [round(a / 1e6, 1), round(b / 1e6, 1)]
        assert pair["cis_ratio"] == round(max(a, b) / min(a, b), 2)
    for pair in FLY["registered_pairs"]:
        a, b = (cis[sample] for sample in pair["samples"])
        assert pair["cis_contacts_m"] == [round(a / 1e6, 1), round(b / 1e6, 1)]
        assert pair["cis_ratio"] == round(max(a, b) / min(a, b), 2)
