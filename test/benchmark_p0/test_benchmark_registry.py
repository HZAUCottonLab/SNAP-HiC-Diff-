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
    assert counts == {"cotton": 373, "human": 18, "mouse": 12, "drosophila": 16}
    units = {species: {row["exclusion_unit"] for row in rows.values() if row["species"] == species}
             for species in counts}
    assert units["human"] == {"GM12878", "IMR90", "K562", "HFFc6", "HAP1", "HCT116"}
    assert units["mouse"] == {"dCTCF", "dRAD21", "G1E-ER4_earlyG1", "G1E-ER4_midG1", "G1E-ER4_lateG1"}
    assert CONTRACT["background"]["exclusion_map"]["registered"] == counts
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


def test_the_contract_and_the_specification_are_both_v1_4_0():
    from benchmark.contract import SUPPORTED_VERSION
    text = (REPO / "docs/benchmark/p0_bugfix_and_background_spec.md").read_text()
    assert CONTRACT["contract"]["version"] == CONTRACT["changelog"][-1]["version"] == SUPPORTED_VERSION == "1.4.0"
    assert "- 版本：1.4.0" in text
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
    import ebmg_v31_caller as v31
    import ebmg_v32_caller as v32
    from benchmark.adapters import snap_adapter
    from benchmark.run_pilot import ADAPTERS
    tools = CONTRACT["tools"]
    snap, ablation = tools["SNAP-HiC-Diff"], tools["SNAP-HiC-Diff_1D"]
    assert set(ebmg.CALLER_MODES) == {"v2_region_percentile", "v3_ebmg_gls"}          # v3.1 and v3.2 have their own modules
    assert (v31.CALLER_V31, v32.CALLER_V32) == ("v3_1_1d", "v3_2_adaptive")
    assert set(snap["caller_modes"]) - {"rule"} == {*ebmg.CALLER_MODES, v31.CALLER_V31, v32.CALLER_V32}
    modes = {name: mode for name, mode in snap["caller_modes"].items() if name != "rule"}
    assert [name for name, mode in modes.items() if mode["status"] == "default"] == [ebmg.CALLER_V2]
    assert snap["caller_modes"][v32.CALLER_V32]["status"] == "candidate, unconfirmed"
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
    v3 = CONTRACT["tools"]["SNAP-HiC-Diff"]["v3_ebmg_gls"]
    assert v3["chr19_exposure"]["status"].startswith("exposed") and "chr19" in CONTRACT["contract"]["prior_exposure_disclosure"]
    assert CONTRACT["tools"]["SNAP-HiC-Diff"]["caller_modes"]["v3_ebmg_gls"]["status"] == "candidate, unconfirmed"
    assert (REPO / v3["specification"]).is_file()


def test_v1_1_6_confirmation_gates_are_locked(rows):
    plan = CONTRACT["v3_confirmation"]
    cotton, human = plan["gate_A"], plan["gate_B"]
    assert plan["status"].startswith("locked") and set(cotton["checks"]) == {"A1", "A2"} and set(human["checks"]) == {"B1", "B2", "B3"}
    with (REPO / "config/confirmatory_null_pairs.tsv").open() as handle:
        pairs = list(csv.DictReader(handle, delimiter="\t"))
    assert Counter(row["role"] for row in pairs) == {"calibration": 26, "tuning": 6}
    left = [row for row in pairs if row["role"] == "calibration" and rows[row["sample_a"]]["exclusion_unit"] not in ("H1398", "L134")]
    assert len(left) == 24 and cotton["calibration"].startswith("24 ")
    # chr19 shaped v3, so it must stay out; the null comes from other cell lines that reach the common depth.
    assert set(human["chromosomes"]) == {f"chr{n}" for n in range(1, 23)} - {"chr19"} and len(human["chromosomes"]) == 21
    assert human["independence"] == "within_experiment_held_out_chromosomes"
    known = {pair["id"]: pair for pair in HUMAN["registered_pairs"]}
    chosen = [known[name] for name in human["null_parameters_from"]]
    assert len({pair["exclusion_unit"] for pair in chosen}) == 3 and "HCT116" not in {pair["exclusion_unit"] for pair in chosen}
    assert all(min(pair["cis_contacts_m"]) * 1e6 >= human["D_star_human_cis_contacts"] == 300_000_000 for pair in chosen)
    assert human["null_pair"] == HUMAN["hct116_null_pair"]["id"]
    replace, keep = plan["decision_rules"]["replace_v2"], plan["decision_rules"]["keep_psi"]
    assert replace["thresholds"] == {"min_call_gain": 0.50, "min_auprc_gain": 0.03, "e3_margin": -0.05}
    assert keep["thresholds"] == {"min_call_gain": 0.20, "min_auprc_change": -0.01, "e3_margin": -0.05}
    assert keep["per_fold_thresholds"] == {"min_call_gain": 0.0, "min_auprc_change": -0.02}
    folds = plan["fold_aggregation"]
    assert "open_before_first_run" not in plan and folds["folds"] == ["call_rep1", "call_rep2"]
    assert folds["replace_v2_and_B2"].startswith("Per fold") and folds["keep_psi_ii"].startswith("Two-fold mean")
    assert "0.03 in each fold" in human["checks"]["B2"] and "two-fold mean" in folds["E3"]
    assert keep["otherwise"].startswith("gate_mode 1d_only") and "does not block" in plan["external_replication"]["role"]


def test_v1_2_0_locks_the_plan_of_v3_1():
    snap, plan = CONTRACT["tools"]["SNAP-HiC-Diff"], CONTRACT["v3_1_validation"]
    v31, human = snap["v3_1_1d"], CONTRACT["v3_confirmation"]["gate_B"]
    assert snap["caller_modes"]["v3_1_1d"]["status"] == "candidate, unconfirmed" and (REPO / v31["specification"]).is_file()
    # No cotton list is locked, and the spike of a sample may not shape the caller.
    cotton = plan["cotton"]
    assert cotton["status"] == "pending_mainline_qc"
    assert cotton["pending"] == {"calibration_pairs": 24, "tuning_pairs": 6, "confirmation_comparison": "H1398_vs_L134"}
    assert "capping a score" in cotton["forbidden"] and "L319" in cotton["forbidden"] and "90.10" in cotton["forbidden"]
    # Every tool takes top_K from its default calls, and one unit counts once.
    assert v31["top_k_source"].startswith("called_default")
    assert v31["default_call"]["deduplication"] == ["chrom", "bin_20kb"]
    assert "never reads called_default" in CONTRACT["candidate_gate"]["locus_level_confirmation"]["called_default_isolation"]
    limits = plan["pair_qc"]["limits"]
    assert limits.pop("status").startswith("locked")
    assert limits == {"max_decay_log2": 0.65, "max_cis_fraction_difference": 0.20, "max_one_sided_mask_fraction": 0.05}
    # U2 is one chromosome that was fixed beforehand; its null and U1 share nothing with the query.
    assert plan["gate_U2"]["chromosomes"] == ["chr2"] and plan["null_call_rate"]["max"] == 0.010
    registered = {pair["id"]: pair["exclusion_unit"] for pair in HUMAN["registered_pairs"]}
    tuning = {registered[name] for name in human["null_parameters_from"]}
    assert not tuning & {registered[name] for name in plan["gate_U1"]["pairs"]}
    depths = {pair["id"]: min(pair["cis_contacts_m"]) for pair in HUMAN["registered_pairs"]}
    assert all(depths[name] * 1e6 >= plan["gate_U1"]["cis_contacts"] for name in plan["gate_U1"]["pairs"])
    assert "S6" in plan["gate_R"] and "v3.2" in plan["gate_R"]["S6"]


def test_the_human_tuning_table_is_the_null_of_gate_b(rows):
    from locus_fdr import read_null_pairs
    gate = CONTRACT["v3_confirmation"]["gate_B"]
    table = read_null_pairs(REPO / gate["null_pairs_table"], kb.read_sample_units(TABLE))
    assert list(table["pair_id"]) == gate["null_parameters_from"] and set(table["role"]) == {"tuning"}
    known = {pair["id"]: pair for pair in HUMAN["registered_pairs"]}
    for row in table.itertuples():
        assert libraries(rows[row.sample_a]) == known[row.pair_id]["a"]
        assert libraries(rows[row.sample_b]) == known[row.pair_id]["b"]


def test_the_mouse_tuning_table_and_waiver_are_those_of_gate_u2(rows):
    from locus_fdr import read_null_pairs
    gate = CONTRACT["v3_1_validation"]["gate_U2"]
    table = read_null_pairs(REPO / gate["null_pairs_table"], kb.read_sample_units(TABLE))
    assert list(table["pair_id"]) == gate["null_parameters_from"] and set(table["role"]) == {"tuning"}
    assert sorted(table["unit"]) == sorted(gate["tuning_units"]["exclusion_units"])
    waiver = gate["cross_protocol_waiver"]
    arms = {name: arm for name, arm in gate["arms"].items() if isinstance(arm, dict)}      # the rest are its reasons in words
    assert set(arms) == {"primary_deep", "aux_lowdepth"}
    queries = {s for arm in arms.values() for pair in arm["queries"].values() for s in pair}
    assert {rows[s]["protocol"] for s in (*table["sample_a"], *table["sample_b"])} == {waiver["from"]} == {"in situ Hi-C"}
    assert {rows[s]["protocol"] for s in queries} == {waiver["to"]} == {"Dilution Hi-C"}
    assert {rows[s]["exclusion_unit"] for s in queries} == {"dCTCF"}
    for name, own in gate["accessions"].items():
        assert [libraries(rows[f"{name}_bio{n}"]) for n in (1, 2)] == [[own["bio1"]], [own["bio2"]]]
    assert [name for name, arm in arms.items() if arm["decides_the_gate"]] == ["primary_deep"]


def test_v1_2_1_was_ratified_before_any_v31_result():
    record = CONTRACT["contract"]["amendment_policy"]["ratification_v1_2_1"]
    assert "43881009" in record["state_when_ratified"] and "43880545" in record["state_when_ratified"]
    qc = CONTRACT["v3_1_validation"]["pair_qc"]
    assert qc["contact_metric"] == "ice_balanced" and "null" in qc["enforced_on"]
    balanced = [own[1] for own in qc["audit"]["decay_log2_raw_to_balanced"].values()]
    assert len(balanced) == 4 and max(balanced) == 0.5820 <= qc["limits"]["max_decay_log2"]


def test_v1_2_2_was_ratified_before_any_v31_result():
    record, plan = CONTRACT["contract"]["amendment_policy"]["ratification_v1_2_2"], CONTRACT["v3_1_validation"]
    assert "e1125" in record["approver"] and "no null_params.v3_1.json" in record["state_when_ratified"]
    assert "主判据改为无坐标偏倚的同分并列平均精度并保留历史旧列对照" in record["decisions_verbatim"][0]
    assert "v1.2.2" in plan["status"]


def test_v1_2_3_was_ratified_before_any_v31_result():
    record, plan = CONTRACT["contract"]["amendment_policy"]["ratification_v1_2_3"], CONTRACT["v3_1_validation"]
    assert "e1308" in record["approver"] and "No null_params.v3_1.json" in record["state_when_ratified"]
    assert "先把最大迭代数提至 5000" in record["decisions_verbatim"][1] and record["thresholds"].startswith("none")
    assert len(record["decisions_verbatim"]) == 3 and plan["gate_U2"]["background_check"]["mode"] == "global_null"


def test_v1_2_3_locks_match_the_drivers():
    from benchmark import v31_human as v31, v31_u2_mouse as u2
    plan = CONTRACT["v3_1_validation"]
    ice, aux = plan["gate_U1"]["ice"], plan["gate_U2"]["arms"]["aux_lowdepth"]["disposition"]
    assert ice["max_iters"] == v31.U1_MAX_ITERS == 5000 and tuple(ice["excludable"]) == v31.U1_EXCLUDABLE
    assert ice["preflight_cases"] == ["/".join(case) for case in v31.U1_CASES]
    assert v31.U1_PREFLIGHT in ice["record"] and u2.PREFLIGHT in plan["gate_U2"]["preflight"]["record"]
    assert (aux["status"], aux["rerun"]) == ("qc_blocked", False) and "NAN_WEIGHT_GROWTH" in u2.QC_ERRORS
    folders = CONTRACT["contract"]["amendment_policy"]["ratification_v1_2_3"]["changes"]["output_folders"]
    assert all(root.relative_to(u2.PROJECT).as_posix() in folders for root in (v31.OUTPUTS / "v3_1_human_v1_2_3", u2.DEFAULT_ROOT))


def test_v1_2_4_registers_the_last_two_jobs_of_u1_before_unblinding():
    from benchmark import v31_human as v31, v31_resume as resume, v31_u2_mouse as u2
    record = CONTRACT["contract"]["amendment_policy"]["ratification_v1_2_4"]
    assert "补传开关后仅重跑人类外部零对照剩余两步" in record["decisions_verbatim"][0] and record["thresholds"].startswith("none")
    assert "Nobody had opened a verdict" in record["not_opened"] and resume.COMMIT in record["state_when_ratified"]
    changes, project = record["changes"], u2.PROJECT
    assert v31.DEFAULT_ROOT.relative_to(project).as_posix() in changes["output_folder"]
    assert changes["reuse"]["gate_U2_primary_deep"] == f"{u2.DEFAULT_ROOT.relative_to(project).as_posix()}/primary_deep"
    text = (REPO / "docs/benchmark/DECISIONS.md").read_text()
    assert all(name in text for name in (resume.COMMIT, resume.TABLE, resume.RECORD, "只提交两个作业"))
    assert all(f"`{rule}` {count} 个" in text for rule, count in resume.PLAN.items())


def test_the_contract_and_the_code_register_the_same_waiver():
    from ebmg_v31_caller import WAIVERS
    own = CONTRACT["v3_1_validation"]["gate_U2"]["cross_protocol_waiver"]
    assert WAIVERS == {own["id"]: {"species": own["species"], "tuning_protocols": [own["from"]], "target_protocol": own["to"]}}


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
    assert set(registered.values()) - matched == {
        "WT1", "SF1_del1",                        # downloaded before this manifest
        "mESC_CTCF_auxin2d_bio1", "mESC_CTCF_auxin2d_bio2",      # gate U2, downloaded after it
        *(f"G1E-ER4_{phase}_bio{n}" for phase in ("earlyG1", "midG1", "lateG1") for n in (1, 2))}

    for pair in HUMAN["registered_pairs"]:
        cell, first, second = pair["id"].rsplit("_", 2)
        a, b = cis[f"{cell}_{first}"], cis[f"{cell}_{second}"]
        assert pair["cis_contacts_m"] == [round(a / 1e6, 1), round(b / 1e6, 1)]
        assert pair["cis_ratio"] == round(max(a, b) / min(a, b), 2)
    for pair in FLY["registered_pairs"]:
        a, b = (cis[sample] for sample in pair["samples"])
        assert pair["cis_contacts_m"] == [round(a / 1e6, 1), round(b / 1e6, 1)]
        assert pair["cis_ratio"] == round(max(a, b) / min(a, b), 2)
