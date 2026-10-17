"""Scientific acceptance is stricter than a generic array allclose."""
import json
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import benchmark_3dnetmod_staged
from benchmark_3dnetmod_staged import compare_diagnostic, compare_runs


def inventory(tmp_path, name, records):
    path = tmp_path / name
    path.mkdir()
    (path / "scientific.json").write_text(json.dumps({"records": records}))
    return path


def record(task, value, kind="exact"):
    return {"task": task, "value": value, "kind": kind}


def test_boundary_moving_one_bin_fails(tmp_path):
    reference = inventory(tmp_path, "R", [record("boundary", ["HC04_A06", 4000, 8000])])
    candidate = inventory(tmp_path, "N", [record("boundary", ["HC04_A06", 8000, 12000])])
    assert compare_runs(reference, candidate)["status"] == "FAIL"


def test_missing_window_group_fails_even_if_shared_files_match(tmp_path):
    reference = inventory(tmp_path, "R", [record(["A06", 1], [1]), record(["A06", 2], [2])])
    candidate = inventory(tmp_path, "N", [record(["A06", 1], [1])])
    report = compare_runs(reference, candidate)
    assert report["status"] == "FAIL"
    assert len(report["missing_tasks"]) == 1
    assert report["reference_tasks"] == 2 and report["candidate_tasks"] == 1


def test_exact_arrays_pass(tmp_path):
    reference = inventory(tmp_path, "R", [{"task": "matrix", "kind": "exact", "path": "matrix.npy", "format": "npy"}])
    candidate = inventory(tmp_path, "N", [{"task": "matrix", "kind": "exact", "path": "matrix.npy", "format": "npy"}])
    value = np.array([[0., -0., np.nan, np.inf, -np.inf]])
    np.save(reference / "matrix.npy", value)
    np.save(candidate / "matrix.npy", value)
    assert compare_runs(reference, candidate)["status"] == "EXACT_PASS"


def test_only_declared_diagnostics_allow_tolerance(tmp_path):
    reference = inventory(tmp_path, "R", [record("Q", [1.0], "diagnostic"), record("tads", [0, 4000])])
    candidate = inventory(tmp_path, "N", [record("Q", [1.0 + 1e-13], "diagnostic"), record("tads", [0, 4000])])
    assert compare_runs(reference, candidate)["status"] == "NUMERIC_TOLERANCE_PASS"
    (candidate / "scientific.json").write_text(json.dumps({"records": [
        record("Q", [1.0 + 1e-13], "diagnostic"), record("tads", [0, 8000])]}))
    assert compare_runs(reference, candidate)["status"] == "FAIL"


@pytest.mark.parametrize("left,right", [
    (np.array([np.nan, 1.]), np.array([1., np.nan])),
    (np.array([np.inf]), np.array([-np.inf])),
    (np.array([1.]), np.array([1.], dtype=np.float32)),
    (np.array([[1.]]), np.array([1.])),
    (np.array([4000]), np.array([8000])),
])
def test_nan_inf_shape_dtype_and_integer_changes_fail(left, right):
    assert compare_diagnostic(left, right) == "FAIL"


def test_community_renumbering_requires_explicit_community_kind(tmp_path):
    reference = inventory(tmp_path, "R", [record("Ci", [5, 5, 9, 5], "community")])
    candidate = inventory(tmp_path, "N", [record("Ci", [1, 1, 2, 1], "community")])
    assert compare_runs(reference, candidate)["status"] == "EXACT_PASS"
    (candidate / "scientific.json").write_text(json.dumps({"records": [record("Ci", [1, 2, 2, 1], "community")]}))
    assert compare_runs(reference, candidate)["status"] == "FAIL"
    reference_exact = inventory(tmp_path, "R-exact", [record("Ci", [5, 5, 9, 5])])
    candidate_exact = inventory(tmp_path, "N-exact", [record("Ci", [1, 1, 2, 1])])
    assert compare_runs(reference_exact, candidate_exact)["status"] == "FAIL"


def test_duplicate_or_extra_tasks_fail(tmp_path):
    reference = inventory(tmp_path, "R", [record("a", 1)])
    candidate = inventory(tmp_path, "N", [record("a", 1), record("a", 1)])
    assert compare_runs(reference, candidate)["duplicate_tasks"][1]
    assert compare_runs(reference, candidate)["status"] == "FAIL"
    (candidate / "scientific.json").write_text(json.dumps({"records": [record("a", 1), record("b", 2)]}))
    assert compare_runs(reference, candidate)["status"] == "FAIL"


def test_missing_record_artifact_fails(tmp_path):
    records = [{"task": "a", "path": "missing.npy", "format": "npy", "kind": "exact"}]
    reference = inventory(tmp_path, "R", records)
    candidate = inventory(tmp_path, "N", records)
    assert compare_runs(reference, candidate)["status"] == "FAIL"


def test_empty_inventory_cannot_pass(tmp_path):
    reference = inventory(tmp_path, "R", [])
    candidate = inventory(tmp_path, "N", [])
    assert compare_runs(reference, candidate)["status"] == "FAIL"


def test_diagnostic_change_does_not_relax_matrix_comparison(tmp_path):
    reference = inventory(tmp_path, "R", [record("input", [1.0])])
    candidate = inventory(tmp_path, "N", [record("input", [1.0 + 1e-13])])
    assert compare_runs(reference, candidate)["status"] == "FAIL"


def complete_coverage_fixture():
    """One original good window with max-gamma, GPS, MMCP and HSVM science."""
    chrom, group, window = "A06", "A06.1", "HiCA0600002"
    planned = dict(start=1, stop=2, first=1, last=2, number=2,
        region="HiCA06", logged="False", stride=1, overlap=0, qnorm="False", final_start=1)
    manifest = {"chrom_order": [chrom], "sample": "s", "tags": ["tag", "gps", "mmcp", "hsvm"],
                "reference_code_dir": str(Path(__file__).resolve().parents[2] / "scripts/python3_3dnetmod"),
                "settings": {"gamma_step": "0.1", "gamma_part": "1", "num_part": "2", "size_s1": "20000", "var_thresh1": "0"},
                "superregions": [{"id": group, "chrom": chrom, "windows": [planned]}]}
    rows = [record(name, "final") for name in ("tads.bed", "tads.bedpe", "boundaries.bed", "coverage")]
    rows += [record(["preprocess", group + "_s_tag" + suffix], "data")
             for suffix in ("final.bed", "finalpvalues.counts")]
    rows.append(record(["product", "MMCP", "unique_communities", "results_files", "Communities_" + group + "s_mmcp.txt"], window + "\t0.0\t1\tA06\t0\t12000\t1.0\t1.0\n"))
    def trace(phase, region, name, value, index=0, fields=()):
        task = ["trace", phase, chrom, region, name, index]
        if name in {"calculate_modularity", "assign_sorted_communities_gen_louvain"}:
            value.update(A={"shape": [2, 2]}, P={"shape": [2, 2]})
        rows.append(record(task, value))
        for field in fields:
            if field == "matrix":
                array = [[1, 2], [2, 1]]
            elif name == "assign_sorted_communities_gen_louvain":
                array = [1.0] * value["num_part"] if field == "Q" else [[1, 2]] * value["num_part"]
            else:
                array = 1.0 if field == "Q" else [1, 2]
            rows.append(record(task + [field], array, "diagnostic" if field == "Q" else "exact"))
        return task
    trace("preprocess", window, "__init__", {"window": planned}, fields=("matrix",))
    trace("find_bad_regions", "", "find_bad_regions", {"good_windows": [{window: group}], "bad_windows": [], "result": []})
    trace("find_max_gamma", "", "find_max_gamma", {"candidates": [[window, group]], "result": {"s": [.1]}})
    trace("determine_max_gamma_per_region", window, "determine_max_gamma_per_region", {"gamma_count": 1, "num_rand": 1})
    for index in range(2):
        parent = trace("determine_max_gamma_per_region", window, "calculate_modularity", {"gamma": 0., "seed": 123}, index, fields=("Ci", "Q"))
        trace("determine_max_gamma_per_region", window, "genlouvain", {"seed": 123, "parent_task": parent}, index, fields=("Ci", "Q"))
    trace("GPS", group, "GPS", {"superregion": group, "active_windows": [window], "max_gamma": 0.,
                                  "gammas": {window: [0.]}, "plateau_gammas": {window: [0.]}})
    trace("MMCP", group, "MMCP", {"superregion": group, "active_windows": [window], "consensus_windows": [window], "continuation": 0})
    trace("MMCP", window, "modularity_maximization", {"gammas": [0.], "seed_start": 0, "seed_end": 0, "num_part": 2})
    for phase, count in (("GPS", 1), ("MMCP", 2)):
        parent = trace(phase, window, "assign_sorted_communities_gen_louvain",
            {"gamma": 0., "seeds": [10, 20], "num_part": count, "seed_start": 0, "seed_end": count % 2}, fields=("Ci", "Q"))
        for index in range(count):
            trace(phase, window, "genlouvain", {"seed": [10, 20][index], "parent_task": parent}, index, fields=("Ci", "Q"))
    import hashlib
    block = np.asarray([[1, 2], [1, 2]])
    trace("MMCP", window, "consensus_partition", {"result": [{"0.0": [1, 2]}, window],
        "level_blocks": {"0.0": {"shape": list(block.shape), "dtype": str(block.dtype), "sha256": hashlib.sha256(block.tobytes()).hexdigest()}}})
    community = {"region": window, "gamma": "0.0", "number": "1", "chr": "A06", "start": "0", "end": "12000", "left_var": 1.0, "right_var": 1.0}
    trace("HSVM", "", "HSVM", {"result": None, "superregions": [group], "community_input": {group: {window: [community]}},
        "sizes": [20000], "variance_settings": [0], "final_communities": {"20000": []}, "variance_distributions": {"20000": []},
        "var_thresholds": {"20000": 0}, "thresholded_communities": {"20000": []}, "total_merged_communities": []})
    rows.extend([
        record(["product", "HSVM", "variance_thresholds", "Variance_thresholds_A06s_hsvm.txt"], "#thresholds\n0\t20000\t0\t0\n"),
        record(["product", "HSVM", "variance_thresholded_communities", "unmerged", "Communities_A06s_hsvm.txt"], "#communities\n"),
        record(["product", "HSVM", "variance_thresholded_communities", "merged", "Merged_Communities_A06s_hsvm.txt"], "#merged\n")])
    return manifest, rows


def test_complete_coverage_requires_original_plan_and_every_stage():
    from benchmark_3dnetmod_staged import scientific_coverage
    manifest, rows = complete_coverage_fixture()
    coverage = scientific_coverage(rows, manifest)
    assert coverage["complete"], coverage["errors"]
    assert len(coverage["required_tasks"]) == len(rows)


@pytest.mark.parametrize("omitted", ["__init__", "find_bad_regions", "find_max_gamma",
    "determine_max_gamma_per_region", "calculate_modularity", "GPS", "MMCP",
    "modularity_maximization", "assign_sorted_communities_gen_louvain", "genlouvain",
    "consensus_partition", "HSVM"])
def test_matching_incomplete_science_cannot_authorize_timing(tmp_path, omitted):
    from benchmark_3dnetmod_staged import scientific_coverage, _science_validation_complete
    manifest, rows = complete_coverage_fixture()
    rows = [row for row in rows if not (isinstance(row["task"], list) and row["task"][0] == "trace" and row["task"][4] == omitted)]
    left, right = inventory(tmp_path, "R", rows), inventory(tmp_path, "N", rows)
    comparison = compare_runs(left, right)
    assert comparison["status"] == "EXACT_PASS"  # Equality alone is insufficient.
    comparison["coverage_contracts"] = [scientific_coverage(rows, manifest)] * 2
    assert not _science_validation_complete(comparison)


def test_missing_gamma_seed_repeat_or_array_fails_coverage():
    from benchmark_3dnetmod_staged import scientific_coverage
    manifest, rows = complete_coverage_fixture()
    missing_seed = [row for row in rows if not (isinstance(row["task"], list) and row["task"][:2] == ["trace", "MMCP"] and row["task"][4:6] == ["genlouvain", 1])]
    assert not scientific_coverage(missing_seed, manifest)["complete"]
    missing_array = [row for row in rows if not (isinstance(row["task"], list) and row["task"][-1] == "Ci")]
    assert not scientific_coverage(missing_array, manifest)["complete"]
    for row in rows:
        if isinstance(row["task"], list) and row["task"][4:5] == ["GPS"]:
            row["value"]["gammas"] = {}
    assert not scientific_coverage(rows, manifest)["complete"]


def test_old_any_trace_gate_does_not_approve_partial_science():
    from benchmark_3dnetmod_staged import _science_validation_complete
    names = ["tads.bed", "tads.bedpe", "boundaries.bed", "coverage", ["preprocess", "one"], ["trace", "qc"]]
    assert not _science_validation_complete({"status": "EXACT_PASS", "comparisons": [{"task": name} for name in names]})


@pytest.mark.parametrize("fault", ["max-gamma-values", "max-gamma-repeat", "consensus-level",
    "consensus-block", "unplanned-group", "hsvm-population", "hsvm-nested-population",
    "hsvm-stratum", "gps-window-population", "mmcp-window-population", "partition-rows"])
def test_internally_incomplete_equal_outcomes_fail_original_contract(tmp_path, fault):
    from benchmark_3dnetmod_staged import scientific_coverage
    manifest, rows = complete_coverage_fixture()
    def observed(name):
        return [row for row in rows if isinstance(row["task"], list) and len(row["task"]) == 6 and row["task"][4] == name]
    if fault == "max-gamma-values":
        for row in observed("calculate_modularity"):
            row["value"]["gamma"] = .3
    elif fault == "max-gamma-repeat":
        observed("calculate_modularity")[1]["value"]["gamma"] = .1
    elif fault == "consensus-level":
        observed("consensus_partition")[0]["value"]["result"][0] = {"2": [1, 2]}
    elif fault == "consensus-block":
        observed("consensus_partition")[0]["value"]["level_blocks"]["0.0"]["shape"] = [1, 2]
    elif fault == "unplanned-group":
        next(row for row in rows if isinstance(row["task"], list) and row["task"][:3] == ["product", "MMCP", "unique_communities"])["task"][-1] = "Communities_A06.999s_mmcp.txt"
    elif fault == "hsvm-population":
        observed("HSVM")[0]["value"].update(community_input={}, superregions=[])
    elif fault == "hsvm-nested-population":
        observed("HSVM")[0]["value"]["community_input"]["A06.1"] = {}
    elif fault == "hsvm-stratum":
        observed("HSVM")[0]["value"]["variance_distributions"] = {}
    elif fault == "gps-window-population":
        observed("GPS")[0]["value"]["active_windows"] = []
    elif fault == "mmcp-window-population":
        observed("MMCP")[0]["value"]["active_windows"] = []
    elif fault == "partition-rows":
        next(row for row in rows if isinstance(row["task"], list) and row["task"][:2] == ["trace", "MMCP"] and row["task"][4] == "assign_sorted_communities_gen_louvain" and row["task"][-1] == "Ci")["value"] = [[1, 2]]
    assert compare_runs(inventory(tmp_path, "R", rows), inventory(tmp_path, "N", rows))["status"] == "EXACT_PASS"
    coverage = scientific_coverage(rows, manifest)
    assert not coverage["complete"], fault
    assert coverage["errors"]


@pytest.mark.parametrize("category", ["variance_thresholds", "unmerged", "merged"])
def test_each_original_hsvm_diagnostic_product_is_required(category):
    from benchmark_3dnetmod_staged import scientific_coverage
    manifest, rows = complete_coverage_fixture()
    rows = [row for row in rows if not (isinstance(row["task"], list) and row["task"][:2] == ["product", "HSVM"] and category in row["task"])]
    assert not scientific_coverage(rows, manifest)["complete"]


def test_present_empty_community_product_requires_original_empty_hsvm_outcomes():
    from benchmark_3dnetmod_staged import scientific_coverage
    manifest, rows = complete_coverage_fixture()
    for row in rows:
        if isinstance(row["task"], list) and row["task"][:3] == ["product", "MMCP", "unique_communities"]:
            row["value"] = "#empty original group\n"
        if isinstance(row["task"], list) and len(row["task"]) == 6 and row["task"][4] == "HSVM":
            row["value"].update(community_input={}, superregions=[])
    coverage = scientific_coverage(rows, manifest)
    assert coverage["complete"], coverage["errors"]


def test_inline_and_file_record_cannot_hide_missing_artifacts(tmp_path):
    rows = [dict(record("tads.bed", "same"), path="missing.bed", format="bytes", sha256="dummy")]
    result = compare_runs(inventory(tmp_path, "R", rows), inventory(tmp_path, "N", rows))
    assert result["status"] == "FAIL"
    assert "mix inline" in result["first_divergence"]["reason"]


# --- Per-chromosome sharding -------------------------------------------------
# Shapes below are copied from the pilot inventory, not simplified: task[0] is
# the record kind, so the chromosome has to be extracted per kind.

def sharded_arms(tmp_path, reference_records, candidate_records=None):
    candidate_records = reference_records if candidate_records is None else candidate_records
    reference = inventory(tmp_path, "R", reference_records)
    candidate = inventory(tmp_path, "N", candidate_records)
    return reference, candidate


def sharded_fixture(chrom="HC04_A06", *, global_products=True):
    """One record of every kind the production inventory actually emits.

    An arm carries the four whole-genome products once, not once per chromosome,
    so a multi-chromosome fixture opts out of them after the first chromosome.
    """
    rows = [
        # trace: chromosome at index 2 for all seven sub-kinds.
        record(["trace", "GPS", chrom, "HiC" + chrom + "00039", "genlouvain", 76], {"seed": 1}),
        record(["trace", "preprocess", chrom, "HiC" + chrom + "00045", "__init__", 0], {"window": {}}),
        record(["trace", "find_max_gamma", chrom, "", "find_max_gamma", 0], {"candidates": []}),
        record(["trace", "find_bad_regions", chrom, "", "find_bad_regions", 0], {"good_windows": []}),
        record(["trace", "HSVM", chrom, "", "HSVM", 0], {"sizes": []}),
        # product: chromosome only inside the filename, glued or delimited.
        record(["product", "GPS", "bad_region_removal",
                "bad_region_genomic_coords_H1394_150_final_" + chrom + ".txt"], "products"),
        record(["product", "HSVM", "variance_thresholded_communities", "merged",
                "Merged_Communities_" + chrom + "H1394_150_final.txt"], "merged"),
        record(["product", "MMCP", "consensus_filtered_files",
                "Consensus_filtered_HiC" + chrom + "00002_0d25fcbd48fc384e_gamma_3.1.csv"], "consensus"),
        # preprocess: leading token of the filename, zero-padded superregion.
        record(["preprocess", chrom + ".10_H1394_150_final.bed"], "bed"),
        record(["preprocess", chrom + "_H1394_150_finalpvalues.counts"], "counts"),
    ]
    if global_products:
        # final products: no chromosome anywhere, so they are whole-genome.
        rows += [record("tads.bed", "tads"), record("tads.bedpe", "bedpe"),
                 record("boundaries.bed", "boundaries"),
                 record("coverage", {"chrom_order": [chrom]})]
    return rows


def sharded_arm(*chroms):
    """One arm's inventory: per-chromosome records plus one whole-genome block."""
    rows = [row for chrom in chroms for row in sharded_fixture(chrom, global_products=False)]
    return rows + sharded_fixture(chroms[0], global_products=True)[-4:]


def test_sharded_comparison_writes_one_file_per_chromosome_and_sums(tmp_path):
    records_a = sharded_fixture("HC04_D01", global_products=False)
    records_b = sharded_fixture("HC04_D02", global_products=False)
    arm = sharded_arm("HC04_D01", "HC04_D02")
    reference, candidate = sharded_arms(tmp_path, arm)
    summary = benchmark_3dnetmod_staged.compare_sharded(
        reference, candidate, tmp_path / "shards", ["HC04_D01", "HC04_D02"])
    assert summary["status"] == "EXACT_PASS"
    assert summary["total_reference_tasks"] == len(arm)
    assert summary["total_candidate_tasks"] == len(arm)
    assert (tmp_path / "shards" / "comparison-HC04_D01.json").is_file()
    assert (tmp_path / "shards" / "comparison-HC04_D02.json").is_file()
    assert (tmp_path / "shards" / "comparison-global.json").is_file()
    assert (tmp_path / "shards" / "comparison-summary.json").is_file()
    per_shard = json.loads((tmp_path / "shards" / "comparison-summary.json").read_text())
    assert per_shard["shards"]["HC04_D01"]["reference_tasks"] == len(records_a)
    assert per_shard["shards"]["HC04_D02"]["reference_tasks"] == len(records_b)
    assert per_shard["shards"][benchmark_3dnetmod_staged.SHARD_GLOBAL]["reference_tasks"] == 4


def test_shard_keys_are_disjoint_and_cover_every_record(tmp_path):
    # Every record must land in exactly one shard; a dropped one is a false green.
    records = sharded_arm("HC04_A06", "HC04_A10")
    buckets = {}
    for row in records:
        buckets.setdefault(
            benchmark_3dnetmod_staged.record_shard(row, {"HC04_A06", "HC04_A10"}), []).append(row)
    assigned = [row for rows in buckets.values() for row in rows]
    assert len(assigned) == len(records)
    assert sorted(map(json.dumps, assigned)) == sorted(map(json.dumps, records))
    assert set(buckets) == {"HC04_A06", "HC04_A10", benchmark_3dnetmod_staged.SHARD_GLOBAL}
    summary = benchmark_3dnetmod_staged.compare_sharded(
        *sharded_arms(tmp_path, records), tmp_path / "shards")
    assert sorted(summary["shards"]) == sorted(buckets)
    assert sum(item["reference_tasks"] for item in summary["shards"].values()) == len(records)


@pytest.mark.parametrize("task,expected", [
    (["trace", "GPS", "HC04_A06", "HiCHC04_A0600039", "genlouvain", 76], "HC04_A06"),
    (["trace", "MMCP", "HC04_A07", "HiCHC04_A0700008", "genlouvain", 311, "Q"], "HC04_A07"),
    # chromosome-scoped sub-kinds keep task[3] empty; the chromosome is still task[2]
    (["trace", "HSVM", "HC04_A07", "", "HSVM", 0], "HC04_A07"),
    (["trace", "find_max_gamma", "HC04_A06", "", "find_max_gamma", 0], "HC04_A06"),
    (["trace", "find_bad_regions", "HC04_A10", "", "find_bad_regions", 0], "HC04_A10"),
])
def test_trace_records_shard_on_the_chromosome_not_the_kind(task, expected):
    assert benchmark_3dnetmod_staged.record_shard(
        {"task": task}, {"HC04_A06", "HC04_A07", "HC04_A10"}) == expected


@pytest.mark.parametrize("task,expected", [
    (["product", "GPS", "bad_region_removal",
      "bad_region_genomic_coords_H1394_150_True_0.9_False_HC04_A06.txt"], "HC04_A06"),
    (["product", "HSVM", "variance_thresholded_communities", "merged",
      "Merged_Communities_HC04_A07H1394_150_True_0.9_False.txt"], "HC04_A07"),
    (["product", "MMCP", "consensus_filtered_files",
      "Consensus_filtered_HiCHC04_A0600002_0d25fcbd48fc384e_gamma_3.1.csv"], "HC04_A06"),
    (["preprocess", "HC04_A06.10_H1394_150_final.bed"], "HC04_A06"),
    (["preprocess", "HC04_A07_H1394_150_finalpvalues.counts"], "HC04_A07"),
])
def test_filename_records_shard_on_their_chromosome_token(task, expected):
    assert benchmark_3dnetmod_staged.record_shard({"task": task}, {"HC04_A06", "HC04_A07"}) == expected


@pytest.mark.parametrize("task", ["tads.bed", "tads.bedpe", "boundaries.bed", "coverage",
                                  ["t", "tads.bed"], ["b", "boundaries.bed"], ["c", "coverage"]])
def test_whole_genome_products_shard_into_global(task):
    assert benchmark_3dnetmod_staged.record_shard(
        {"task": task}, {"HC04_A06"}) == benchmark_3dnetmod_staged.SHARD_GLOBAL


@pytest.mark.parametrize("task", [
    ["preprocess", "unlabelled_final.bed"],           # no chromosome token at all
    ["product", "GPS", "bad_region_removal", "regions.txt"],
    ["trace", "GPS", "", "HiC00039", "genlouvain", 0],  # empty chromosome
    ["trace", "GPS", "HC99_Z99", "HiCZ", "genlouvain", 0],  # not a requested chromosome
    ["unheard_of_kind", "x"],                          # unknown kind
    "some_unlisted_global",                            # unlisted bare name
    [],
])
def test_unparseable_records_raise_instead_of_falling_into_global(task):
    with pytest.raises(ValueError):
        benchmark_3dnetmod_staged.record_shard({"task": task}, {"HC04_A06"})


def test_ambiguous_filename_raises(tmp_path):
    # Two different chromosomes named in one filename must not pick a winner.
    with pytest.raises(ValueError, match="several chromosomes"):
        benchmark_3dnetmod_staged.record_shard(
            {"task": ["preprocess", "HC04_A06_HC04_A07_final.bed"]}, {"HC04_A06", "HC04_A07"})


def test_chromosome_present_on_one_side_only_yields_a_failing_shard(tmp_path):
    shared = sharded_arm("HC04_A06")
    both = sharded_arm("HC04_A06", "HC04_A07")
    reference, candidate = sharded_arms(tmp_path, shared, both)
    summary = benchmark_3dnetmod_staged.compare_sharded(
        reference, candidate, tmp_path / "shards", ["HC04_A06", "HC04_A07"])
    assert summary["status"] == "FAIL"
    assert summary["shards"]["HC04_A06"]["status"] == "EXACT_PASS"
    assert summary["shards"]["HC04_A07"]["status"] == "MISSING"
    report = json.loads((tmp_path / "shards" / "comparison-HC04_A07.json").read_text())
    assert report["missing_from"] == ["reference"]
    # The total still accounts for both sides, so nothing was silently dropped.
    assert summary["total_reference_tasks"] == len(shared)
    assert summary["total_candidate_tasks"] == len(both)


def test_planned_chromosome_absent_from_both_arms_is_reported_not_skipped(tmp_path):
    records = sharded_arm("HC04_A06")
    summary = benchmark_3dnetmod_staged.compare_sharded(
        *sharded_arms(tmp_path, records), tmp_path / "shards", ["HC04_A06", "HC04_A99"])
    assert summary["shards"]["HC04_A99"]["status"] == "MISSING"
    assert summary["status"] == "FAIL"


def test_shards_differing_within_one_chromosome_fail_only_that_shard(tmp_path):
    reference_records = sharded_arm("HC04_A06", "HC04_A07")
    changed = [dict(row) for row in reference_records]
    index = next(i for i, row in enumerate(changed) if row["task"][:3] == ["trace", "GPS", "HC04_A07"])
    changed[index] = dict(changed[index], value={"seed": 999})
    summary = benchmark_3dnetmod_staged.compare_sharded(
        *sharded_arms(tmp_path, reference_records, changed), tmp_path / "shards", ["HC04_A06", "HC04_A07"])
    assert summary["status"] == "FAIL"
    assert summary["shards"]["HC04_A06"]["status"] == "EXACT_PASS"
    assert summary["shards"]["HC04_A07"]["status"] == "FAIL"


def test_a_longer_chromosome_name_wins_over_the_prefix_it_extends():
    # Genome names may share a prefix; the more specific one must win rather
    # than making every such filename ambiguous.
    task = ["preprocess", "HC04_A06B_H1394_150_final.bed"]
    assert benchmark_3dnetmod_staged.record_shard(
        {"task": task}, {"HC04_A06", "HC04_A06B"}) == "HC04_A06B"
    assert benchmark_3dnetmod_staged.record_shard(
        {"task": ["preprocess", "HC04_A06_H1394_150_final.bed"]},
        {"HC04_A06", "HC04_A06B"}) == "HC04_A06"


def test_reserved_global_name_cannot_be_requested_as_a_chromosome(tmp_path):
    # "global" is the whole-genome shard, so a chromosome of that name would
    # collide with it and its records would be silently mixed with tads.bed.
    records = sharded_arm("HC04_A06")
    with pytest.raises(ValueError, match="reserved for whole-genome"):
        benchmark_3dnetmod_staged.compare_sharded(
            *sharded_arms(tmp_path, records), tmp_path / "shards", ["HC04_A06", "global"])


@pytest.mark.parametrize("name,expected", [
    # A five-digit superregion number glued straight onto the chromosome ends it.
    ("HiCHC04_A0600028_x.txt", "HC04_A06"),
    ("HC04_A0612345_x.txt", "HC04_A06"),
    ("Merged_Communities_HC04_A06H1394_150_final.txt", "HC04_A06"),
])
def test_five_digit_superregion_number_ends_the_chromosome_token(name, expected):
    assert benchmark_3dnetmod_staged._chromosome_from_name(
        name, {"HC04_A06"}) == expected


@pytest.mark.parametrize("name", [
    "HiCHC04_A060028_x.txt",    # four digits: still inside the token, not a boundary
    "HC04_A061234_x.txt",
    "HC04_A06123456.txt",       # six digits: not a region number either
])
def test_a_non_region_digit_run_does_not_end_the_chromosome_token(name):
    with pytest.raises(ValueError, match="names no known chromosome"):
        benchmark_3dnetmod_staged._chromosome_from_name(name, {"HC04_A06"})


@pytest.mark.parametrize("payload", [None, 7, ["tads.bed"], {"tads.bed": 1}])
def test_non_string_whole_genome_payload_raises_value_error_not_type_error(payload):
    with pytest.raises(ValueError):
        benchmark_3dnetmod_staged.record_shard({"task": ["t", payload]}, {"HC04_A06"})


def test_stale_shard_sweep_keeps_the_summary_it_is_about_to_replace(tmp_path, monkeypatch):
    # The sweep's wildcard also matches the summary file. If this run dies before
    # rewriting it, the previous summary must still be there: a failed
    # comparison must not leave the shard directory without any summary at all.
    shards = tmp_path / "shards"
    shards.mkdir()
    (shards / "comparison-HC04_OLD.json").write_text("{}")
    (shards / "comparison-summary.json").write_text("{\"status\": \"EXACT_PASS\"}")
    real_write, calls = benchmark_3dnetmod_staged.write_json, []

    def write_then_fail(path, payload):
        calls.append(Path(path).name)
        if Path(path).name == benchmark_3dnetmod_staged.SHARD_SUMMARY_FILE:
            raise OSError("simulated failure writing the summary")
        return real_write(path, payload)

    monkeypatch.setattr(benchmark_3dnetmod_staged, "write_json", write_then_fail)
    with pytest.raises(OSError, match="simulated failure"):
        benchmark_3dnetmod_staged.compare_sharded(
            *sharded_arms(tmp_path, sharded_arm("HC04_A06")), shards, ["HC04_A06"])
    assert calls[-1] == benchmark_3dnetmod_staged.SHARD_SUMMARY_FILE
    # The stale per-chromosome shard was swept; the previous summary survived.
    assert not (shards / "comparison-HC04_OLD.json").exists()
    assert json.loads((shards / "comparison-summary.json").read_text()) == {"status": "EXACT_PASS"}


def test_stale_shard_sweep_runs_to_completion(tmp_path):
    shards = tmp_path / "shards"
    shards.mkdir()
    (shards / "comparison-HC04_OLD.json").write_text("{}")
    benchmark_3dnetmod_staged.compare_sharded(
        *sharded_arms(tmp_path, sharded_arm("HC04_A06")), shards, ["HC04_A06"])
    assert sorted(p.name for p in shards.glob("comparison-*.json")) == [
        "comparison-HC04_A06.json", "comparison-global.json", "comparison-summary.json"]
