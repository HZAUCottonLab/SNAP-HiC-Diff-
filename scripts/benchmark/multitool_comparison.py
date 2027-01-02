"""Wave 34. Join frozen summaries only. See docs/benchmark/multitool_comparison.md."""
import argparse
import csv
import json
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("root", type=Path, help="Existing outputs directory, never a run directory")
parser.add_argument("--out", type=Path, help="New directory only")
args = parser.parse_args()
root = args.root.resolve()
out = (args.out or root / "multitool_comparison_v1").resolve()
if out.exists() or out.is_relative_to(root) and out.parent != root:
    parser.error("Use a new directory outside the archives")

B, K, A, P, F = "RAD21", "RAD21_KNN", "cotton", "chr19", "fly"
M, C, H, U = "Nora", "Nora_CHESS", "K562", "HAP1"
V, D = "SNAP_v2", "SNAP_v3.1"
TOOLS = [V, D, "cooltools_delta_BS", "cooltools_delta_IS", "cooltools_delta_IS_4kb",
         "TADCompare", "DiffDomain", "hicDifferentialTAD", "CHESS"]
S1, S2, N = "call_rep1", "call_rep2", "null"
NA = "NA"
confirm, pilot = root / "confirm_v1_1_6", root / "pilot_v1_1_3"
r = root / "v3_1_human_v1_2_3/gate_R"
u = root / "v3_1_human_v1_2_4/gate_U1"
m = root / "v3_1_u2_mouse_v1_2_3/primary_deep/gate_U2"
c = root / "v3_2_dev_v1_3_0/gate_U2/chess"
aux = root / "v3_1_u2_mouse_v1_2_1/aux_lowdepth/gate_U2/aux_status.json"
old = {B: (confirm / "gate_b_human/evaluation_gn", "human_gn"),
       K: (confirm / "gate_b_human/evaluation", "human_knn"),
       A: (confirm / "gate_a_cotton/evaluation", "cotton"),
       P: (pilot / "evaluation/human", "human"), F: (pilot / "evaluation/fly", "fly")}
provenance, cells, metrics, panels, gaps, costs = {}, {}, {}, [], [], []


def rel(path):
    return str(path.relative_to(root))


def read(path):
    return json.loads(path.read_text())


def register(path, contract, commit=None):
    if commit is None:
        obj = read(path)
        assert not obj["uncommitted_changes"]
        commit = obj["commit"]
    provenance[path.parent] = dict(contract=contract, commit=commit, provenance=rel(path))


register(confirm / "code_provenance.json", "1.1.7")
register(pilot / "PILOT_SUMMARY.md", "1.1.3", (pilot / "PILOT_SUMMARY.md").read_text().split("`")[1])
for folder, version in [(r.parent, "1.2.3"), (m.parent, "1.2.3"), (u.parent, "1.2.4"),
                        (aux.parents[2], "1.2.2"), (c.parents[1], "1.3.0")]:
    register(folder / "code_provenance.json", version)
assert read(u.parent / "CODE_PROVENANCE.json")["upstream_commit"] == provenance[r.parent]["commit"]


def source(path, loc=""):
    meta = next(v for base, v in provenance.items() if path.is_relative_to(base))
    return dict(source=rel(path), locator=loc, **meta)


def rows(path):
    with path.open() as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        for row in reader:
            yield str(reader.line_num), row


def name(dataset, raw):
    if raw == "SNAP-HiC-Diff":
        return V if dataset in (F, P) else "v3_ebmg"
    return {"SNAP-HiC-Diff_v2": V, "SNAP-HiC-Diff_1D": "v3_1d",
            "v2": V, "v3_1_1d": D}.get(raw, raw)


def key(ds, tool, split):
    role = {V: "official", D: "development", "v3_ebmg": "historical",
            "v3_1d": "historical"}.get(tool, "comparator")
    return dict(dataset=ds, tool=tool, role=role, split=split)


def put(k, metric, value, path, loc, ci=None, note=""):
    assert (k, metric) not in metrics, (k, metric)
    metrics[k, metric] = dict(**key(*k), metric=metric, value=value,
                              low=(ci or {}).get("ci_low", NA), high=(ci or {}).get("ci_high", NA),
                              note=note, **source(path, loc))


def outcomes(ds, path, snap=None):
    for i, x in rows(path):
        if x["track"] != "unified_20kb":
            continue
        t = snap if snap and x["tool"] == "SNAP-HiC-Diff" else name(ds, x["tool"])
        k = ds, t, x["split"]
        assert k not in cells, k
        status = "complete" if x["outcome"] == "success" else "tool failed"
        cells[k] = dict(**key(*k), status=status, reason=x["reason"], version=x["tool_version"],
                        comparison=x["comparison"], **source(path, i))
        for field in ["wall_seconds", "cpu_seconds", "peak_rss_gb"]:
            if float(x[field] or 0) > 0:
                put(k, field, x[field], path, i)


def ratio(a, b):
    return float(a) / float(b) if a != NA and b != NA and float(b) else NA


def gap_rows(ds, path, modern=False):
    for i, x in rows(path):
        if x["operating_point"] != ("default" if modern else "unfiltered"):
            continue
        if not modern and (x["kind"] != "boundary" or x["universe"] != "tool_evaluable"):
            continue
        if x["tier"] == NA:
            continue
        k = (x["split"], D, N) if ds == "U1" else (ds, D if modern else name(ds, x["tool"]), x["split"])
        flank = str(int(float(x["flank_bp"])))
        domain = x.get("domain", x.get("universe"))
        shares = {f"{f}_share": ratio(x[f], x["n_queries"]) for f in ("observed", "expected")}
        gaps.append(dict(**key(*k), **{f: x[f] for f in ("track", "tier", "n_queries", "observed",
                         "expected", "obs_exp", "obs_exp_ci_low", "obs_exp_ci_high")}, **shares,
                         flank_bp=flank, universe=domain, judged=x.get("judged", NA),
                         verdict=x.get("verdict", NA), **source(path, i)))
        if x["tier"] == "G1_4_union" and x["track"] == "unified_20kb" and domain != "v3_1d":
            for field, value in shares.items():
                put(k, f"{field}_{flank}", value, path, i, note="count/n_queries")
            put(k, "OE_" + flank, x["obs_exp"], path, i,
                {f: x["obs_exp_" + f] for f in ("ci_low", "ci_high")}, domain)


def ata(ds, directory, mode="boundary"):
    files = {p.name for p in directory.iterdir()}
    for file in sorted(f for f in files if f.endswith(".scale.tsv")):
        prefix = file.removesuffix(".scale.tsv")
        tool, split, op = prefix.split(".", 2)
        k = ds, name(ds, tool), split
        path = directory / file
        scales = {x["panel"]: x["n"] for _, x in rows(path) if x["matrix"] == "A"}
        counts = dict(lost=scales["weakened"], gained=scales["strengthened"], all_n=scales["all calls"])
        assets = {ext: rel(directory / (prefix + "." + ext)) if prefix + "." + ext in files else NA
                  for ext in ("pileup.npz", "pdf")}
        panels.append(dict(**key(*k), mode=mode, op=op, **counts, **assets, **source(path, "matrix=A")))
        if mode == "boundary" and op == ("top_25" if ds in (P, F) else "top_200"):
            for field, panel in zip(counts, ["weakened", "strengthened", "all calls"]):
                put(k, op + "_" + field, counts[field], path, "matrix=A/panel=" + panel)
            summary = directory / (prefix + ".summary.tsv")
            for i, x in rows(summary):
                if x["metric"] == "E_minus_background":
                    put(k, op + "_ATA", x["value"], summary, i, x, "matched n=" + x["n"])
                    put(k, op + "_matched_n", x["n"], summary, i)


for ds, (ev, arm) in old.items():
    outcomes(ds, ev / "outcomes.tsv")
    for mode in ("boundary", "domain"):
        ata(ds, ev / "ata" / mode, mode)
    for filename in ["operating_sets", "E1_null", "E2_peaks", "coverage"]:
        path = ev / (filename + ".tsv")
        if filename == "coverage":
            path = ev.parents[1] / "summary" / (arm + ".summary.tsv")
        if not path.exists():
            continue
        for i, x in rows(path):
            if x.get("track", "unified_20kb") != "unified_20kb":
                continue
            k = ds, name(ds, x["tool"]), x.get("split", N)
            if filename == "operating_sets" and x["operating_point"] in ("unfiltered", "equal_fpr_0.001"):
                field = "default" if x["operating_point"] == "unfiltered" else "FPR001"
                put(k, field, x["n"], path, i, note="ineligible" if x.get("ineligible") == "True" else "")
            elif filename == "E1_null":
                for field in ("evaluable", "FDP_null", "threshold_0.001", "eligible_0.001"):
                    put(k, field, x[field], path, i)
            elif filename == "E2_peaks" and x["metric"] == "A1_auprc":
                put(k, "legacy_AP", x["value"], path, i)
            elif filename == "coverage" and x["metric"] == "callable_fraction":
                put(k, "coverage", x["value"], path, i, note="n=" + x["n"])
    if ds != A:
        gap_rows(ds, ev / "E4_gap.tsv")
    if ds in (B, K):
        path = confirm / "summary" / (arm + ".E4_fail_rule.tsv")
        for i, x in rows(path):
            if x["track"] == "unified_20kb" and x["operating_point"] == "unfiltered":
                put((ds, name(ds, x["tool"]), x["split"]), "E4_fails", x["gap_fails"], path, i)
    if ds in (B, K, A):
        path = confirm / "summary" / ("E3_two_fold.knn.tsv" if ds == K else "E3_two_fold.gn.tsv")
        for i, x in rows(path):
            if (x["gate"], x["mode"], x["operating_point"]) == ("A" if ds == A else "B", "boundary", "top_200"):
                put((ds, name(ds, x["tool"]), "both"), "paired_folds_ATA", x["value"], path, i, x, x["note"])

for ds, gate, splits in [(B, r, [S1, S2, N]), ("U1", u, [H, U]), (M, m, [S1, N])]:
    ev = gate / "evaluation"
    gap_rows(ds, ev / "gap_enrichment.tsv", True)
    if ds != "U1":
        ata(ds, ev / "ata")
    for split in splits:
        run = gate / "runs" / split
        if ds == M:
            outcomes(M, run / "main/calls/outcomes.tsv", D)
            outcomes(M, run / "v2/calls/outcomes.tsv", V)
            outcomes(C, c / split / "outcomes.tsv")
        else:
            outcomes(split if gate == u else ds, run / "calls/outcomes.tsv", D)
            path = gate / "calls/v3_1_1d" / split / "calls_20kb.ebmg.json"
            put((split, D, N) if gate == u else (ds, D, split), "default",
                read(path)["default_calls"], path, "default_calls")
    path = (gate if ds == M else ev) / "verdict.tsv"
    for i, x in rows(path):
        detail, check = json.loads(x["detail"]), x["check"]
        split = x.get("split", detail.get("split", N))
        k = (split, D, N) if gate == u else (ds, D, split)
        if check in ("R4", "null_call_rate"):
            put(k, "FDP_null", detail["value"], path, i, detail, x["verdict"])
            put(k, "evaluable", detail["units"], path, i)
        elif check in ("R6", "retention"):
            put(k, "retention", detail["eligible_over_evaluable_20kb"], path, i)
        elif check in ("R2", "R3"):
            for raw in ("v3_1_1d", "v2", "v3_1d"):
                if check == "R2" or raw == "v3_1_1d":
                    put((B, name(B, raw), split), "AP" if check == "R2" else "FPR001",
                        detail[raw], path, i + "/" + raw)
            if check == "R2":
                put(k, "legacy_AP", detail["A1_auprc_legacy"]["v3_1_1d"], path, i + "/A1_auprc_legacy/v3_1_1d")
            else:
                put(k, "threshold_0.001", detail["threshold_v3_1_1d"], path, i + "/threshold_v3_1_1d")
        elif check == "R5":
            put(k, "gap_gate", x["verdict"], path, i)
        elif check in ("R7", "R7 per fold, report only", "top_200_ATA"):
            put((ds, D, split if ds == B else S1), "ATA_minus_v2", detail["value"], path, i, detail)

path = m / "evaluation/tools.tsv"
for i, x in rows(path):
    t = name(M, x["tool"])
    for field, col in [("AP", "A1_auprc"), ("legacy_AP", "A1_auprc_legacy"),
                       ("default", "default_calls"), ("FPR001", "equal_fpr_0.001_calls")]:
        put((M, t, S1), field, x[col], path, i)
    put((M, t, N), "default", x["null_default_calls"], path, i)
    if t != D:
        put((M, t, N), "evaluable", x["null_units"], path, i)
        put((M, t, N), "FDP_null", ratio(x["null_default_calls"], x["null_units"]), path, i,
            note="E1 null_default_calls/null_units")

path = c.parent / "evaluation/checks.tsv"
for i, x in rows(path):
    if x["arm"] == "CHESS" and x["check"] == "outcome":
        detail = json.loads(x["detail"])
        for field, col in [("default", "default_calls"), ("evaluable", "units"),
                           ("FDP_null", "null_call_rate"), ("AP", "A1_auprc")]:
            if col in detail:
                put((C, "CHESS", x["split"]), field, detail[col], path, i, note="report only")

for archive in (pilot, confirm):
    path = archive / "summary/snap_pipeline_cost.tsv"
    for i, x in rows(path):
        costs.append(dict(**x, **source(path, i)))

path = confirm / "summary/S6_loo_pairs.tsv"
s6 = [dict(**x, **source(path, i)) for i, x in rows(path)]

for ds in (B, K, A, P, F, M, C, H, U):
    tools = ["CHESS"] if ds == C else [t for t in TOOLS if ds != K or t != D]
    for tool in tools:
        for split in ([S1, S2, N, "null_lowdepth"] if ds == M else [S1, S2, N]):
            k = ds, tool, split
            if k in cells:
                continue
            blocked = ds == M and split in (S2, "null_lowdepth")
            reason = ("aux_lowdepth NAN_WEIGHT_GROWTH, no auxiliary calls" if blocked else
                      "null-only design" if ds in (H, U) and split != N else
                      "report only" if ds == C else "no comparable result")
            if ds == A and tool == D:
                blocked, reason = True, "cotton pending_mainline_qc, L134 discordant"
            src = source(aux, "failures") if ds == M and blocked else {}
            if ds == A and blocked:
                src = dict(source="replicate_identity_qc_v1/accession_verdicts.tsv", locator="L134",
                           contract="QC only", commit=read(root / "replicate_identity_qc_v1/provenance.json")["code"]["commit"],
                           provenance="replicate_identity_qc_v1/provenance.json")
            cells[k] = dict(**key(*k), status="blocked by QC" if blocked else "missing", reason=reason, **src)

wide = {}
for k, cell in cells.items():
    ds, t, split = k
    if cell["role"] == "historical" or split == "null_lowdepth":
        continue
    w = wide.setdefault((ds, t), dict(dataset=ds, tool=t, role=cell["role"]))
    tag = {S1: "r1", S2: "r2", N: "null"}[split]
    w[tag + "_status"] = cell["status"]
    for field in ["default", "FPR001", "coverage", "retention", "OE_0", "OE_20000", "OE_40000",
                  "observed_share_0", "expected_share_0", "wall_seconds", "peak_rss_gb"] + (
            ["FDP_null", "evaluable"] if split == N else
            ["AP", "legacy_AP", "top_200_ATA", "top_200_all_n", "top_25_ATA"]):
        w[tag + "_" + field] = metrics.get((k, field), {}).get("value", NA)
    w["two_fold_ATA"] = metrics.get(((ds, t, "both"), "paired_folds_ATA"), {}).get("value", NA)
    w["replicate_agreement"] = NA

for table, records in [("long", metrics.values()), ("inventory", cells.values())]:
    links = {}
    for line, row in enumerate(records, 2):
        group = row["dataset"], row["tool"]
        if group in wide:
            links.setdefault(group, []).append(str(line))
            if "commit" in row:
                wide[group].setdefault("versions", set()).add(row["contract"] + "@" + row["commit"])
    for group, w in wide.items():
        w[table + "_lines"] = ",".join(links.get(group, [])) or NA

compact = []
for w in wide.values():
    w["versions"] = "|".join(sorted(w.get("versions", []))) or NA
    row = {field: w[field] for field in ("dataset", "tool", "role")}
    for field in ("status", "default", "FPR001", "legacy_AP", "AP", "top_200_ATA", "OE_0", "coverage"):
        row[field + "_r1_r2"] = "/".join(str(w[tag + "_" + field]) for tag in ("r1", "r2"))
    for field in ("null_status", "null_default", "null_evaluable", "null_FDP_null", "two_fold_ATA",
                  "long_lines", "inventory_lines", "versions"):
        row[field] = w[field]
    # Preserve the audited strings except for the decimal suffix on integer counts.
    for col in ("default_r1_r2", "FPR001_r1_r2", "null_default", "null_evaluable"):
        row[col] = "/".join(part.removesuffix(".0") for part in str(row[col]).split("/"))
    compact.append(row)

assert all(p["pileup.npz"] != NA and p["pdf"] != NA for p in panels)
assert all(k in cells or k[2] == "both" for k, _ in metrics)
assert all(len(v["commit"]) == 40 for v in provenance.values())
assert all((k, "default") in metrics for k, x in cells.items() if x["status"] == "complete")
out.mkdir()
for table, records in [("inventory", cells.values()), ("long", metrics.values()), ("wide", wide.values()),
                       ("ata", panels), ("gap", gaps), ("pipeline_cost", costs),
                       ("compact", compact), ("s6", s6)]:
    fields = list(dict.fromkeys(field for record in records for field in record))
    with (out / (table + ".tsv")).open("x") as stream:
        writer = csv.DictWriter(stream, fields, delimiter="\t", lineterminator="\n", restval=NA)
        writer.writeheader()
        writer.writerows(records)
    print(table, len(records))
