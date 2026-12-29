"""Real domain CLIs on fixed neutral domains, including two upstream failure cases."""
import json
import shlex

import cooler
import numpy as np
import pandas as pd
import pytest

from benchmark import schema
from benchmark.adapters import base, diffdomain_adapter, diffdomain_isolate, hicdifferentialtad_adapter, neutral_tads
from benchmark.runner import Limits, ToolFailure, run_command
from synthetic_maps import bin_table


def domain_pair(tmp_path, counts, *, sparse=False):
    """Twelve 20 kb bins per TAD. Only A's second TAD can have an empty off-diagonal."""
    source = tmp_path / "source"
    source.mkdir()
    sizes = {chrom: n * 240_000 for chrom, n in counts.items()}
    bins = bin_table(sizes, 20_000).assign(weight=1.0)
    domains = bin_table(sizes, 240_000)
    i, j = np.triu_indices(len(bins))
    chrom = bins["chrom"].to_numpy()
    cis = chrom[i] == chrom[j]
    rng = np.random.default_rng(42)
    for label in "AB":
        pixels = pd.DataFrame({"bin1_id": i[cis], "bin2_id": j[cis],
                               "count": rng.integers(5, 50, cis.sum())})
        if sparse and label == "A":
            x, y = pixels["bin1_id"], pixels["bin2_id"]
            pixels = pixels[~((x >= 12) & (y < 24) & (y - x == 9))]
        uri = f"{source}/{label}.mcool::resolutions/20000"
        cooler.create_cooler(uri, bins, pixels, ordered=True)
        with cooler.Cooler(uri).open("r+") as group:  # cooler balance stores this; cooltools needs it
            group["bins/weight"].attrs["ignore_diags"] = 2
    return source, domains


def run_domains(adapter, source, a, b, monkeypatch):
    # Fix the caller input so that the sparse domain and the tiny chromosome are always tested.
    tads = {"A": a, "B": b, "union": neutral_tads.union(a, b)}
    monkeypatch.setattr(neutral_tads, "ensure", lambda context: tads)
    out = source.parent / "out"
    context = base.Context(source / "A.mcool", source / "B.mcool", "c", "null", out, cpus=4)
    before = base.snapshot(context.mcool.values())
    assert base.run_cell(adapter, context) == "success", context.log_path.read_text()[-2000:]
    assert base.snapshot(context.mcool.values()) == before
    stem = f"{adapter.TOOL}.c.null"
    metadata = json.loads((out / f"{stem}.parameters.json").read_text())
    results = schema.read_table(out / f"{stem}.unified_20kb.domain.tsv", "domain")
    return metadata, results


def test_diffdomain_isolates_only_the_empty_subdiagonal_and_corrects_once(tmp_path, monkeypatch):
    source, domains = domain_pair(tmp_path, {"chr1": 3}, sparse=True)
    meta, calls = run_domains(diffdomain_adapter, source, domains, domains, monkeypatch)
    params = meta["parameters"]
    assert params["failed_domains"] == 1 and params["total_domains"] == 3 and params["domains_with_p"] == 2
    assert params["tested_one_by_one"] and params["failed_domain_ids"] == ["chr1:240000-480000"]
    assert params["domains_without_p"] == 0
    status = schema.read_table(tmp_path / "out/DiffDomain.c.null.unified_20kb.domain_status.tsv")
    assert status["status"].tolist() == ["ok", "empty_subdiagonal_error", "ok"]
    assert status.loc[1, "domain_id"] == "chr1:240000-480000" and pd.isna(status.loc[1, "pvalue"])
    assert calls["domain_id"].tolist() == ["chr1:0-240000", "chr1:480000-720000"]
    ranked = calls.sort_values("pvalue")
    p1, p2 = ranked["pvalue"]
    assert 0 < p1 < p2 <= 1
    assert ranked["qvalue"].tolist() == pytest.approx([min(2 * p1, p2), p2])
    assert meta["commands"][0].startswith("diffdomain_py3 dvsd multiple ")
    assert "--hicnorm weight" in meta["commands"][0]


def test_domains_tested_one_by_one_give_the_numbers_of_the_command_line(tmp_path, monkeypatch):
    source, domains = domain_pair(tmp_path, {"chr1": 3})
    meta, _ = run_domains(diffdomain_adapter, source, domains, domains, monkeypatch)
    assert meta["parameters"]["tested_one_by_one"] is False and meta["parameters"]["failed_domains"] == 0
    status = schema.read_table(tmp_path / "out/DiffDomain.c.null.unified_20kb.domain_status.tsv")
    bed, output = tmp_path / "domains.bed", tmp_path / "isolated.tsv"
    domains.to_csv(bed, sep="\t", index=False)
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    for label in "AB":
        (scratch / f"{label}.mcool").symlink_to(source / f"{label}.mcool")
    run_command(["python", diffdomain_isolate.__file__, "A.mcool", "B.mcool", bed, output, 20000, "weight", 10, 0.5, 2],
                tmp_path / "isolated.log", Limits.from_contract(2), cwd=scratch)
    isolated = diffdomain_adapter.parse(output)
    for column in ("statistic", "pvalue", "n_bins"):
        assert isolated[column].to_numpy() == pytest.approx(status[column].to_numpy(), rel=1e-9)


def test_only_the_empty_diagonal_error_is_isolated(tmp_path):
    def normDiffbyMeanSD(values, **_):
        return np.max(values)

    def elsewhere(**_):
        return np.max([])

    row = diffdomain_isolate.run_one(("chr1", 0, 10), lambda **_: normDiffbyMeanSD([]))
    assert row[-1] == "empty_subdiagonal_error" and np.isnan(row[5])
    with pytest.raises(ValueError):
        diffdomain_isolate.run_one(("chr1", 0, 10), elsewhere)
    with pytest.raises(ValueError, match="other"):
        diffdomain_isolate.run_one(("chr1", 0, 10), lambda **_: (_ for _ in ()).throw(ValueError("other")))


EMPTY_ERROR = f"ValueError: {diffdomain_isolate.EMPTY_MESSAGE}\n"
EMPTY_FRAME = '  File "/env/diffdomain_py3/utils.py", line 272, in normDiffbyMeanSD\n'


@pytest.mark.parametrize("failure", [
    "OSError: disk full\n",
    '  File "/env/diffdomain_py3/utils.py", line 100, in elsewhere\n' + EMPTY_ERROR,
    EMPTY_FRAME + EMPTY_ERROR.rstrip() + " (different message)\n",
    EMPTY_FRAME + EMPTY_ERROR + "OSError: disk full\n",
], ids=["old_log", "other_function", "message_prefix", "other_final_error"])
def test_another_failure_of_diffdomain_is_not_retried(tmp_path, failure):
    class Context:
        log_path, scratch, cpus, calls = tmp_path / "log", tmp_path, 1, 0

        def run(self, command, cwd):
            self.calls += 1
            self.log_path.write_text(old + failure)
            raise ToolFailure("error", 1, "exit 1")

    # An empty-diagonal message of an earlier command in the same log must not trigger the second pass.
    old = EMPTY_FRAME + EMPTY_ERROR
    context = Context()
    context.log_path.write_text(old)
    with pytest.raises(ToolFailure):
        diffdomain_adapter.run_tool(context, tmp_path / "diffdomain.tsv")
    assert context.calls == 1


@pytest.mark.parametrize("problem", ["unknown_domain", "invalid_pvalue"])
def test_diffdomain_rejects_corrupt_rows_before_bh(problem):
    domains = bin_table({"chr1": 480_000}, 240_000)
    raw = domains.assign(statistic=2.0, pvalue=0.02)
    if problem == "unknown_domain":
        raw.loc[0, ["end", "pvalue"]] = [220_000, np.nan]
    else:
        raw.loc[0, "pvalue"] = -0.01
    with pytest.raises(ToolFailure):
        diffdomain_adapter.scored(raw, neutral_tads.union(domains, domains))


def test_hicdifferentialtad_keeps_every_domain_once_after_a_large_chromosome(tmp_path, monkeypatch):
    source, a = domain_pair(tmp_path, {"chr3R": 12, "chr4": 3})
    b = a.assign(end=a["end"] - 20_000)  # distinct intervals survive the shared A/B collapse
    meta, calls = run_domains(hicdifferentialtad_adapter, source, a, b, monkeypatch)
    commands = [shlex.split(cmd) for cmd in meta["commands"] if cmd.startswith("hicDifferentialTAD ")]
    assert len(commands) == 2
    for command in commands:
        flag = "-t" if "-t" in command else "--threads"
        assert command[command.index(flag) + 1] == "1"
    params = meta["parameters"]
    assert params["threads"] == 1 and params["thread_workaround"]
    assert params["tests"] == len(calls) == len(a) + len(b) == 30
    assert calls["domain_id"].is_unique
    assert set(calls["domain_id"]) == set(neutral_tads.union(a, b)["domain_id"])


@pytest.mark.parametrize("indices", [[0, 1], [0, 1, 1]], ids=["missing", "repeated"])
def test_hicdifferentialtad_rejects_incomplete_results(indices):
    domains = bin_table({"chr1": 720_000}, 240_000)
    with pytest.raises(ToolFailure, match="hicDifferentialTAD returned"):
        hicdifferentialtad_adapter.check_domains(domains.iloc[indices], domains, "A")
