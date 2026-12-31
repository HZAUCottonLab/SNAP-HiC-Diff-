"""Regressions for transitive candidate unions larger than the dense plot limit."""
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

import cooler
import numpy as np
import pandas as pd
import pytest

from test_plot_is_change_loci import write_config, write_tracks, SCALES, recovered_primary_row

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import plot_is_change_loci as p


def plan(region_end, event_start, event_end, boundary=None, chrom_end=200_000_000):
    region = pd.Series(dict(region_id=1, chrom="chr1", region_start=0, region_end=region_end))
    events = pd.DataFrame([dict(event_start=event_start, event_end=event_end, summit=event_start)])
    handles = {"chr1": SimpleNamespace(chromsizes={"chr1": chrom_end})}
    return p.plan_plot_intervals(region, events, SimpleNamespace(resolution_bp=4000, context_bp=300000),
                                 handles, handles, "A", "B", boundary)


def test_large_candidate_focuses_actual_locus_and_both_boundary_endpoints():
    boundary = pd.DataFrame([dict(event_span_start=4_000_000, event_span_end=5_508_000)])
    scope, intervals = plan(16_380_000, 5_000_000, 5_004_000, boundary)
    assert scope == "locus_context"
    assert intervals == [(3_700_000, 5_808_000)]


def test_small_region_keeps_original_context():
    assert plan(600000, 400000, 404000) == ("candidate_context", [(0, 900000)])


@pytest.mark.parametrize("length", [8_004_000, 16_380_000, 120_000_000])
def test_genuinely_broad_event_is_fully_covered_without_dense_overallocation(length):
    scope, intervals = plan(length, 0, length)
    assert scope == "locus_context_tiled"
    assert intervals[0][0] == 0 and intervals[-1][1] == length + 300000
    for start, end in intervals:
        assert start % 4000 == end % 4000 == 0
        assert 0 < (end-start)//4000 <= p.MAX_CONTACT_MATRIX_BINS
    for left, right in zip(intervals, intervals[1:]):
        assert right[0] < left[1]  # overlap preserves local boundary context


def test_terminal_focus_is_clipped_to_common_chromosome_extent():
    scope, intervals = plan(10_294_631, 10_000_000, 10_004_000, chrom_end=10_294_631)
    assert intervals == [(9_700_000, 10_292_000)]


@pytest.mark.parametrize("annotated", [False, True])
def test_real_cli_handles_large_candidate_and_records_actual_sample_labels(tmp_path, recovered_primary_row, annotated):
    config = write_config(tmp_path)
    n = 2600
    starts = np.arange(n)*4000
    bins = pd.DataFrame(dict(chrom="chr1", start=starts, end=starts+4000, weight=1.0))
    pixels = pd.DataFrame(dict(bin1_id=np.arange(n), bin2_id=np.arange(n), count=20))
    for sample in ("A", "B"):
        cooler.create_cooler(str(tmp_path/f"{sample}_iced.cool"), bins, pixels, ordered=True)
        pd.DataFrame([( "chr1", start, scale, 1.0) for scale in SCALES for start in starts],
                     columns=["chrom", "viewpoint", "IS_distance", "IS"]).to_csv(tmp_path/f"{sample}.tsv", sep="\t", index=False)
    row = dict(recovered_primary_row, event_start=5_000_000, event_end=5_004_000, summit=5_000_000)
    extra = []
    if annotated:
        row.update({c: "" for c in p.ANNOTATION_COLUMNS})
        row.update(boundary_event_id="e1", position_state="shifted", strength_state="not_applicable",
                   is_consistency_state="bidirectional_shift_support", evidence_tier="high")
        event = {c: "" for c in p.BOUNDARY_EVENT_COLUMNS}
        event.update(boundary_event_id="e1", position_state="shifted", a_start=4_800_000, a_end=4_808_000,
                     b_start=5_500_000, b_end=5_508_000, event_span_start=4_800_000, event_span_end=5_508_000)
        pd.DataFrame([event]).to_csv(tmp_path/"boundary.tsv", sep="\t", index=False)
        extra = ["--boundary-events", str(tmp_path/"boundary.tsv")]
    pd.DataFrame([row]).to_csv(tmp_path/"primary.tsv", sep="\t", index=False)
    pd.DataFrame([dict(region_id=1, chrom="chr1", region_start=0, region_end=n*4000)]).to_csv(tmp_path/"regions.tsv", sep="\t", index=False)
    result = subprocess.run([sys.executable, str(Path(p.__file__)), "--primary", str(tmp_path/"primary.tsv"),
        "--candidate-regions", str(tmp_path/"regions.tsv"), "--is-a", str(tmp_path/"A.tsv"), "--is-b", str(tmp_path/"B.tsv"),
        "--cool-a", str(tmp_path/"A_iced.cool"), "--cool-b", str(tmp_path/"B_iced.cool"),
        "--sample-a", "Actual_A", "--sample-b", "Actual_B", "--config", str(config),
        "--outdir", str(tmp_path/"plots"), "--manifest", str(tmp_path/"manifest.tsv"), *extra], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    manifest = pd.read_csv(tmp_path/"manifest.tsv", sep="\t")
    assert len(manifest) == 1
    output = manifest.iloc[0]
    assert (output.sample_a, output.sample_b) == ("Actual_A", "Actual_B")
    assert (output.candidate_start, output.candidate_end) == (0, n*4000)
    assert output.plot_start <= (4_800_000 if annotated else 5_000_000)
    assert output.plot_end >= (5_508_000 if annotated else 5_004_000)
    assert output.plot_end-output.plot_start <= 8_000_000
    assert output.plot_scope == "locus_context"
    assert Path(output.plot_path).read_bytes().startswith(b"\x89PNG\r\n\x1a\n")


def test_main_paginates_broad_event_and_publishes_every_png(tmp_path, monkeypatch, recovered_primary_row):
    config = write_config(tmp_path)
    write_tracks(tmp_path)
    row = dict(recovered_primary_row, event_start=0, event_end=640000, is_change_type="broad_shift", summit=np.nan)
    pd.DataFrame([row]).to_csv(tmp_path/"primary.tsv", sep="\t", index=False)
    pd.DataFrame([dict(region_id=1, chrom="chr1", region_start=0, region_end=640000)]).to_csv(tmp_path/"regions.tsv", sep="\t", index=False)
    monkeypatch.setattr(p, "MAX_CONTACT_MATRIX_BINS", 64)
    monkeypatch.setattr(sys, "argv", ["plot_is_change_loci.py", "--primary", str(tmp_path/"primary.tsv"),
        "--candidate-regions", str(tmp_path/"regions.tsv"), "--is-a", str(tmp_path/"is_a.tsv"), "--is-b", str(tmp_path/"is_b.tsv"),
        "--cool-a", str(tmp_path/"a_iced.cool"), "--cool-b", str(tmp_path/"b_iced.cool"),
        "--config", str(config), "--outdir", str(tmp_path/"plots"), "--manifest", str(tmp_path/"manifest.tsv")])
    p.main()
    m = pd.read_csv(tmp_path/"manifest.tsv", sep="\t")
    assert len(m) == 3
    assert m.plot_scope.eq("locus_context_tiled").all()
    assert m.plot_part.tolist() == [1, 2, 3] and m.plot_parts.eq(3).all()
    assert m.plot_start.iloc[0] == 0 and m.plot_end.iloc[-1] == 640000
    assert m.plot_path.is_unique and all(Path(path).is_file() for path in m.plot_path)
    assert (m.plot_end-m.plot_start).le(64*4000).all()
