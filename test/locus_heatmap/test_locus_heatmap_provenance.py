"""Scientific provenance gates for individual boundary rendering."""
from pathlib import Path
import sys
import subprocess
import json
import os
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
import plot_locus_heatmap as plotter
import plot_aggregate_loci as aggregate_plotter
import verify_locus_heatmap_provenance as provenance
from is_boundary_io import UNIFIED_BOUNDARY_COLUMNS, BOUNDARY_EVENT_COLUMNS, read_unified_boundaries
from is_boundary_point_state import attach_point_state, BoundaryIndex, POINT_BOUNDARY_COLUMNS, POINT_STATE_COLUMNS
from boundary_strength_state import blank_state
import yaml


def test_individual_boundaries_are_not_event_envelopes():
    frame = pd.DataFrame({'chrom': ['HC04_A01'] * 2,
                          'start': [1112000, 1200000], 'end': [1136000, 1216000]})
    assert plotter.boundary_spans(frame, 'HC04_A01', 820000, 1424000) == [
        (1112000, 1136000), (1200000, 1216000)]
    assert plotter.boundary_spans(frame, 'HC04_A01', 1136000, 1200000) == []


def test_missing_provenance_module():
    import verify_locus_heatmap_provenance as provenance
    assert callable(provenance.validate_report)


def test_verifier_and_downstream_validators_bind_real_unified_outputs(tmp_path):
    """Exercise recovery, both consumers, and a changed-downstream counterexample."""
    import cooler
    from is_boundary_unification import unify_boundaries
    from unify_tad_boundaries import _attach_eligibility, _mcool_metadata, _settings

    repo = tmp_path / "repo"
    (repo / "data").mkdir(parents=True)
    from locus_heatmap_workflow import effective_heatmap_config
    source = repo / "source"
    boundaries = source / "tad_boundaries"
    events = source / "tad_boundary_events"
    loci = source / "multiscale" / "r4000" / "A_vs_B" / "is_change"
    boundaries.mkdir(parents=True)
    events.mkdir(parents=True)
    loci.mkdir(parents=True)

    bins = pd.DataFrame({"chrom": ["chr1"] * 4,
                         "start": [0, 4000, 8000, 12000],
                         "end": [4000, 8000, 12000, 16000],
                         "weight": [1.0] * 4})
    pixels = pd.DataFrame({"bin1_id": [0, 1, 2, 3],
                          "bin2_id": [0, 1, 2, 3],
                          "count": [1, 1, 1, 1]})
    mcools = {}
    for sample in ("A", "B"):
        path = repo / f"{sample}.mcool"
        cooler.create_cooler(f"{path}::/resolutions/4000", bins, pixels,
                             dtypes={"count": "int32"})
        mcools[sample] = path
    manifest = repo / "data" / "manifest_mcool.tsv"
    pd.DataFrame({"sample_id": ["A", "B"],
                  "cool_uri": [str(mcools["A"]), str(mcools["B"])]}).to_csv(
                      manifest, sep="\t", index=False)

    config = yaml.safe_load((Path(__file__).resolve().parents[2] /
                             "config/config.yaml").read_text())
    report = events / "A_vs_B.checked.json"
    config.update(outdir=str(source), chroms=["chr1"], manifest=str(manifest),
                  locus_heatmap_pairs_file=str(repo / "pairs.yaml"),
                  locus_heatmap_provenance_report=str(events / "{comparison}.checked.json"))
    config["tad"]["badregionfilter"] = False
    (repo / "pairs.yaml").write_text(
        "comparisons:\n- {name: A_vs_B, sample_a: A, sample_b: B}\n")
    effective = effective_heatmap_config(config, "A_vs_B", resolve_tracks=False)
    config_path = repo / "effective_config.json"
    config_path.write_text(json.dumps(effective))

    bed = "chr1\t4000\t8000\tinput1\t4000\t1\t1\n"
    for sample in ("A", "B"):
        for signal in ("raw", "balanced"):
            (boundaries / f"{sample}.multires.{signal}.boundaries.bed").write_text(bed)
    pd.DataFrame({"metric": ["jitter_threshold_bp"], "value": [12000]}).to_csv(
        events / "A_vs_B.matching_qc.tsv", sep="\t", index=False)
    _, settings, _ = _settings(config_path)
    order, sizes, mcool_bins = _mcool_metadata(mcools["A"], settings.base_bin_bp)
    expected = {}
    for sample in ("A", "B"):
        frame_by_signal = {}
        for signal in ("raw", "balanced"):
            frame = provenance.read_multires_boundaries(
                boundaries / f"{sample}.multires.{signal}.boundaries.bed", signal)
            frame_by_signal[signal] = _attach_eligibility(
                frame, sizes, mcool_bins, [], settings.base_bin_bp).assign(sample=sample)
        unified = unify_boundaries(frame_by_signal["raw"], frame_by_signal["balanced"],
                                   settings.match_tie_tolerance_bp, chrom_order=order)
        out = boundaries / f"{sample}.multires.unified.boundaries.tsv"
        provenance.atomic_write_tsv(unified, out, UNIFIED_BOUNDARY_COLUMNS)
        expected[sample] = out

    sources = provenance.source_paths(source, "A_vs_B", 4000)
    tables = [read_unified_boundaries(expected[sample]) for sample in ("A", "B")]
    template = pd.DataFrame([dict(comparison="A_vs_B", region_id="r1", chrom="chr1",
        event_start=4000, event_end=8000, summit=float("nan"), discovery_mode="x",
        **blank_state(), refinement_direction="valley",
        is_change_type="broad_shift", rank_within_region=1)])
    annotated, mapping = attach_point_state(template, *tables, "A", "B", "A_vs_B", 4000, 12000)
    assert not mapping.empty
    for tier in ("primary", "preliminary"):
        annotated.to_csv(sources[tier], sep="\t", index=False)
    pd.concat([mapping, mapping]).to_csv(sources["point_map"], sep="\t", index=False)
    event = dict.fromkeys(BOUNDARY_EVENT_COLUMNS, "")
    event.update(comparison="A_vs_B", sample_a="A", sample_b="B", chrom="chr1", boundary_event_id="E1",
                 boundary_a_id=tables[0].iloc[0].unified_boundary_id, a_start=4000, a_end=8000,
                 boundary_b_id=tables[1].iloc[0].unified_boundary_id, b_start=4000, b_end=8000,
                 event_span_start=4000, event_span_end=8000)
    pd.DataFrame([event]).to_csv(sources["events"], sep="\t", index=False)

    recovery = repo / "recovery" / "A_vs_B"
    command = [
        sys.executable, str(Path(provenance.__file__)), "--config", str(config_path),
        "--source-outdir", str(source), "--comparison", "A_vs_B", "--output-dir", str(recovery),
        "--report", str(report), "--downstream-unified-a", str(expected["A"]),
        "--downstream-unified-b", str(expected["B"]), "--boundaries-dir", str(boundaries),
        "--mcool-manifest", str(manifest),
    ]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr + result.stdout
    data = json.loads(report.read_text())
    assert data["compatible"] is True
    assert data["schema_version"] == 2
    assert data["scientific_config"]["tad_resolutions"] == [4000, 20000]
    assert data["scientific_config"]["boundary_strength"] == {"tau": 0.1, "delta_threshold": 0.05}
    assert data["unified_paths"] == {"a": str(expected["A"].resolve()),
                                     "b": str(expected["B"].resolve())}
    assert data["unified_sha256"] == {k: provenance.sha256(v) for k, v in data["unified_paths"].items()}
    assert Path(data["differences_path"]).is_file()
    assert Path(data["corrected_point_map_path"]).is_file()
    assert set(data["recovered_unified_paths"]) == {"a", "b"}
    for side, path in data["recovered_unified_paths"].items():
        assert Path(path).parent == recovery
        assert Path(path).read_bytes() == Path(data["unified_paths"][side]).read_bytes()
    args = (effective["provenance_report"], "A_vs_B", "A", "B", effective["boundaries_a"],
            effective["boundaries_b"], config_path, sources)
    validators = (plotter.validate_report, aggregate_plotter.validate_report)
    for validator in validators:
        assert set(validator(*args)) == {"a", "b"}

    # Change exactly one field, leaving the other columns and delimiters intact.
    lines = expected["A"].read_text().splitlines()
    index = lines[0].split("\t").index("n_source_boundaries")
    values = lines[1].split("\t")
    values[index] = str(int(values[index]) + 1)
    lines[1] = "\t".join(values)
    expected["A"].write_text("\n".join(lines) + "\n")
    changed = expected["A"].read_bytes()
    for validator in validators:
        with pytest.raises(ValueError, match="boundary hash mismatch: a"):
            validator(*args)
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 1
    refused = json.loads(report.read_text())
    assert refused["compatible"] is False
    assert "downstream unified boundaries mismatch: a" in refused["error"]
    assert expected["A"].read_bytes() == changed


@pytest.fixture
def provenance_fixture(tmp_path, monkeypatch):
    repo = tmp_path / 'repo'
    (repo / 'data').mkdir(parents=True)
    monkeypatch.setattr(provenance, 'REPO', repo)
    mcool = repo / 'matrix.mcool'
    mcool.write_text('synthetic metadata only')
    pd.DataFrame({'sample_id': ['A', 'B'], 'cool_uri': [str(mcool)] * 2}).to_csv(
        repo / 'data/manifest_mcool.tsv', sep='\t', index=False)
    config = yaml.safe_load((Path(__file__).resolve().parents[2] / 'config/config.yaml').read_text())
    config['tad']['badregionfilter'] = False
    config_path = repo / 'config.yaml'
    config_path.write_text(yaml.safe_dump(config))
    paths = {}
    qc = repo / 'qc.tsv'
    pd.DataFrame({'metric': ['jitter_threshold_bp'], 'value': [12000]}).to_csv(qc, sep='\t', index=False)
    paths['matching_qc'] = str(qc)
    tables, unified_paths = {}, {}
    for side in ('a', 'b'):
        rows = [('chr1', 4000, 8000, 'U1', 6000, 'matched', 'raw,balanced', 'R1', 'B1', '4000', 1, 2, ''),
                ('chr1', 12000, 16000, 'U2', 14000, 'raw_only', 'raw', 'R2', '', '4000', 1, 1, '')]
        table = pd.DataFrame(rows, columns=UNIFIED_BOUNDARY_COLUMNS)
        path = repo / f'{side}.tsv'
        table.to_csv(path, sep='\t', index=False)
        tables[side] = read_unified_boundaries(path)
        unified_paths[side] = str(path)
    loci = pd.DataFrame([{'comparison': 'A_vs_B', 'region_id': 'r1', 'event_start': 8000,
                         'event_end': 12000, 'chrom': 'chr1', 'discovery_mode': 'x',
                         'summit': float('nan'), **blank_state(),
                         'refinement_direction': 'valley', 'is_change_type': 'broad_shift', 'rank_within_region': 1}])
    annotated, mapping = attach_point_state(loci, BoundaryIndex(tables['a']), BoundaryIndex(tables['b']),
                                           'A', 'B', 'A_vs_B', 4000, 12000)
    # The identical locus in both tiers deliberately duplicates map records.
    for tier in ('primary', 'preliminary'):
        path = repo / f'{tier}.tsv'
        annotated.to_csv(path, sep='\t', index=False)
        paths[tier] = str(path)
    path = repo / 'map.tsv'
    pd.concat([mapping, mapping], ignore_index=True).to_csv(path, sep='\t', index=False)
    paths['point_map'] = str(path)
    event = dict.fromkeys(BOUNDARY_EVENT_COLUMNS, '')
    event.update(comparison='A_vs_B', sample_a='A', sample_b='B', chrom='chr1', boundary_event_id='E1',
                 boundary_a_id='U1,U2', boundary_b_id='', a_start=4000, a_end=16000,
                 event_span_start=4000, event_span_end=16000)
    path = repo / 'events.tsv'
    pd.DataFrame([event]).to_csv(path, sep='\t', index=False)
    paths['events'] = str(path)
    relevant, _, _, _ = provenance.scientific_configuration(config_path, qc, ('A', 'B'))
    report = {'schema_version': 2, 'comparison': 'A_vs_B', 'sample_a': 'A', 'sample_b': 'B',
              'compatible': True, 'point_state_equal': True, 'point_map_equal': True, 'event_members_equal': True,
              'source_paths': paths, 'source_hashes': {k: provenance.sha256(v) for k, v in paths.items()},
              'unified_paths': unified_paths, 'unified_sha256': {k: provenance.sha256(v) for k, v in unified_paths.items()},
              'scientific_config_sha256': provenance._json_hash(relevant)}
    report_path = repo / 'report.json'
    report_path.write_text(json.dumps(report))
    return paths, tables, config_path, report_path, unified_paths


def test_all_point_fields_and_duplicate_map_are_checked(provenance_fixture):
    paths, tables, *_ = provenance_fixture
    assert provenance.verify_compatibility(paths, tables, 'A_vs_B', ('A', 'B'), 4000, 12000) == []
    frame = pd.read_csv(paths['point_map'], sep='\t')
    assert (frame['center_offset_bp'] == 2000).all()
    assert (frame['edge_distance_bp'] == 0).all()  # right endpoint is outside
    assert not frame['inside'].any()
    frame.iloc[:-1].to_csv(paths['point_map'], sep='\t', index=False)
    diffs = provenance.verify_compatibility(paths, tables, 'A_vs_B', ('A', 'B'), 4000, 12000)
    assert any(row[0] == 'point_map' and row[2] == 'multiplicity' for row in diffs)


@pytest.mark.parametrize('column,value', [('point_state', 'lost_in_B'), ('point_at_boundary_a', 'True'),
    ('point_shift_partner', '12000'), ('point_edge_distance_b', '1')])
def test_point_field_mismatch_refuses_compatibility(provenance_fixture, column, value):
    paths, tables, *_ = provenance_fixture
    frame = pd.read_csv(paths['primary'], sep='\t', dtype=str, keep_default_na=False)
    frame.loc[0, column] = value
    frame.to_csv(paths['primary'], sep='\t', index=False)
    diffs = provenance.verify_compatibility(paths, tables, 'A_vs_B', ('A', 'B'), 4000, 12000)
    assert any(row[0] == 'primary' and row[2] == column for row in diffs)


@pytest.mark.parametrize('key', ['primary', 'preliminary', 'point_map', 'events', 'matching_qc', 'a', 'b'])
def test_post_report_source_replacement_refuses_render(provenance_fixture, key):
    paths, _, config, report, unified = provenance_fixture
    def validate():
        return provenance.validate_report(report, 'A_vs_B', 'A', 'B', unified['a'], unified['b'], config)
    assert set(validate()) == {'a', 'b'}
    target = unified[key] if key in unified else paths[key]
    Path(target).write_text(Path(target).read_text() + '\n')
    with pytest.raises(ValueError, match='hash mismatch'):
        validate()


def test_render_settings_and_code_commit_do_not_invalidate(provenance_fixture):
    _, _, config, report, unified = provenance_fixture
    raw = yaml.safe_load(config.read_text())
    raw['locus_heatmap']['dpi'] = 99
    raw['locus_heatmap']['context_bp'] = 999999
    config.write_text(yaml.safe_dump(raw))
    data = json.loads(report.read_text())
    data['code_commit'] = 'old-recovery-commit'
    report.write_text(json.dumps(data))
    provenance.validate_report(report, 'A_vs_B', 'A', 'B', unified['a'], unified['b'], config)
    raw['is_boundary_annotation']['match_tie_tolerance_bp'] = 8000
    config.write_text(yaml.safe_dump(raw))
    with pytest.raises(ValueError, match='scientific configuration mismatch'):
        provenance.validate_report(report, 'A_vs_B', 'A', 'B', unified['a'], unified['b'], config)


def test_strict_unified_missing_columns_and_duplicate_ids(provenance_fixture):
    _, tables, _, _, unified = provenance_fixture
    with pytest.raises(Exception):
        read_unified_boundaries(Path(unified['a']).with_name('missing.tsv'))
    for bad in (tables['a'].drop(columns=['component_state']), pd.concat([tables['a'], tables['a']])):
        bad.to_csv(unified['a'], sep='\t', index=False)
        with pytest.raises(Exception):
            read_unified_boundaries(unified['a'])


def test_event_members_and_geometry_are_checked(provenance_fixture):
    paths, tables, *_ = provenance_fixture
    events = provenance._table(paths['events'], BOUNDARY_EVENT_COLUMNS)
    assert provenance.event_differences(events, tables, 'A_vs_B', ('A', 'B')) == []
    events.loc[0, 'boundary_a_id'] = 'U1,U1,missing'
    events.loc[0, 'b_start'] = '100'
    differences = provenance.event_differences(events, tables, 'A_vs_B', ('A', 'B'))
    assert {'boundary_a_id', 'a_end', 'b_start', 'event_span_end'} <= {row[2] for row in differences}


def test_signed_map_values_are_compared_without_absolute_value():
    old = pd.DataFrame([{'key': 'x', 'edge_distance_bp': '-4000', 'center_offset_bp': '-6000', 'inside': 'False'}])
    new = old.copy()
    new.loc[0, 'edge_distance_bp'] = '4000'
    assert provenance.compare_frames(old, new, old.columns, ('key',), 'map')[0][2] == 'edge_distance_bp'


def test_missing_git_fails_before_scientific_recovery(tmp_path, monkeypatch):
    monkeypatch.setattr(provenance, 'code_metadata', lambda snapshot: (_ for _ in ()).throw(FileNotFoundError('git')))
    report = tmp_path / 'report.json'
    code = provenance.main(['--config', 'absent.yaml', '--source-outdir', str(tmp_path / 'source'),
        '--comparison', 'A_vs_B', '--output-dir', str(tmp_path / 'out'), '--report', str(report)])
    assert code == 1
    assert json.loads(report.read_text())['compatible'] is False
    assert 'FileNotFoundError' in json.loads(report.read_text())['error']


def test_worker_without_git_needs_a_clean_provenance_file(tmp_path, monkeypatch):
    (tmp_path / 'empty').mkdir()
    monkeypatch.setenv('PATH', str(tmp_path / 'empty'))
    monkeypatch.delenv('SNAP_CODE_PROVENANCE', raising=False)
    with pytest.raises(ValueError, match='git is not available'):
        provenance.code_metadata()
    source = tmp_path / 'provenance.json'
    monkeypatch.setenv('SNAP_CODE_PROVENANCE', str(source))
    source.write_text(json.dumps({'commit': 'a' * 40, 'uncommitted_changes': True}))
    with pytest.raises(ValueError, match='git is not available'):
        provenance.code_metadata()
    source.write_text(json.dumps({'commit': 'a' * 40, 'uncommitted_changes': False}))
    record = provenance.code_metadata()
    assert record['code_commit'] == 'a' * 40
    assert record['dirty_diff_sha256'] == provenance.sha256(os.devnull)


def test_submission_snapshot_binds_untracked_code(tmp_path, monkeypatch):
    repo = tmp_path / 'repo'
    (repo / 'scripts').mkdir(parents=True)
    monkeypatch.setattr(provenance, 'REPO', repo)
    for name in provenance.CODE_FILES:
        (repo / 'scripts' / name).write_text(name)
    snapshot = tmp_path / 'snapshot'
    snapshot.mkdir()
    (snapshot / 'code_commit.txt').write_text('a' * 40)
    (snapshot / 'dirty.diff').write_text('tracked diff')
    (snapshot / 'code_hashes.sha256').write_text(''.join(
        f'{provenance.sha256(repo / "scripts" / name)}  scripts/{name}\n' for name in provenance.CODE_FILES))
    assert provenance.code_metadata(snapshot)['code_commit'] == 'a' * 40
    (repo / 'scripts' / provenance.CODE_FILES[0]).write_text('replaced untracked verifier')
    with pytest.raises(ValueError, match='snapshot'):
        provenance.code_metadata(snapshot)


@pytest.mark.parametrize("convention", ["nearest", "legacy_min_endpoint"])
def test_recovery_cli_without_worker_git_writes_final_report(provenance_fixture, monkeypatch, convention):
    paths, tables, config, report, unified = provenance_fixture
    repo = config.parent
    original_repo = Path(__file__).resolve().parents[2]
    (repo / 'scripts').mkdir()
    for name in provenance.CODE_FILES:
        (repo / 'scripts' / name).write_bytes((original_repo / 'scripts' / name).read_bytes())
    snapshot = repo / 'snapshot'
    snapshot.mkdir()
    (snapshot / 'code_commit.txt').write_text('b' * 40)
    (snapshot / 'dirty.diff').write_text('test diff')
    (snapshot / 'code_hashes.sha256').write_text(''.join(
        f'{provenance.sha256(repo / "scripts" / name)}  scripts/{name}\n' for name in provenance.CODE_FILES))
    monkeypatch.setattr(provenance.subprocess, 'check_output', lambda *a, **kw: pytest.fail('worker invoked Git'))
    pairs = repo / 'pairs.yaml'
    pairs.write_text('comparisons:\n- {name: A_vs_B, sample_a: A, sample_b: B}\n')
    raw_config = yaml.safe_load(config.read_text())
    raw_config['locus_heatmap_pairs_file'] = str(pairs)
    config.write_text(yaml.safe_dump(raw_config))
    source = repo / 'source'
    (source / 'tad_boundaries').mkdir(parents=True)
    for sample in ('A', 'B'):
        for signal in ('raw', 'balanced'):
            (source / 'tad_boundaries' / f'{sample}.multires.{signal}.boundaries.bed').write_text(
                'chr1\t4000\t8000\tinput1\t4000\t1\t1\n')
    monkeypatch.setattr(provenance, 'source_paths', lambda *args: dict(paths))
    monkeypatch.setattr(provenance, '_mcool_metadata', lambda *args: (
        ['chr1'], {'chr1': 20000}, pd.DataFrame({'chrom': ['chr1'], 'start': [4000], 'end': [8000], 'weight': [1.0]})))
    monkeypatch.setattr(provenance, 'unify_boundaries', lambda *args, **kwargs: tables['a'])
    template = pd.read_csv(paths['primary'], sep='\t')
    template['summit'] = 0
    annotated, mapping = attach_point_state(template, tables['a'], tables['b'], 'A', 'B', 'A_vs_B', 4000, 12000)
    for tier in ('primary', 'preliminary'):
        annotated.to_csv(paths[tier], sep='\t', index=False)
    mapping = pd.concat([mapping, mapping], ignore_index=True)
    mapping['edge_distance_bp'] = -8000 if convention == 'legacy_min_endpoint' else -4000
    mapping.to_csv(paths['point_map'], sep='\t', index=False)
    code = provenance.main(['--config', str(config), '--source-outdir', str(source), '--comparison', 'A_vs_B',
        '--output-dir', str(repo / 'recovered'), '--report', str(report), '--code-provenance', str(snapshot),
        '--point-map-edge-distance-convention', convention])
    final = json.loads(report.read_text())
    assert code == 0 and final['compatible'] is True and final['stage'] == 'complete'
    assert final['historical_byte_identity'] == 'unknown'
    assert final['point_map_edge_distance_convention'] == convention
    assert final['point_map_edge_distance_semantics_version'] == 2
    assert final['known_legacy_error_count'] == (4 if convention == 'legacy_min_endpoint' else 0)
    assert final['legacy_formula_affected_rows'] == 4
    assert final['corrected_point_map_sha256'] == provenance.sha256(final['corrected_point_map_path'])
    assert pd.read_csv(final['corrected_point_map_path'], sep='\t')['edge_distance_bp'].eq(-4000).all()
    assert final['code_commit'] == 'b' * 40
    assert len(final['mcool_hashes']) == 2
    assert not pd.read_csv(final['differences_path'], sep='\t').shape[0]


def test_legitimate_coarse_key_duplicates_keep_distinct_locus_fields(provenance_fixture):
    paths, tables, *_ = provenance_fixture
    loci = pd.read_csv(paths['primary'], sep='\t')
    other = loci.copy()
    other['summit'] = 6000
    other['is_change_type'] = 'mixed'
    other = other.assign(bs_a=0.5, bs_b=0.0, delta_bs=-0.5, direction_evaluable=True, boundary_state='lost_in_B',
                         insulation_direction='weaker_in_B')
    other['rank_within_region'] = 2
    duplicated = pd.concat([other, loci], ignore_index=True)
    annotated, mapping = attach_point_state(duplicated, tables['a'], tables['b'], 'A', 'B', 'A_vs_B', 4000, 12000)
    annotated.to_csv(paths['preliminary'], sep='\t', index=False)
    _, primary_map = attach_point_state(loci, tables['a'], tables['b'], 'A', 'B', 'A_vs_B', 4000, 12000)
    pd.concat([primary_map, mapping], ignore_index=True).to_csv(paths['point_map'], sep='\t', index=False)
    assert provenance.verify_compatibility(paths, tables, 'A_vs_B', ('A', 'B'), 4000, 12000) == []
    # Swapping states preserves counts and the coarse-key multiset, but changes
    # the association with summit/type/rank and must be detected.
    annotated['point_state'] = list(reversed(annotated['point_state'].tolist()))
    annotated.to_csv(paths['preliminary'], sep='\t', index=False)
    assert any(row[0] == 'preliminary' and row[2] == 'point_state' for row in
               provenance.verify_compatibility(paths, tables, 'A_vs_B', ('A', 'B'), 4000, 12000))


def test_neighbouring_loci_replay_in_original_unsorted_order_without_pairing(provenance_fixture):
    paths, tables, *_ = provenance_fixture
    tables['a'] = tables['a'].iloc[:1].copy()
    tables['b'] = tables['b'].iloc[:1].copy()
    tables['a'][['start', 'end', 'center_bp']] = [4000, 10000, 7000]
    tables['b'][['start', 'end', 'center_bp']] = [10000, 20000, 15000]
    template = pd.read_csv(paths['primary'], sep='\t').iloc[0].to_dict()
    rows = []
    for rank, point in enumerate((8000, 6000, 10000, 14000), 1):
        gained = rank % 2 == 0
        rows.append({**template, 'region_id': f'r{rank}', 'bs_a': 0.5 * (not gained), 'bs_b': 0.5 * gained,
                     'delta_bs': 0.5 if gained else -0.5, 'direction_evaluable': True,
                     'is_change_type': 'transition',
                     'insulation_direction': 'stronger_in_B' if gained else 'weaker_in_B',
                     'boundary_state': 'gained_in_B' if gained else 'lost_in_B', 'event_start': point,
                     'event_end': point + 4000, 'summit': point, 'rank_within_region': rank})
    annotated, mapping = attach_point_state(pd.DataFrame(rows), tables['a'], tables['b'],
                                           'A', 'B', 'A_vs_B', 4000, 12000)
    assert annotated['point_state'].tolist() == ['lost_in_B', 'gained_in_B'] * 2
    assert annotated['point_shift_partner'].eq('').all()
    annotated.to_csv(paths['primary'], sep='\t', index=False)
    annotated.iloc[:0].to_csv(paths['preliminary'], sep='\t', index=False)
    mapping.to_csv(paths['point_map'], sep='\t', index=False)
    pd.DataFrame(columns=BOUNDARY_EVENT_COLUMNS).to_csv(paths['events'], sep='\t', index=False)
    assert provenance.verify_compatibility(paths, tables, 'A_vs_B', ('A', 'B'), 4000, 12000) == []


def test_reuse_requires_exact_scientific_and_boundary_baseline(provenance_fixture):
    paths, _, config, report_path, unified = provenance_fixture
    report = json.loads(report_path.read_text())
    for side, sample in (('a', 'A'), ('b', 'B')):
        path = config.parent / f'{sample}.multires.unified.boundaries.tsv'
        path.write_bytes(Path(unified[side]).read_bytes())
        report['unified_paths'][side] = str(path)
    report.update(mcool_hashes={'A': 'a' * 64, 'B': 'b' * 64}, code_commit='c' * 40,
                  dirty_diff_sha256='d' * 64, code_hashes={})
    report_path.write_text(json.dumps(report))
    current = dict(report)
    assert set(provenance.reuse_recovery(current, report_path, config.parent, ('A', 'B'))) == {'a', 'b'}
    current['source_hashes'] = {**report['source_hashes'], 'primary': 'changed'}
    with pytest.raises(ValueError, match='source_hashes'):
        provenance.reuse_recovery(current, report_path, config.parent, ('A', 'B'))


@pytest.mark.parametrize("corrupt", [None, "center_offset_bp", "start", "inside", "multiplicity"])
def test_explicit_legacy_replay_preserves_all_fields_and_corrected_sidecar(provenance_fixture, tmp_path, corrupt):
    paths, tables, *_ = provenance_fixture
    template = pd.read_csv(paths["primary"], sep="\t")
    template["summit"] = 0
    annotated, mapping = attach_point_state(template, tables["a"], tables["b"], "A", "B", "A_vs_B", 4000, 12000)
    for tier in ("primary", "preliminary"):
        annotated.to_csv(paths[tier], sep="\t", index=False)
    corrected = pd.concat([mapping, mapping], ignore_index=True)
    # Independent geometry: point 0 lies before [4000,8000).
    corrected["edge_distance_bp"] = -4000
    legacy = corrected.copy()
    legacy["edge_distance_bp"] = -8000
    if corrupt == "multiplicity":
        legacy = legacy.iloc[:-1]
    elif corrupt:
        legacy.loc[0, corrupt] = False if corrupt == "inside" else 123
        if corrupt == "inside":
            legacy.loc[0, corrupt] = True
    legacy.to_csv(paths["point_map"], sep="\t", index=False)
    source_hash = provenance.sha256(paths["point_map"])
    assert provenance.verify_compatibility(paths, tables, "A_vs_B", ("A", "B"), 4000, 12000)
    metadata = {}
    sidecar = tmp_path / "corrected.tsv"
    differences = provenance.verify_compatibility(paths, tables, "A_vs_B", ("A", "B"), 4000, 12000,
        edge_distance_convention="legacy_min_endpoint", metadata=metadata, corrected_map_path=sidecar)
    assert bool(differences) == bool(corrupt)
    assert metadata["point_map_edge_distance_convention"] == "legacy_min_endpoint"
    assert metadata["known_legacy_error_count"] == 4
    assert metadata["corrected_point_map_sha256"] == provenance.sha256(sidecar)
    actual = pd.read_csv(sidecar, sep="\t")
    assert provenance.compare_frames(corrected, actual, POINT_BOUNDARY_COLUMNS,
        ("comparison", "locus_key", "sample", "boundary_id"), "corrected") == []
    assert provenance.sha256(paths["point_map"]) == source_hash


def test_replay_rejects_unknown_distance_convention(provenance_fixture):
    paths, tables, *_ = provenance_fixture
    with pytest.raises(ValueError, match="convention"):
        provenance.verify_compatibility(paths, tables, "A_vs_B", ("A", "B"), 4000, 12000,
                                       edge_distance_convention="guess")


def test_corrected_map_cannot_overwrite_original_source(provenance_fixture):
    paths, tables, *_ = provenance_fixture
    original = Path(paths['point_map']).read_bytes()
    with pytest.raises(ValueError, match='must not overwrite'):
        provenance.verify_compatibility(paths, tables, 'A_vs_B', ('A', 'B'), 4000, 12000,
                                       corrected_map_path=paths['point_map'])
    assert Path(paths['point_map']).read_bytes() == original


@pytest.mark.parametrize("change, message", [
    ({"insulation_direction": "stronger_in_B"}, "insulation_direction disagrees"),
    ({"bs_a": 0.2, "bs_b": 0.2, "delta_bs": 0.0}, "strengths disagree"),
    ({"bs_a": 0.5, "bs_b": 0.0, "delta_bs": -0.5, "boundary_state": "lost_in_B",
      "direction_evaluable": True, "insulation_direction": "weaker_in_B"}, "broad shifts"),
])
def test_provenance_rejects_impossible_broad_shift_fields(provenance_fixture, change, message):
    paths, tables, *_ = provenance_fixture
    row = pd.read_csv(paths['primary'], sep='\t', keep_default_na=False)
    row.assign(**change).to_csv(paths['primary'], sep='\t', index=False)
    with pytest.raises(ValueError, match=message):
        provenance.verify_compatibility(paths, tables, 'A_vs_B', ('A', 'B'), 4000, 12000)
