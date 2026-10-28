from pathlib import Path
import sys

import pandas as pd


REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import prune_locus_heatmaps as pruner
from test_audit_locus_heatmaps import audit_fixture


def audited_prune(tmp_path, dry_run=False, empty=False):
    root, batches, manifests, config = audit_fixture(tmp_path)
    if empty:
        table = pd.read_csv(batches, sep="\t").iloc[:0]
        table.to_csv(batches, sep="\t", index=False)
        manifests = []
    report = root / "prune_report.tsv"
    args = ["--root", str(root), "--batches", str(batches), "--config", str(config),
            "--manifests", *map(str, manifests), "--report", str(report)]
    if dry_run:
        args.append("--dry-run")
    return root, manifests, report, args


def write_manifest(path, rows):
    pd.DataFrame(
        rows,
        columns=["batch_id", "locus_id", "png", "pdf"],
    ).to_csv(path, sep="\t", index=False)
    return path


def touch(path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_bytes(b"x")
    return str(Path(path).resolve())


def test_plan_keeps_declared_and_deletes_orphans(tmp_path):
    root = tmp_path / "locus_heatmaps"
    kept = touch(root / "b0000" / "A__vs__B_region_1_locus_1.png")
    orphan = touch(root / "b0001" / "A__vs__B_region_2_locus_1.png")
    manifest = write_manifest(
        tmp_path / "b0000.manifest.tsv",
        [{"batch_id": "b0000", "locus_id": "x", "png": kept, "pdf": ""}],
    )
    report = pruner.plan(root, [manifest])
    actions = dict(zip(report["path"], report["action"]))
    assert actions[kept] == "keep"
    assert actions[orphan] == "delete"
    # `plan` only reports; it never touches the filesystem, so the orphan is
    # still there afterwards.
    assert Path(orphan).exists()


def test_main_removes_only_orphans(tmp_path, capsys):
    root, manifests, report, args = audited_prune(tmp_path)
    kept = pd.read_csv(manifests[0], sep="\t").iloc[0]["png"]
    orphan = touch(root / "b0000" / "orphan.png")
    pruner.main(args)
    assert Path(kept).exists()
    assert not Path(orphan).exists()
    table = pd.read_csv(report, sep="\t")
    assert set(table["action"]) == {"keep", "delete"}
    assert table.loc[table["action"] == "delete", "reason"].tolist() == ["orphan"]


def test_dry_run_deletes_nothing(tmp_path):
    """A dry run plans the delete but must not perform it.

    The manifest declares `kept`, so the pruner takes its normal path (`plan`
    would remove `orphan`) rather than the empty-declared-set refusal: this is
    the only test that exercises the dry-run guard itself. If the guard at
    `main` ever stopped working, `orphan` would be gone.
    """
    root, manifests, report, args = audited_prune(tmp_path, dry_run=True)
    kept = pd.read_csv(manifests[0], sep="\t").iloc[0]["png"]
    orphan = touch(root / "b0000" / "orphan.png")
    pruner.main(args)
    assert Path(kept).exists()
    assert Path(orphan).exists()
    table = pd.read_csv(report, sep="\t")
    actions = dict(zip(table["path"], table["action"]))
    assert actions[kept] == "keep"
    assert actions[orphan] == "delete"


def test_empty_declared_set_refuses_to_delete(tmp_path, capsys):
    """An empty `batches.tsv` is a supported scan outcome, not a wipe signal.

    The scan writes an empty table when the annotation filters out every
    primary locus. That expands to zero manifests, so the declared set is
    empty; deleting every candidate then would erase a whole run's figures and
    record the wipe as correct. The pruner must decline instead, and the
    report must say why.
    """
    root, manifests, report, args = audited_prune(tmp_path, empty=True)
    png = str(next(root.rglob("*.png")))
    pdf = str(next(root.rglob("*.pdf")))
    code = pruner.main(args)

    assert code == 0
    assert Path(png).exists()
    assert Path(pdf).exists()
    table = pd.read_csv(report, sep="\t")
    assert set(table["action"]) == {"refused"}
    assert len(table) == 4
    assert table["reason"].str.contains("no manifest declares").all()
    assert "refused" in capsys.readouterr().out


def test_no_manifests_at_all_refuses_to_delete(tmp_path):
    """Zero manifests is the same refusal as an empty manifest."""
    root = tmp_path / "locus_heatmaps"
    orphan = touch(root / "b0000" / "orphan.png")
    report = pruner.plan(root, [])
    assert set(report["action"]) == {"refused"}
    assert Path(orphan).exists()


def test_refusal_does_not_mask_a_real_prune(tmp_path):
    """Once any manifest declares a figure, orphans are still removed."""
    root, manifests, report, args = audited_prune(tmp_path)
    kept = pd.read_csv(manifests[0], sep="\t").iloc[0]["png"]
    orphan = touch(root / "b0000" / "orphan.png")
    pruner.main(args)
    assert Path(kept).exists()
    assert not Path(orphan).exists()


def test_missing_root_is_not_an_error(tmp_path):
    report = pruner.plan(tmp_path / "absent", [])
    assert report.empty
    assert list(report.columns) == list(pruner.REPORT_COLUMNS)


def test_non_figure_files_are_left_alone(tmp_path):
    root = tmp_path / "locus_heatmaps"
    manifest_file = touch(root / "b0000.manifest.tsv")
    report = pruner.plan(root, [])
    assert manifest_file not in set(report["path"])


import pytest

@pytest.mark.parametrize('kind', ['file', 'dir', 'dangling', 'nonimage'])
def test_prune_rejects_every_symlink_and_preserves_external_target(tmp_path, kind):
    root = tmp_path / 'figures'
    root.mkdir()
    outside = tmp_path / 'outside.png'
    outside.write_bytes(b'external')
    if kind == 'dir': (root / 'linked').symlink_to(tmp_path, target_is_directory=True)
    elif kind == 'dangling': (root / 'missing.png').symlink_to(tmp_path / 'absent')
    else: (root / ('link.txt' if kind == 'nonimage' else 'orphan.png')).symlink_to(outside)
    with pytest.raises(ValueError, match='symlink'):
        pruner.plan(root, [])
    assert outside.read_bytes() == b'external'


@pytest.mark.parametrize('damage', ['missing', 'failed', 'outside'])
def test_prune_independently_refuses_incomplete_or_unsafe_manifests(tmp_path, damage):
    root, manifests, report, args = audited_prune(tmp_path)
    table = pd.read_csv(manifests[0], sep='\t', keep_default_na=False)
    orphan = root / 'orphan.png'
    orphan.write_bytes(b'keep')
    if damage == 'missing': Path(table.iloc[0]['png']).unlink()
    elif damage == 'failed':
        table['status'] = 'failed'
        table.to_csv(manifests[0], sep='\t', index=False)
    else:
        outside = tmp_path / 'outside.png'
        outside.write_bytes(b'external')
        table['png'] = str(outside)
        table.to_csv(manifests[0], sep='\t', index=False)
    with pytest.raises(ValueError, match='refusing to prune'):
        pruner.main(args)
    assert orphan.read_bytes() == b'keep'
    assert not report.exists()
