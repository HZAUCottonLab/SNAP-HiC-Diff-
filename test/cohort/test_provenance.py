from pathlib import Path
import sys
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))


def test_sample_baseline_reuses_large_hash_and_rejects_changes(tmp_path, monkeypatch):
    import cohort_provenance as module
    source = tmp_path / "S.mcool"
    source.write_bytes(b"source bytes")
    boundary = tmp_path / "unified.tsv"
    boundary.write_text("boundary bytes")
    calls = []
    real = module.sha256
    def counting(path):
        calls.append(Path(path)); return real(path)
    monkeypatch.setattr(module, "sha256", counting)
    out = tmp_path / "baseline.json"
    first = module.ensure_sample_baseline("S", source, [boundary], out)
    second = module.ensure_sample_baseline("S", source, [boundary], out)
    assert first == second
    assert calls.count(source) == 1
    boundary.write_text("changed")
    with pytest.raises(ValueError, match="baseline changed"):
        module.ensure_sample_baseline("S", source, [boundary], out)
