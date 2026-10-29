"""Execute the configuration preamble with Snakemake's config merge behavior."""
from pathlib import Path
import sys

import pytest
import yaml

AKITA = Path(__file__).resolve().parents[1]
ROOT = AKITA.parent


def parse_config(config):
    source = (AKITA / 'Snakefile.downstream').read_text()
    source = source[:source.index('INDEX = config.get')]
    # configfile is a Snakemake directive; emulate its merge into CLI config.
    import re
    match = re.search(r'^configfile: (.+)$', source, re.M)
    expression = match.group(1)
    preamble, remainder = source.split(match.group(0), 1)
    scope = dict(config=config, workflow=type('W', (), {'snakefile':str(AKITA / 'Snakefile.downstream')})())
    exec(preamble, scope)
    filename = eval(expression, scope)
    merged = yaml.safe_load(Path(filename).read_text())
    merged.update(config)
    scope['config'] = merged
    exec(remainder, scope)
    return scope


def test_explicit_versioned_config_selected_and_validated(tmp_path, monkeypatch):
    monkeypatch.chdir(ROOT)
    settings = yaml.safe_load((AKITA / 'config/bench.yaml').read_text())
    settings['outdir'] = str(tmp_path / 'runs')
    path = tmp_path / 'bench.yaml'
    path.write_text(yaml.safe_dump(settings))
    selected = parse_config({'downstream_config':str(path)})
    assert selected['BENCH_CONFIG'] == str(path)
    assert selected['config']['outdir'] == str(tmp_path / 'runs')
    with pytest.raises(ValueError, match='unsupported overrides'):
        parse_config({'downstream_config':str(path), 'resolution':8192})
