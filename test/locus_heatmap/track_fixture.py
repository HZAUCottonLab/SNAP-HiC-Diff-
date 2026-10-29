"""Small real track sources shared by downstream integration fixtures."""
from pathlib import Path


def seed_tracks(source, samples=('H1398', 'L134'), chroms=('chr1',), size=1000000):
    source = Path(source)
    for sample in samples:
        for signal in ('raw', 'balanced'):
            for resolution in (4000, 8000, 20000):
                path = source / 'tad_boundaries' / f'{sample}.{resolution // 1000}kb.{signal}.boundaries.bed'
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(''.join(f'{chrom}\t4000\t12000\tb\t{resolution}\t1\n' for chrom in chroms))
        for chrom in chroms:
            folder = source / 'cworld_insulation' / sample
            folder.mkdir(parents=True, exist_ok=True)
            (folder / f'{chrom}.bg').write_text(''.join(
                f'{chrom}\t{start}\t{start+4000}\t{start // 4000 % 7}\n' for start in range(0, size, 4000)))
            (folder / f'{sample}__{chrom}.is_manifest.tsv').write_text(f'32000\t{chrom}.bg\n')
