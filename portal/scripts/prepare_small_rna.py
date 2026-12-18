#!/usr/bin/env python3
"""Build small RNA resources and write a new portal catalog for review."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile
import urllib.request

from prepare_te_annotation import chromosome_map
from small_rna import MIRBASE_SPECIES, read_mature

SOURCES = json.loads(Path(__file__).with_name('small_rna_sources.json').read_text())


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


MATURE_URL = 'https://www.mirbase.org/download/mature.fa'
MATURE_SHA256 = '52d69eeb3c23c5ed0f66c8c9f24e1ad2cd94cc34e72e4fc376c0dd438d2779ff'


def fetch(path, url, expected):
    """Only publish complete, pinned downloads. Leave existing operator files alone."""
    if path.exists():
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        part = Path(tmp) / 'download'
        with urllib.request.urlopen(url, timeout=120) as response, part.open('wb') as out:
            shutil.copyfileobj(response, out)
        if digest(part) != expected:
            raise ValueError(f'Checksum mismatch for {url}')
        os.link(part, path)


def convert(source, fmt, output, sizes, matching):
    """Keep all repeat classes and names in the first 11 RepeatMasker .out fields."""
    count = 0
    with gzip.open(source, 'rt') as rows, gzip.open(output, 'wt', compresslevel=2) as out:
        for line in rows:
            f = line.split()
            if not f or not f[0].isdigit():
                continue
            if fmt == 'rmsk':
                chrom, begin, end = f[5], int(f[6]), int(f[7])
                strand = {'-': 'C', '+': '+'}[f[9]]
                # UCSC stores divergence, deletions and insertions per thousand.
                fields = [f[1], *(str(int(x) / 10) for x in f[2:5]), chrom,
                          str(begin + 1), f[7], '', strand, f[10], f[11] + '/' + f[12]]
            else:
                chrom, begin, end = f[4], int(f[5]) - 1, int(f[6])
                fields = f[:11]
            target = matching.get(chrom)
            if target is None:
                continue
            if 0 <= begin == end <= sizes[target]:
                continue  # Empty RepeatMasker fragments have no overlapping bases.
            if not 0 <= begin < end <= sizes[target] or fields[8] not in ('+', 'C'):
                raise ValueError(f'Invalid repeat on {target} at {begin}-{end}')
            fields[4] = target
            fields[7] = f'({sizes[target] - end})'
            out.write('\t'.join(fields) + '\n')
            count += 1
    if not count:
        raise ValueError(f'No matching repeat records in {source}')
    return count


def build(catalog, inputs, mature, output, download=False):
    references = catalog['references']
    unknown = set(references) - SOURCES.keys()
    if unknown:
        raise ValueError(f'Unsupported references: {sorted(unknown)}')
    if download:
        fetch(mature, MATURE_URL, MATURE_SHA256)
    if digest(mature) != MATURE_SHA256:
        raise ValueError('Unexpected miRBase mature.fa checksum')
    output.mkdir()
    shared = output / 'mature.fa'
    shutil.copyfile(mature, shared)
    manifest = {'mature_sha256': digest(shared), 'references': {}}
    for key, ref in references.items():
        spec = SOURCES[key]
        if ref.get('assembly', key) not in (key, spec['assembly']):
            raise ValueError(f'Unexpected assembly for {key}')
        directory = inputs / key
        for name, expected in spec['sha256'].items():
            if download:
                fetch(directory / name, spec['urls'][name], expected)
            if digest(directory / name) != expected:
                raise ValueError(f'Checksum mismatch for {key}/{name}')
        aliases = directory / 'aliases.txt' if spec['format'] == 'out' else None
        sizes, matching = chromosome_map(ref['chrom_sizes'], directory / 'source.sizes',
                                         aliases, ref['primary_chromosomes'])
        repeats = output / f'{key}.out.gz'
        count = convert(directory / 'repeats.gz', spec['format'], repeats, sizes, matching)
        ref['small_rna_repeatmasker'] = str(repeats)
        species = MIRBASE_SPECIES.get(key)
        entries = read_mature(shared, species)
        if key != 'sacCer3':
            if not entries or not all(entries.values()):
                raise ValueError(f'Missing mature sequences for {key}')
            ref.update(mirbase_mature=str(shared), small_rna_mirbase_species=species)
        manifest['references'][key] = dict(source=spec['urls']['repeats.gz'], repeats=count,
            sha256=digest(repeats), species=species, mature=len(entries))
        print(key, count, 'repeats,', len(entries), 'mature entries', flush=True)
    (output / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('catalog', 'inputs', 'mature', 'output', 'candidate'):
        parser.add_argument('--' + name, required=True, type=Path)
    parser.add_argument('--download', action='store_true', help='Fetch missing pinned inputs')
    args = parser.parse_args()
    catalog = json.loads(args.catalog.read_text())
    build(catalog, args.inputs, args.mature, args.output.resolve(), args.download)
    with args.candidate.open('x', opener=lambda path, flags: os.open(path, flags, 0o600)) as stream:
        json.dump(catalog, stream, indent=2)
        stream.write('\n')


if __name__ == '__main__':
    main()
