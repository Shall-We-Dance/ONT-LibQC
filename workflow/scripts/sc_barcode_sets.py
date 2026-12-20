"""Checksum-pinned barcode lists and position tables for scATAC-seq and spatial libraries.

A run reads only verified local files. ``prepare`` downloads them once.
"""
import gzip
import math
from pathlib import Path

from scrna_resources import SHARED as MANIFEST, digest, prepare_resources


def prepare(directory, names=None):
    resources = ((name, MANIFEST[name]['url'], MANIFEST[name]['sha256']) for name in names or MANIFEST)
    prepare_resources(directory, resources)


def verified(directory, name):
    path = Path(directory) / name
    if not path.is_file() or digest(path) != MANIFEST[name]['sha256']:
        raise ValueError(f'Missing or mismatched {name}. Run prepare-sc-barcodes first.')
    return path


def _lines(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as handle:
        for line in handle:
            if line.strip() and not line.startswith('#'):
                yield line.split()


def listed(path, needles):
    """The members of ``needles`` present in a barcode list. Large lists are never held in memory."""
    return {fields[0] for fields in _lines(path) if fields[0] in needles}


def positions(path):
    """Barcode -> (x, y) from a table with the barcode first and two coordinates after it.

    A header line is skipped. Coordinates may be array columns and rows or any planar units.
    """
    table = {}
    for i, fields in enumerate(_lines(path)):
        if len(fields) < 3:
            raise ValueError('A position table needs a barcode and two coordinates per line')
        try:
            x, y = float(fields[1]), float(fields[2])
        except ValueError:
            if i or fields[0].lower() not in ('barcode', 'barcodes', 'spot', 'id'):
                raise ValueError('Coordinates must be numbers') from None
            continue  # header
        barcode = fields[0].split('-')[0].upper()
        if not (math.isfinite(x) and math.isfinite(y)):
            raise ValueError('Coordinates must be finite')
        if not barcode or barcode in table or set(barcode) - set('ACGT'):
            raise ValueError('Barcodes in a position table must be unique A/C/G/T sequences')
        table[barcode] = (x, y)
    if not table or len({len(barcode) for barcode in table}) != 1:
        raise ValueError('A position table needs barcodes of one length')
    return table
