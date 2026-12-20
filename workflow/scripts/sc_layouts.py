"""Barcode layouts written as data: a new kit is a new entry, not new matching code.

A layout lists what a sequencer reads, in order, from the start of the barcode-bearing end:

  B16          16 barcode bases; several B parts are joined in order
  U12          12 UMI bases
  L:CGCGTCTG   a fixed linker or spacer (one edit allowed, two from 16 bases)
  T            a poly(T) run of at least 6 bases

10x Visium is ``B16 U12 T``. The 10x Multiome ATAC barcode, read at the i5 position, is
``B16 L:CGCGTCTG``. A split bead barcode with a linker would be ``B8 L:<linker> B6 U9 T``.
"""
import re
from dataclasses import dataclass
from typing import Optional

from library_sequences import edit_distance, rc
from scrna_chemistry import Tag, poly_t


@dataclass(frozen=True)
class Kit:
    key: str
    label: str
    family: str
    layout: str
    resource: Optional[str] = None  # barcode list or position table in the barcode directory
    grid: Optional[str] = None      # 'hex' for arrays whose neighbours sit on a hexagonal lattice
    source: str = ''


ATAC_KITS = (
    Kit('10x-atac', '10x Chromium Single Cell ATAC', '10x', 'B16', '737K-cratac-v1.txt.gz',
        source='https://teichlab.github.io/scg_lib_structs/methods_html/10xChromium_scATAC.html'),
    Kit('10x-multiome-atac', '10x Chromium Multiome ATAC', '10x', 'B16 L:CGCGTCTG', 'atac_737K-arc-v1.txt.gz',
        source='https://teichlab.github.io/scg_lib_structs/methods_html/10xChromium_multiome.html'),
)
SPATIAL_KITS = (
    Kit('visium-v1', '10x Visium · barcode set v1/v2 (4,992 spots)', 'visium', 'B16 U12 T',
        'visium-v1_coordinates.txt', 'hex',
        'https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/inputs/image-slide-parameters'),
    Kit('visium-v3', '10x Visium · barcode set v3/v4 (4,992 spots)', 'visium', 'B16 U12 T',
        'visium-v3_coordinates.txt', 'hex',
        'https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/inputs/image-slide-parameters'),
    Kit('visium-v5', '10x Visium · barcode set v5 (14,336 spots)', 'visium', 'B16 U12 T',
        'visium-v5_coordinates.txt', 'hex',
        'https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/inputs/image-slide-parameters'),
)


def parse_layout(text):
    tokens = []
    for part in str(text).split():
        if match := re.fullmatch(r'([BU])([1-9][0-9]?)', part):
            tokens.append((match[1], int(match[2])))
        elif match := re.fullmatch(r'L:([ACGT]{4,40})', part):
            tokens.append(('L', match[1]))
        elif part == 'T':
            tokens.append(('T', None))
        else:
            raise ValueError(f'Unknown layout part: {part}')
    kinds = [kind for kind, _ in tokens]
    if 'B' not in kinds or kinds.count('U') > 1 or kinds.count('T') > 1 or ('T' in kinds and kinds[-1] != 'T'):
        raise ValueError('A layout needs a barcode, at most one UMI, and poly(T) only at the end')
    return tuple(tokens)


def barcode_length(tokens):
    return sum(value for kind, value in tokens if kind == 'B')


def umi_length(tokens):
    return sum(value for kind, value in tokens if kind == 'U')


def fixed_length(tokens):
    """Bases before any poly(T), when every linker has its nominal length."""
    return sum(len(value) if kind == 'L' else value for kind, value in tokens if kind != 'T')


def describe(tokens):
    names = {'B': '{}-base barcode', 'U': '{}-base UMI', 'T': 'poly(T)'}
    return ', '.join(f'{len(value)}-base linker' if kind == 'L' else names[kind].format(value) for kind, value in tokens)


def walk(tokens, seq, qual=None):
    """Cut ``seq`` into the layout's parts. Returns None when a linker or the poly(T) is absent."""
    position, barcode, barcode_qual, umi, umi_qual = 0, [], [], '', ''
    for kind, value in tokens:
        if kind in 'BU':
            end = position + value
            if end > len(seq):
                return None
            piece, piece_qual = seq[position:end], qual[position:end] if qual else ''
            if kind == 'B':
                barcode.append(piece)
                barcode_qual.append(piece_qual)
            else:
                umi, umi_qual = piece, piece_qual
            position = end
        elif kind == 'L':
            # ONT indels shift everything after a linker, so take the length that fits best.
            allowance = 2 if len(value) >= 16 else 1
            best = None
            for length in (len(value), len(value) - 1, len(value) + 1):
                piece = seq[position:position + length]
                if len(piece) == length:
                    distance = edit_distance(piece, value, allowance)
                    if distance <= allowance and (best is None or distance < best[0]):
                        best = (distance, length)
            if best is None:
                return None
            position += best[1]
        else:
            run = poly_t(seq, position)
            if not run:
                return None
            position += run
    return ''.join(barcode), ''.join(barcode_qual), umi, umi_qual, position


def nearest(barcode, onlist, qual=None):
    """The one listed barcode a single substitution away, if there is exactly one.

    With base qualities, the changed base must be low quality (Q <= 20), as in the scRNA workflow.
    """
    if barcode in onlist:
        return barcode, 0
    found = []
    for i, base in enumerate(barcode):
        for alt in 'ACGT':
            candidate = barcode[:i] + alt + barcode[i + 1:]
            if alt != base and candidate in onlist:
                found.append((candidate, i))
    if len(found) != 1:
        return None
    candidate, i = found[0]
    if qual and ord(qual[i]) - 33 > 20:
        return None
    return candidate, 1


def variants(barcode):
    return {barcode[:i] + alt + barcode[i + 1:] for i in range(len(barcode)) for alt in 'ACGT'}


def match(tokens, seq, qual, onlist, rescue=False):
    """Decode one barcode-bearing end. ``onlist`` of None accepts any A/C/G/T barcode."""
    parts = walk(tokens, seq, qual)
    if not parts:
        return None
    barcode, barcode_qual, umi, umi_qual, cut = parts
    if onlist is None:
        return Tag(barcode, umi, umi_qual, cut) if set(barcode) <= set('ACGT') else None
    if barcode in onlist:
        return Tag(barcode, umi, umi_qual, cut)
    if not rescue:
        return None
    hit = nearest(barcode, onlist, barcode_qual or None)
    return Tag(hit[0], umi, umi_qual, cut, 1) if hit else None


def oriented(barcode, reverse):
    return rc(barcode) if reverse else barcode
