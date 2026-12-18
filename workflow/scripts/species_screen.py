"""Length-aware competitive genome screening shared by every assay.

One policy covers all insert lengths. Long inserts keep the local-alignment rule
(30 aligned bases, 70% coverage, 85% identity). Inserts up to ``SHORT_MAX_BP`` are
placed by full-length matches whose allowed number of edits follows from the
panel size: a match is accepted only if a random sequence of that aligned length
would match any panel genome with at most that many edits less than ``rate``
of the time (default 1%). With the nine-genome default panel (10.3 Gb without N) this gives exact
matches from 21 nt, one edit from 24 nt, two from 27 nt and three from 29 nt.

Every insert without a confident call receives one reason, so reports can say
why it stayed unresolved.
"""
from __future__ import annotations

import collections
import math
import re
import subprocess
import tempfile
from pathlib import Path
from typing import NamedTuple

RANDOM_MATCH_RATE = 0.01
SHORT_MAX_BP = 50
MAX_END_TO_END_EDITS = 3
MIN_SHORT_COVERAGE = 0.75
STANDARD_MIN_ALIGNED = 30
STANDARD_MIN_COVERAGE = 0.70
STANDARD_MAX_DIVERGENCE = 0.15
# Required lead over the next genome: one edit or one unexplained base in the short-insert
# modes; in the long-insert local mode about one mismatch or three soft-clipped bases.
LEAD = 6
LOW_COMPLEXITY_DUST = 2.5

# Ordered from "almost a call" to "never screened"; used when two ends disagree.
REASONS = ('partial_match', 'too_divergent', 'low_complexity', 'no_alignment', 'unknown_bases', 'too_short')
REASON_LABELS = {
    'too_short': 'Too short to place',
    'unknown_bases': 'Contains unknown bases',
    'low_complexity': 'Low-complexity sequence',
    'too_divergent': 'Too many differences for its length',
    'partial_match': 'Only part of the insert matches',
    'no_alignment': 'No alignment in any panel genome',
}
# Shown mid-sentence ("Ambiguous inserts: ..."), so lower case except names.
AMBIGUOUS_REASONS = {'shared_sequence': 'equally good match in several genomes',
                     'low_complexity': 'low-complexity sequence',
                     'discordant_ends': 'Micro-C ends match different genomes'}


class Hit(NamedTuple):
    species: str
    score: int
    eligible: bool
    window: tuple | None
    reason: str = ''
    multi: bool = False


def dust(sequence):
    """Whole-read DUST score: repeated triplets per triplet. Random 21-mers score ~0.2, poly-A ~9."""
    if len(sequence) < 5:
        return 0.0
    counts = collections.Counter(sequence[i:i + 3] for i in range(len(sequence) - 2))
    return sum(n * (n - 1) / 2 for n in counts.values()) / (len(sequence) - 3)


def low_complexity(sequence):
    """Only meaningful for short inserts: the whole-read score grows with length (~(L-2)/128)."""
    return dust(sequence) > LOW_COMPLEXITY_DUST


def genome_bp(prefix):
    """Unambiguous bases of a Bowtie 2 index, from its 2-bit sequence file (four bases per byte).

    This needs no external tool and excludes N runs, where no random match can occur.
    """
    for suffix in ('.4.bt2', '.4.bt2l'):
        path = Path(str(prefix) + suffix)
        if path.is_file():
            return 4 * path.stat().st_size
    raise ValueError(f'Bowtie 2 index {prefix} has no .4.bt2 sequence file')


class Policy:
    def __init__(self, panel_bp, rate=RANDOM_MATCH_RATE, short_max=SHORT_MAX_BP):
        if panel_bp <= 0 or not 0 < rate < 1:
            raise ValueError('Species screen needs a positive panel size and a rate between 0 and 1')
        self.panel_bp, self.rate, self.short_max = int(panel_bp), rate, int(short_max)
        self._max_edits = {}
        self.min_length = next((n for n in range(1, self.short_max + 1) if self.max_edits(n) >= 0), None)
        if self.min_length is None:
            raise ValueError('No insert up to the short-insert limit can be placed at this rate')

    def expected(self, aligned, edits):
        """Expected random full-length matches on both strands of the whole panel."""
        ways = sum(math.comb(aligned, i) * 3 ** i for i in range(edits + 1))
        return 2 * self.panel_bp * ways / 4 ** aligned

    def accepts(self, aligned, edits, length=None):
        """A clipped match could start at any of length - aligned + 1 offsets, so it is tested that often."""
        offsets = 1 if length is None else length - aligned + 1
        return aligned >= self.min_length and offsets * self.expected(aligned, edits) <= self.rate

    def max_edits(self, aligned):
        if aligned not in self._max_edits:
            allowed = -1
            for edits in range(aligned // 2 + 1):
                if self.expected(aligned, edits) > self.rate:
                    break
                allowed = edits
            self._max_edits[aligned] = allowed
        return self._max_edits[aligned]

    def thresholds(self, limit=MAX_END_TO_END_EDITS):
        return [{'edits': e, 'min_length': next(n for n in range(self.min_length, 200) if self.max_edits(n) >= e)}
                for e in range(limit + 1)]

    def describe(self):
        return {'random_match_rate': self.rate, 'panel_bp': self.panel_bp, 'short_max_bp': self.short_max,
                'min_length': self.min_length, 'thresholds': self.thresholds(),
                'minimum_short_coverage': MIN_SHORT_COVERAGE,
                'standard': {'min_aligned': STANDARD_MIN_ALIGNED, 'min_coverage': STANDARD_MIN_COVERAGE,
                             'max_divergence': STANDARD_MAX_DIVERGENCE}}


def cigar_ops(cigar):
    return [(int(n), op) for n, op in re.findall(r'(\d+)([MIDNSHP=X])', cigar)]


def tags(fields):
    return {t[:2]: int(t[5:]) for t in fields[11:] if t[:2] in ('AS', 'XS', 'NM') and t[2:5] == ':i:'}


def window(fields):
    mq = int(fields[4])
    return (fields[2], (int(fields[3]) - 1) // 10000) if 20 <= mq < 255 else None


def standard_hit(species, fields):
    ops = collections.Counter()
    for n, op in cigar_ops(fields[5]):
        ops[op] += n
    aligned = sum(ops[k] for k in 'M=XI')
    t = tags(fields)
    length = len(fields[9])
    if aligned < STANDARD_MIN_ALIGNED or aligned < STANDARD_MIN_COVERAGE * length:
        eligible, reason = False, 'partial_match'
    elif t['NM'] > STANDARD_MAX_DIVERGENCE * (aligned + ops['D']):
        eligible, reason = False, 'too_divergent'
    else:
        eligible, reason = True, ''
    return Hit(species, t['AS'], eligible, window(fields), reason, t.get('XS') == t['AS'])


def end_to_end_hit(species, fields, policy):
    t = tags(fields)
    edits = -t['AS'] // LEAD
    length = len(fields[9])
    eligible = edits <= policy.max_edits(length)
    return Hit(species, -LEAD * edits, eligible, window(fields), '' if eligible else 'too_divergent',
               t.get('XS') == t['AS'])


def local_hit(species, fields, policy):
    """Clipped ends count as unexplained bases, like edits, so scores stay comparable."""
    ops = cigar_ops(fields[5])
    clipped = sum(n for n, op in ops if op == 'S')
    length = len(fields[9])
    aligned = length - clipped
    edits = tags(fields)['NM']
    eligible = aligned >= MIN_SHORT_COVERAGE * length and policy.accepts(aligned, edits, length)
    reason = '' if eligible else 'partial_match' if clipped else 'too_divergent'
    return Hit(species, -LEAD * (clipped + edits), eligible, window(fields), reason, False)


MODES = {
    'standard': ['--very-sensitive-local'],
    'end_to_end': ['--end-to-end', '--very-sensitive', '-N', '0', '-L', '16', '-i', 'S,1,0.50',
                   '--ignore-quals', '--mp', '6,6', '--np', '6', '--rdg', '0,6', '--rfg', '0,6',
                   '--score-min', f'L,{-LEAD * MAX_END_TO_END_EDITS},0'],
    'local': ['--local', '--very-sensitive-local', '-N', '0', '-L', '12', '-i', 'S,1,0.50',
              '--ignore-quals', '--ma', '2', '--mp', '6,6', '--np', '6', '--rdg', '6,6', '--rfg', '6,6'],
}


def run_mode(mode, fasta, indexes, bowtie2, threads, parse, extra=()):
    found = collections.defaultdict(dict)
    for species, prefix in indexes.items():
        # --mm maps the index instead of copying it, so the passes over one genome share its pages.
        cmd = [bowtie2, *MODES[mode], *extra, '--mm', '--no-unal', '--no-hd', '-f', '-p', str(threads),
               '-x', str(prefix), '-U', str(fasta)]
        with tempfile.TemporaryFile('w+') as errors, \
                subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=errors, text=True) as process:
            for line in process.stdout:
                fields = line.rstrip('\n').split('\t')
                if int(fields[1]) & (4 | 256 | 2048):
                    continue
                found[int(fields[0])][species] = parse(species, fields)
            if process.wait():
                errors.seek(0)
                raise RuntimeError(f'Species screen failed for {species} ({mode}): {errors.read()[-2000:]}')
    return found


def write_fasta(path, records):
    with Path(path).open('w') as handle:
        for i, sequence in records:
            handle.write(f'>{i}\n{sequence}\n')


def screen(sequences, indexes, bowtie2, threads, workdir, *, rate=RANDOM_MATCH_RATE,
           short_max=SHORT_MAX_BP, panel_bp=None):
    """Return per-query hits, per-query notes and the short-insert policy.

    ``sequences`` may contain ``None`` or ``''`` for absent queries such as an
    empty prepared RNA insert. Notes are '' or one of too_short, unknown_bases and
    low_complexity. Too-short and unknown-base queries are not aligned.
    """
    workdir = Path(workdir)
    hits = [[] for _ in sequences]
    notes = [''] * len(sequences)
    short, long = [], []
    for i, sequence in enumerate(sequences):
        sequence = (sequence or '').upper()
        if len(sequence) <= short_max:
            short.append((i, sequence))
            if sequence and low_complexity(sequence):
                notes[i] = 'low_complexity'
        else:
            long.append((i, sequence))
    policy = None
    if short:
        if panel_bp is None:
            panel_bp = sum(genome_bp(prefix) for prefix in indexes.values())
        policy = Policy(panel_bp, rate, short_max)
        queued = []
        for i, sequence in short:
            if len(sequence) < policy.min_length:
                notes[i] = 'too_short'
            elif set(sequence) - set('ACGT'):
                notes[i] = 'unknown_bases'
            else:
                queued.append((i, sequence))
        if queued:
            fasta = workdir / 'species_short.fa'
            write_fasta(fasta, queued)
            first = run_mode('end_to_end', fasta, indexes, bowtie2, threads,
                             lambda s, f: end_to_end_hit(s, f, policy))
            retry = [(i, s) for i, s in queued if not any(h.eligible for h in first.get(i, {}).values())]
            second = {}
            if retry:
                write_fasta(fasta, retry)
                second = run_mode('local', fasta, indexes, bowtie2, threads,
                                  lambda s, f: local_hit(s, f, policy),
                                  ['--score-min', f'C,{2 * policy.min_length - 8}'])
            fasta.unlink(missing_ok=True)
            for i, _ in queued:
                merged = dict(first.get(i, {}))
                for species, hit in second.get(i, {}).items():
                    old = merged.get(species)
                    # An accepted local hit beats a better-scoring end-to-end hit that failed the length rule.
                    if old is None or (hit.eligible, hit.score) > (old.eligible, old.score):
                        merged[species] = hit
                hits[i] = list(merged.values())
    if long:
        fasta = workdir / 'species_long.fa'
        write_fasta(fasta, long)
        found = run_mode('standard', fasta, indexes, bowtie2, threads, standard_hit)
        fasta.unlink(missing_ok=True)
        for i, _ in long:
            hits[i] = list(found.get(i, {}).values())
    return hits, notes, policy.describe() if policy else None
