"""Build the offline dm6 small RNA panel from miRBase, FlyBase and TE consensus FASTA."""
import argparse
from collections import defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import re

from rna_prepare import reverse_complement


def lines(path):
    with (gzip.open(path, 'rt') if path.suffix == '.gz' else path.open()) as handle:
        yield from handle


def fasta(path):
    name, seq = None, []
    for line in lines(path):
        if line.startswith('>'):
            if name:
                yield name, ''.join(seq)
            name, seq = line[1:].split()[0], []
        else:
            seq.append(line.strip().upper().replace('U', 'T'))
    if name:
        yield name, ''.join(seq)


def structural_rnas(gtf, genome):
    # FlyBase GTF and FASTA must use the same sequence names, including rDNA.
    kinds, exons = {}, defaultdict(list)
    for line in lines(gtf):
        if line.startswith('#'):
            continue
        chrom, _, kind, left, right, _, strand, _, attrs = line.rstrip().split('\t')
        if kind not in {'tRNA', 'rRNA', 'snRNA', 'snoRNA', 'exon'}:
            continue
        tid = re.search(r'transcript_id "([^"]+)"', attrs)[1]
        if kind == 'exon':
            exons[tid].append((chrom, int(left) - 1, int(right)))
        else:
            kinds[tid] = kind, strand
    wanted = {c for tid in kinds for c, _, _ in exons[tid]}
    refs = {name: seq for name, seq in fasta(genome) if name in wanted}
    result = defaultdict(set)
    for tid, (kind, strand) in kinds.items():
        seq = ''.join(refs[c][a:b] for c, a, b in sorted(exons[tid]))
        if not seq:
            raise ValueError('Missing exons for ' + tid)
        if strand == '-':
            seq = reverse_complement(seq)
        if kind == 'tRNA' and not seq.endswith('CCA'):
            seq += 'CCA'
        result[kind].add(seq)
    return {key: sorted(values) for key, values in result.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ('mature', 'te', 'gtf', 'genome', 'output'):
        parser.add_argument('--' + arg, type=Path, required=True)
    args = parser.parse_args()
    panel = {
        'schema': 1, 'assembly': 'dm6',
        'sha256': {key: hashlib.sha256(path.read_bytes()).hexdigest()
                   for key, path in vars(args).items() if key != 'output'},
        'mature': {k: v for k, v in fasta(args.mature) if k.startswith('dme-')},
        'te': {k.split('#')[0]: v for k, v in fasta(args.te)},
        'structural': structural_rnas(args.gtf, args.genome),
    }
    if not panel['mature'] or not panel['te'] or not {'rRNA', 'tRNA'} <= panel['structural'].keys():
        raise ValueError('Incomplete D. melanogaster panel')
    args.output.write_text(json.dumps(panel, sort_keys=True) + '\n')


if __name__ == '__main__':
    main()
