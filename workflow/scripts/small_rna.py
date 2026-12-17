"""Short-insert RNA QC. All counts are physical units, never alignment records."""
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

from rna_prepare import reverse_complement

SEED = 9
LOW, HIGH = 18, 35
FIELDS = ['unit_id', 'scope_id', 'length', 'category', 'target', 'match', 'te_strand',
          'te_five_prime_0based', 'genome', 'first_u', 'tenth_a', 'chrom', 'five_prime_0based', 'strand']


def should_screen(rows, mode):
    if mode not in ('auto', 'on', 'off'):
        raise ValueError('small_rna must be auto, on or off')
    if mode != 'auto':
        return mode == 'on'
    sizes, short = Counter(), Counter()
    for row in rows:
        for scope in ('total', row['scope_id']):
            if scope:
                sizes[scope] += 1
                short[scope] += LOW <= row['analysis_length'] <= HIGH
    return any(n >= 50 and 2 * n >= sizes[scope] for scope, n in short.items())


def mature_index(mature):
    index = defaultdict(list)
    for name, sequence in mature.items():
        index[sequence[:8]].append((name, sequence))
    return index


def mature_match(query, index):
    # Preserve the 5' end and seed. Allow a single change OR a 3' length difference.
    hits = defaultdict(set)
    for name, ref in index.get(query[:8], ()):
        delta = len(query) - len(ref)
        if query == ref:
            hits[0].add((name, 'exact'))
        elif 0 < abs(delta) <= 2 and min(len(ref), len(query)) >= LOW and (
                query.startswith(ref) or ref.startswith(query)):
            hits[abs(delta)].add((name, f'3prime_{delta:+d}'))
        elif not delta and sum(a != b for a, b in zip(query, ref)) == 1:
            hits[1].add((name, '1mm'))
    if hits:
        best = min(hits)
        names, changes = zip(*sorted(hits[best]))
        return ('miRNA' if best == 0 else 'miRNA-like', ';'.join(names),
                ';'.join(sorted(set(changes))), '', None)


def panel_hits(queries, references):
    """Ungapped full-length matches with ≤1 mismatch. One of two disjoint seeds must match."""
    seeds = defaultdict(list)
    for q in queries:
        for offset in (0, SEED):
            seeds[q[offset:offset + SEED]].append((q, offset))
    hits = defaultdict(set)
    for name, strand, ref in references:
        for i in range(len(ref) - SEED + 1):
            for query, offset in seeds.get(ref[i:i + SEED], ()):
                start = i - offset
                if start < 0 or start + len(query) > len(ref):
                    continue
                window = ref[start:start + len(query)]
                pos = len(ref) - 1 - start if strand == 'antisense' else start if strand else None
                if window == query:
                    hits[query].add((0, name, strand, pos))
                elif sum(a != b for a, b in zip(query, window)) == 1:
                    hits[query].add((1, name, strand, pos))
    for query, choices in hits.items():
        best = min(choices)[0]
        names = sorted({n for d, n, _, _ in choices if d == best})
        strands = {s for d, _, s, _ in choices if d == best}
        coords = [p for d, _, _, p in choices if d == best]
        yield query, (';'.join(names), 'exact' if best == 0 else '1mm',
                      next(iter(strands)) if len(strands) == 1 else 'ambiguous', coords[0] if len(coords) == 1 else None)


def classify(queries, panel):
    index = mature_index(panel['mature'])
    result = {}
    for q in queries:
        match = mature_match(q, index)
        if match:
            result[q] = match
    structural = ((name, '', seq) for name, seqs in panel['structural'].items() for seq in seqs)
    for q, hit in panel_hits(queries - result.keys(), structural):
        result[q] = ('structural tie' if ';' in hit[0] else hit[0], *hit)
    elements = ((name, strand, ref) for name, seq in panel['te'].items()
                for strand, ref in [('sense', seq), ('antisense', reverse_complement(seq))])
    for q, hit in panel_hits(queries - result.keys(), elements):
        kind = 'piRNA candidate' if 23 <= len(q) <= 29 else 'siRNA-like' if len(q) == 21 else 'other TE'
        result[q] = (kind, *hit)
    return result


def genome_hits(queries, bowtie2, genome):
    """Independent genome evidence. Retain only unambiguous best sites for overlap QC."""
    if not queries:
        return {}
    hits = defaultdict(set)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / 'queries.fa'
        with path.open('w') as handle:
            for i, query in enumerate(queries):
                handle.write(f'>{i}\n{query}\n')
        cmd = [bowtie2, '-x', genome, '-f', '-U', str(path), '--end-to-end',
               '--very-sensitive', '-N', '1', '-L', '9', '-i', 'S,1,0.5', '-k', '10',
               '--ignore-quals', '--mp', '6,6', '--score-min', 'L,-6,0', '--rdg', '20,20',
               '--rfg', '20,20', '--no-unal', '--no-hd', '--no-sq']
        with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as proc:
            for line in proc.stdout:
                cols = line.split('\t')
                q = queries[int(cols[0])]
                reverse = int(cols[1]) & 16
                start = int(cols[3]) - 1
                edits = next(int(c[5:]) for c in cols[11:] if c.startswith('NM:i:'))
                hits[q].add((edits, cols[2], start + (len(q) - 1 if reverse else 0),
                             '-' if reverse else '+'))
        if proc.returncode:
            raise subprocess.CalledProcessError(proc.returncode, cmd)
    result = {}
    for q, sites in hits.items():
        best = min(sites)[0]
        chosen = [x[1:] for x in sites if x[0] == best]
        if len(sites) >= 10 or len(chosen) > 1:
            result[q] = ('multiple_or_capped', '', None, '')
        else:
            result[q] = ('single_best', *chosen[0])
    return result


def overlap_profile(rows, consensus=False):
    # For a plus 5' base at p and minus 5' base at m the inclusive overlap is m-p+1.
    if consensus:
        sites = {(r['target'], r['te_five_prime_0based'], '+' if r['te_strand'] == 'sense' else '-')
                 for r in rows if r['te_five_prime_0based'] is not None}
    else:
        sites = {(r['chrom'], r['five_prime_0based'], r['strand']) for r in rows
                 if r['genome'] == 'single_best'}
    plus = [(c, p) for c, p, strand in sites if strand == '+']
    return [sum((c, p + offset, '-') in sites for c, p in plus) for offset in range(23)]


def summarize(rows):
    pi = [r for r in rows if r['category'] == 'piRNA candidate']
    mir = [r for r in rows if r['category'] in ('miRNA', 'miRNA-like')]
    lengths = defaultdict(Counter)
    for r in rows:
        lengths[r['length']][r['category']] += 1
    return dict(units=len(rows), counts=dict(Counter(r['category'] for r in rows)),
                lengths=dict(sorted(lengths.items())), genome=dict(Counter(r['genome'] for r in rows)),
                first_u=sum(r['first_u'] for r in pi), tenth_a=sum(r['tenth_a'] for r in pi),
                strands=dict(Counter(r['te_strand'] for r in pi)),
                pi_exact=sum(r['match'] == 'exact' for r in pi),
                single_pi=sum(r['genome'] == 'single_best' for r in pi),
                overlaps=overlap_profile(pi), te_overlaps=overlap_profile(pi, True),
                single_te=sum(r['te_five_prime_0based'] is not None for r in pi),
                mirna_exact=dict(Counter(r['target'] for r in mir if r['category'] == 'miRNA')),
                mirnas=dict(Counter(r['target'] for r in mir).most_common()),
                elements=dict(Counter(r['target'] for r in pi if ';' not in r['target']).most_common()))


COUNT_FIELDS = ['scope_id', 'category', 'target', 'match', 'te_strand', 'units',
                'screened_units', 'per_million_screened']


def count_rows(evidence):
    counts, sizes = Counter(), Counter()
    for row in evidence:
        if row['genome'] == 'not_screened':
            continue
        for scope in ('total', row['scope_id']):
            sizes[scope] += 1
            counts[scope, row['category'], row['target'], row['match'], row['te_strand']] += 1
    for key, n in sorted(counts.items()):
        size = sizes[key[0]]
        yield dict(zip(COUNT_FIELDS, (*key, n, size, round(n * 1e6 / size, 3))))


def screen(rows, records, panel_path, genome, bowtie2):
    raw = Path(panel_path).read_bytes()
    panel = json.loads(raw)
    if panel['assembly'] != 'dm6' or panel['schema'] != 1:
        raise ValueError('Expected a dm6 small RNA reference panel, schema 1')
    by_id = {r['unit_id']: r for r in rows}
    seqs = {}
    for name, sequence, _ in records:
        orientation = by_id[name]['orientation']
        if (LOW <= len(sequence) <= HIGH and not set(sequence) - set('ACGT')
                and orientation in ('p5_to_p7', 'p7_to_p5')):
            seqs[name] = reverse_complement(sequence) if orientation == 'p7_to_p5' else sequence
    queries = set(seqs.values())
    matches = classify(queries, panel)
    sites = genome_hits(sorted(queries), bowtie2, genome)
    evidence, scopes = [], defaultdict(list)
    for r in rows:
        name, size = r['unit_id'], r['analysis_length']
        q = seqs.get(name)
        mapping, chrom, pos, strand = sites.get(q, ('unmapped' if q else 'not_screened', '', None, ''))
        if not LOW <= size <= HIGH:
            fallback = 'outside window'
        elif not q:
            fallback = 'unresolved input'
        else:
            fallback = 'other mapped' if mapping != 'unmapped' else 'unclassified'
        kind, target, match, direction, te_pos = matches.get(q, (fallback, '', '', '', None))
        row = dict(unit_id=name, scope_id=r['scope_id'] or 'unassigned', length=size,
                   category=kind, target=target, match=match, te_strand=direction, te_five_prime_0based=te_pos,
                   genome=mapping, first_u=int(q[0] == 'T') if q else None,
                   tenth_a=int(q[9] == 'A') if q else None, chrom=chrom, five_prime_0based=pos, strand=strand)
        evidence.append(row)
        scopes[row['scope_id']].append(row)
    summary = {'panel_sha256': hashlib.sha256(raw).hexdigest(), 'sources': panel['sha256'],
               'assembly': panel['assembly'], 'scopes': {'total': summarize(evidence)}}
    for scope in sorted(scopes):
        summary['scopes'][scope] = summarize(scopes[scope])
    # Never create apparent ping-pong pairs by mixing independent libraries.
    assigned = [v for k, v in summary['scopes'].items() if k not in ('total', 'unassigned')]
    if assigned:
        for key in ('overlaps', 'te_overlaps'):
            summary['scopes']['total'][key] = [sum(values) for values in zip(*(v[key] for v in assigned))]
    summary['within_assigned_scopes'] = bool(assigned)
    return summary, evidence
