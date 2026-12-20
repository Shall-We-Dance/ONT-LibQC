"""Small RNA classification for RNA-seq libraries, for any assembly.

Every unit counts once, as a physical adapter-bounded unit. Inputs are generic:
the host Bowtie 2 or STAR index, the reference GTF already loaded by RNA QC, an optional
RepeatMasker ``.out`` table and the miRBase mature sequences of the organism.
There are no organism-specific panels or rules. A missing optional resource
removes the matching classes, and the report names it.

Evidence order for each 18-35 nt unit:
1. Mature miRBase sequence (exact, or a 3' length or single-base variant).
2. Host-genome placement: full-length matches in the best edit stratum, up to
   ``MAX_LOCI`` loci. Allowed edits follow the random-match policy of the
   species screen, applied to the host genome alone.
3. Annotation of all best loci in a fixed priority: sense-strand structural
   RNA genes, miRNA and piRNA genes, then repeats (RepeatMasker), then
   protein-coding and lncRNA genes. Repeat-derived units are split by length into
   siRNA-like and piRNA-candidate units; organisms without a piRNA pathway
   (plants, fungi) get siRNA-like units only.
Units that cannot be placed keep the placement reason (too short, no match,
too divergent), so the report can explain them.
"""
from collections import Counter, defaultdict
import bisect
import gzip
import hashlib
import re
import subprocess
import tempfile
from pathlib import Path

from rna_prepare import reverse_complement
from species_screen import Policy, genome_bp

LOW, HIGH = 18, 35
# Inclusive nt windows. Discrete modes such as nematode 22G and 26G stay separate.
SIZE_PRESETS = {
    'dme': ('23-29', '21'), 'dre': ('25-30', '20-22'),
    'mmu': ('24-32', '20-22'), 'hsa': ('24-32', '20-22'), 'bta': ('24-32', '20-22'),
    'cel': ('21', '22,26'), 'ath': ('', '21-22,24'),
}
MAX_LOCI = 100
MAX_EDITS = 2

# Assembly to miRBase organism code. Data only; extend it for new references or
# set ``small_rna_mirbase_species`` on the reference.
MIRBASE_SPECIES = {
    'dm6': 'dme', 'dm3': 'dme', 'hg38': 'hsa', 'hg19': 'hsa', 'hs1': 'hsa', 'GRCh38': 'hsa',
    'mm39': 'mmu', 'mm10': 'mmu', 'GRCm39': 'mmu', 'rn8': 'rno', 'rn7': 'rno', 'ce11': 'cel',
    'WBcel235': 'cel', 'GRCz12ab': 'dre', 'GRCz11': 'dre', 'danRer11': 'dre', 'TAIR10': 'ath',
    'ARS_UCD2': 'bta', 'ARS-UCD2.0': 'bta', 'TAIR10.1': 'ath', 'ARS-UCD1.2': 'bta', 'galGal6': 'gga', 'GRCg7b': 'gga',
}

# Plants, green algae and fungi have no piRNA pathway. They are recognised by miRBase organism
# code or by assembly name; ``small_rna_pirna`` on the reference overrides both.
NO_PIRNA_SPECIES = {'ath', 'aly', 'bna', 'osa', 'zma', 'sbi', 'bdi', 'tae', 'hvu', 'gma', 'mtr', 'sly', 'stu',
                    'nta', 'vvi', 'ptc', 'ppt', 'cre'}
NO_PIRNA_ASSEMBLY = re.compile(r'(?:TAIR|Araport|IRGSP|MSU|B73|Zm-|Wm82|IWGSC|sacCer|R64|ASM294)', re.IGNORECASE)


def has_pirna_pathway(assembly, species=None):
    return not (species in NO_PIRNA_SPECIES or NO_PIRNA_ASSEMBLY.match(assembly or ''))

def parse_lengths(spec):
    if not spec:
        return set()
    if not re.fullmatch(r'[0-9]{2}(?:-[0-9]{2})?(?:,[0-9]{2}(?:-[0-9]{2})?)*', str(spec)):
        raise ValueError('Expected sizes such as 21, 23-29 or 22,26')
    lengths = set()
    for item in str(spec).split(','):
        bounds = list(map(int, item.split('-')))
        if not LOW <= bounds[0] <= bounds[-1] <= HIGH:
            raise ValueError('Small RNA lengths must be ordered within 18–35 nt')
        lengths.update(range(bounds[0], bounds[-1] + 1))
    return lengths


def length_sets(assembly, species, pirna, pi=None, si=None):
    default_pi, default_si = SIZE_PRESETS.get(species, ('23-32', '20-22' if pirna else '20-24'))
    if assembly.startswith(('sacCer', 'R64')):
        default_si = ''
    if pi is not None and not pirna:
        raise ValueError('piRNA is disabled for this reference')
    p = parse_lengths(pi if pi is not None else (default_pi or '23-32') if pirna else '')
    s = parse_lengths(si if si is not None else default_si)
    if p & s:
        raise ValueError('piRNA and siRNA lengths must not overlap')
    return p, s


STRUCTURAL = ('rRNA', 'mt-rRNA', 'tRNA', 'snRNA', 'snoRNA')
REPEAT_STRUCTURAL = {'rRNA': 'rRNA', 'tRNA': 'tRNA', 'snRNA': 'snRNA', 'scRNA': 'other ncRNA',
                     'srpRNA': 'other ncRNA', 'RNA': 'other ncRNA'}
# Some tables file 5S and other rRNA under the generic class "RNA" (dm6: 5S_DM).
RRNA_NAME = re.compile(r'rRNA|(?:^|[_-])(?:5S|5\.8S|5_8S|LSU|SSU)(?:[_-]|$)', re.IGNORECASE)
TE_CLASSES = {'LINE', 'SINE', 'LTR', 'DNA', 'RC', 'Retroposon', 'Unknown'}

# Class shown in the small RNA panel -> key in the RNA family distribution.
FAMILY = {
    'miRNA': 'miRNA', 'miRNA-like': 'miRNA', 'miRNA locus': 'miRNA',
    'piRNA candidate': 'piRNA', 'piRNA locus': 'piRNA', 'siRNA-like': 'siRNA', 'other repeat': 'repeat',
    'rRNA': 'rRNA', 'mt-rRNA': 'mt-rRNA', 'mt-mRNA': 'mt-mRNA', 'tRNA': 'tRNA', 'snRNA': 'snRNA', 'snoRNA': 'snoRNA',
    'other ncRNA': 'other', 'protein-coding exon': 'protein_coding', 'lncRNA': 'lncRNA',
    'protein-coding intron': 'protein_coding', 'other gene': 'other', 'intergenic': 'unknown',
    'unplaced': 'unknown',
}
# Locus classes in priority order when best loci disagree.
PRIORITY = ('rRNA', 'mt-rRNA', 'tRNA', 'snRNA', 'snoRNA', 'other ncRNA', 'miRNA locus', 'piRNA locus',
            'mt-mRNA', 'piRNA candidate', 'siRNA-like', 'other repeat', 'protein-coding exon', 'lncRNA',
            'protein-coding intron', 'other gene', 'intergenic')
PLACEMENT = ('unique', 'multiple', 'too_many_loci', 'too_divergent', 'no_match', 'too_short', 'not_screened')
PLACEMENT_LABELS = {
    'unique': 'One best locus', 'multiple': f'2–{MAX_LOCI} equally good loci',
    'too_many_loci': f'More than {MAX_LOCI} loci',
    'too_divergent': 'Too many differences for its length', 'no_match': 'No full-length match in the genome',
    'too_short': 'Too short to place in this genome', 'not_screened': 'Outside 18–35 nt or unknown bases',
}
FIELDS = ['unit_id', 'scope_id', 'length', 'category', 'family', 'target', 'match', 'placement', 'loci',
          'repeat_orientation', 'first_u', 'tenth_a', 'chrom', 'five_prime_0based', 'strand']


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


def open_text(path):
    return gzip.open(path, 'rt') if str(path).endswith('.gz') else open(path)


def read_mature(path, species):
    mature = {}
    if not path or not species:
        return mature
    name = None
    with open_text(path) as handle:
        for line in handle:
            if line.startswith('>'):
                name = line[1:].split()[0]
                name = name if name.startswith(species + '-') else None
            elif name:
                mature[name] = mature.get(name, '') + line.strip().upper().replace('U', 'T')
    return mature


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
        return ('miRNA' if best == 0 else 'miRNA-like', ';'.join(names), ';'.join(sorted(set(changes))))
    return None


def cigar_length(cigar, ops):
    return sum(int(n) for n, op in re.findall(r'(\d+)([MIDNSHP=X])', cigar) if op in ops)


def align(queries, bowtie2, genome, threads, max_edits):
    """End-to-end alignments with at most ``max_edits`` edits: query -> [(edits, chrom, start, end, strand)]."""
    sites = defaultdict(list)
    with tempfile.TemporaryDirectory() as tmp:
        path, log = Path(tmp) / 'queries.fa', Path(tmp) / 'bowtie2.log'
        path.write_text(''.join(f'>{i}\n{q}\n' for i, q in enumerate(queries)))
        cmd = [bowtie2, '-x', str(genome), '-f', '-U', str(path), '--end-to-end', '--very-sensitive',
               '-N', '0', '-L', '16', '-i', 'S,1,0.50', '-k', str(MAX_LOCI + 1), '--ignore-quals',
               '--mp', '6,6', '--np', '6', '--score-min', f'L,{-6 * max_edits},0', '--rdg', '0,6', '--rfg', '0,6',
               '--mm', '--no-unal', '--no-hd', '-p', str(threads)]
        with log.open('w') as errors, subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=errors, text=True) as proc:
            for line in proc.stdout:
                cols = line.split('\t')
                q = queries[int(cols[0])]
                edits = -next(int(c[5:]) for c in cols[11:] if c.startswith('AS:i:')) // 6
                start = int(cols[3]) - 1
                end = start + cigar_length(cols[5], 'MD=X')
                sites[q].append((edits, cols[2], start, end, '-' if int(cols[1]) & 16 else '+'))
        if proc.returncode:
            raise RuntimeError(f'Bowtie 2 small RNA placement failed: {log.read_text()[-2000:]}')
    return sites


def align_starlong(queries, executable, genome, threads, max_edits):
    """Map inserts end to end without splicing. STAR flags reads above the locus limit."""
    sites = defaultdict(list)
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        path = work / 'queries.fa'
        path.write_text(''.join(f'>{i}\n{q}\n' for i, q in enumerate(queries)))
        cmd = [executable, '--genomeDir', str(genome), '--readFilesIn', str(path),
               '--runThreadN', str(threads), '--outFileNamePrefix', str(work / 'short.'),
               '--outSAMtype', 'SAM', '--outSAMattributes', 'NH', 'HI', 'AS', 'NM',
               '--alignEndsType', 'EndToEnd', '--alignIntronMax', '1',
               '--alignSJoverhangMin', '999', '--alignSJDBoverhangMin', '999',
               '--outFilterMismatchNmax', str(max_edits), '--outFilterMismatchNoverLmax', '1',
               '--outFilterMatchNmin', '1', '--outFilterMatchNminOverLread', '0',
               '--outFilterScoreMinOverLread', '0', '--outFilterMultimapScoreRange', '0',
               '--winAnchorMultimapNmax', '1000', '--seedPerWindowNmax', '1000',
               '--seedPerReadNmax', '10000', '--alignTranscriptsPerWindowNmax', '1000',
               '--alignTranscriptsPerReadNmax', '10000', '--seedMultimapNmax', '1000',
               '--outFilterMultimapNmax', str(MAX_LOCI), '--outSAMunmapped', 'Within']
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
        with (work / 'short.Aligned.out.sam').open() as handle:
            for line in handle:
                if line.startswith('@'):
                    continue
                cols = line.rstrip().split('\t')
                q, flag, cigar = queries[int(cols[0])], int(cols[1]), cols[5]
                if flag & 4:
                    if 'uT:A:3' in cols[11:]:
                        sites[q] = None  # STAR suppressed a read above the multimap limit.
                    continue
                if any(op in cigar for op in 'NSH') or flag & 2048:
                    continue
                edits = next(int(c[5:]) for c in cols[11:] if c.startswith('NM:i:'))
                if edits <= max_edits:
                    start = int(cols[3]) - 1
                    end = start + cigar_length(cigar, 'MD=X')
                    sites[q].append((edits, cols[2], start, end, '-' if flag & 16 else '+'))
    return sites


def place(queries, executable, genome, policy, threads=4, *, mapper='bowtie2'):
    """Full-length host placement. Returns query -> (status, [(chrom, start, end, strand)])."""
    result, eligible = {}, []
    for q in queries:
        if len(q) < policy.min_length:
            result[q] = ('too_short', [])
        else:
            eligible.append(q)
    if not eligible:
        return result
    if mapper == 'starlong':
        sites = align_starlong(eligible, executable, genome, threads, MAX_EDITS)
    elif mapper == 'bowtie2':
        sites = align(eligible, executable, genome, threads, MAX_EDITS)
    else:
        raise ValueError('Unknown small RNA aligner')
    # A capped search (more than MAX_LOCI reports) can mix edit levels and miss best loci.
    # Repeat it allowing only the best level, so those loci are complete or truly too many.
    capped = defaultdict(list)
    for q in eligible:
        found = sites.get(q, ())
        if found is None:
            result[q] = ('too_many_loci', [])
        elif mapper == 'bowtie2' and len(found) > MAX_LOCI:
            best = min(x[0] for x in found)
            if best <= policy.max_edits(len(q)):
                capped[best].append(q)
    for best, group in capped.items():
        again = align(group, executable, genome, threads, best)
        for q in group:
            if again.get(q):
                sites[q] = again[q]
    for q in eligible:
        if q in result:
            continue
        found = sites.get(q)
        if not found:
            result[q] = ('no_match', [])
            continue
        best = min(x[0] for x in found)
        loci = sorted({x[1:] for x in found if x[0] == best})
        if best > policy.max_edits(len(q)):
            result[q] = ('too_divergent', [])
        elif len(found) > MAX_LOCI:
            result[q] = ('too_many_loci', loci[:MAX_LOCI])
        else:
            result[q] = ('unique' if len(loci) == 1 else 'multiple', loci)
    return result


class Repeats:
    """RepeatMasker intervals overlapping a fixed set of loci, read in one streaming pass."""

    def __init__(self, path, loci):
        self.hits = defaultdict(list)
        self.te_sites = defaultdict(set)
        self.contigs = set()  # contigs named in the table, to detect naming mismatches
        if not path or not loci:
            return
        by_chrom = defaultdict(list)
        for locus in loci:
            by_chrom[locus[0]].append(locus)
        index = {}
        for chrom, values in by_chrom.items():
            values.sort(key=lambda x: x[1])
            index[chrom] = values, [x[1] for x in values]
        width = HIGH + 2
        with open_text(path) as handle:
            for line in handle:
                fields = line.split()
                if len(fields) < 11 or not fields[0].isdigit():
                    continue
                self.contigs.add(fields[4])
                if fields[4] not in index:
                    continue
                rows, starts = index[fields[4]]
                left, right = int(fields[5]) - 1, int(fields[6])
                strand = '-' if fields[8] == 'C' else '+'
                kind = fields[10].split('/')[0].rstrip('?')
                for locus in rows[bisect.bisect_left(starts, left - width):bisect.bisect_left(starts, right)]:
                    if locus[2] > left and locus[1] < right:
                        self.hits[locus].append((kind, fields[9], strand))
                        five = locus[1] if locus[3] == '+' else locus[2] - 1
                        if kind in TE_CLASSES and left <= five < right:
                            self.te_sites[locus].add((chrom, left, right, fields[9], strand))


def repeat_structural(kind, name):
    if kind == 'RNA' and RRNA_NAME.search(name):
        return 'rRNA'
    return REPEAT_STRUCTURAL.get(kind)


def locus_class(locus, annotation, repeats, length, pirna=True, sizes=None):
    """Highest-priority class at one locus, its target and the orientation to a repeat."""
    chrom, start, end, strand = locus
    pi, si = sizes if sizes is not None else length_sets("", None, pirna)
    genes = []
    for gene in annotation.query(chrom, [(start, end)]) if annotation else ():
        genes.append((gene.family, gene.name, gene.strand == strand, any(a < end and b > start for a, b in gene.exons)))
    found = repeats.hits.get(locus, ())
    for family in STRUCTURAL:
        names = sorted({name for fam, name, sense, _ in genes if fam == family and sense})
        if names:
            return family, ';'.join(names), ''
    structural = sorted({(repeat_structural(kind, name), name) for kind, name, rstrand in found
                         if kind in REPEAT_STRUCTURAL and rstrand == strand})
    if structural:
        kind = min((k for k, _ in structural), key=PRIORITY.index)
        return kind, ';'.join(sorted({n for k, n in structural if k == kind})), ''
    for family, kind in (('miRNA', 'miRNA locus'), ('piRNA', 'piRNA locus')):
        if family == 'piRNA' and sizes is not None and length not in pi:
            continue
        names = sorted({name for fam, name, sense, _ in genes if fam == family and sense})
        if names:
            return kind, ';'.join(names), ''
    mito = sorted({g[1] for g in genes if g[0] == 'mt-mRNA' and g[3]})
    if mito:
        return 'mt-mRNA', ';'.join(mito), ''
    te = [r for r in found if r[0] in TE_CLASSES]
    if te:
        orientation = {'sense' if r[2] == strand else 'antisense' for r in te}
        if length in pi:
            kind = 'piRNA candidate'
        elif length in si:
            kind = 'siRNA-like'
        else:
            kind = 'other repeat'
        return kind, ';'.join(sorted({r[1] for r in te})), orientation.pop() if len(orientation) == 1 else 'ambiguous'
    if found:
        return 'other repeat', ';'.join(sorted({r[1] for r in found})), ''
    coding = [g for g in genes if g[0] in ('protein_coding', 'mt-mRNA')]  # mt-mRNA here: intronic overlap only
    if any(g[3] for g in coding):
        return 'protein-coding exon', ';'.join(sorted({g[1] for g in coding if g[3]})), ''
    lnc = [g for g in genes if g[0] == 'lncRNA']
    if lnc:
        return 'lncRNA', ';'.join(sorted({g[1] for g in lnc})), ''
    if coding:
        return 'protein-coding intron', ';'.join(sorted({g[1] for g in coding})), ''
    if genes:
        return 'other gene', ';'.join(sorted({g[1] for g in genes})), ''
    return 'intergenic', '', ''


def combine(classes):
    """The highest-priority class over all best loci. Targets and orientations must agree to be kept."""
    kind = min({c[0] for c in classes}, key=PRIORITY.index)
    chosen = [c for c in classes if c[0] == kind]
    targets, orientations = {c[1] for c in chosen}, {c[2] for c in chosen}
    return (kind, targets.pop() if len(targets) == 1 else 'multiple',
            orientations.pop() if len(orientations) == 1 else 'ambiguous')


def ten_nt_pairs(sites):
    """Count distinct opposite-strand pairs with a 10 nt inclusive 5′ overlap."""
    pairs = set()
    for (element, pos, strand), plus in sites.items():
        if strand == '+':
            for b in sites.get((element, pos + 9, '-'), ()):
                pairs.update((min(a, b), max(a, b)) for a in plus if a != b)
    return len(pairs)


def te_strands(rows):
    counts = {strand: dict(units=0, first_u=0, tenth_a=0) for strand in ('sense', 'antisense')}
    for row in rows:
        strand = row['repeat_orientation']
        if row['category'] == 'piRNA candidate' and strand in counts:
            counts[strand]['units'] += 1
            counts[strand]['first_u'] += row['first_u']
            counts[strand]['tenth_a'] += row['tenth_a']
    return counts


def summarize(rows, pirna=True):
    screened = [r for r in rows if r['placement'] != 'not_screened']
    pi = [r for r in rows if r['category'] in ('piRNA candidate', 'piRNA locus')]
    # Repeat orientation and element ranking describe piRNA candidates, or siRNA-like units without piRNAs.
    repeat_class = 'piRNA candidate' if pirna else 'siRNA-like'
    te_pi = [r for r in rows if r['category'] == repeat_class and r['repeat_orientation']]
    mir = [r for r in rows if r['category'] in ('miRNA', 'miRNA-like')]
    lengths = defaultdict(Counter)
    for r in screened:
        lengths[r['length']][r['category']] += 1
    return dict(units=len(rows), screened=len(screened),
                counts=dict(Counter(r['category'] for r in screened)),
                families=dict(Counter(r['family'] for r in screened)),
                lengths=dict(sorted(lengths.items())), placement=dict(Counter(r['placement'] for r in rows)),
                unexplained=dict(Counter(r['placement'] for r in screened if r['category'] in ('unplaced', 'intergenic'))),
                pirna=len(pi), first_u=sum(r['first_u'] for r in pi), tenth_a=sum(r['tenth_a'] for r in pi),
                repeat_orientation=dict(Counter(r['repeat_orientation'] for r in te_pi)),
                mirna_exact=dict(Counter(r['target'] for r in mir if r['category'] == 'miRNA')),
                mirnas=dict(Counter(r['target'] for r in mir).most_common()),
                elements=dict(Counter(r['target'] for r in te_pi
                                      if ';' not in r['target'] and r['target'] != 'multiple').most_common()))


COUNT_FIELDS = ['scope_id', 'category', 'family', 'target', 'match', 'repeat_orientation', 'units',
                'screened_units', 'per_million_screened']


def count_rows(evidence):
    counts, sizes = Counter(), Counter()
    for row in evidence:
        if row['placement'] == 'not_screened':
            continue
        for scope in ('total', row['scope_id']):
            sizes[scope] += 1
            counts[scope, row['category'], row['family'], row['target'], row['match'], row['repeat_orientation']] += 1
    for key, n in sorted(counts.items()):
        size = sizes[key[0]]
        yield dict(zip(COUNT_FIELDS, (*key, n, size, round(n * 1e6 / size, 3))))


def file_digest(path):
    if not path:
        return None
    digest = hashlib.sha256()
    with open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(1 << 20), b''):
            digest.update(block)
    return digest.hexdigest()


def screen(rows, records, *, genome, annotation, assembly, bowtie2='bowtie2', mapper='bowtie2', starlong='STARlong', repeatmasker=None,
           mirbase=None, mirbase_species=None, threads=4, genome_size=None, rate=0.01, pirna=None, pirna_lengths=None, sirna_lengths=None):
    species = mirbase_species or MIRBASE_SPECIES.get(assembly)
    pirna = has_pirna_pathway(assembly, species) if pirna is None else bool(pirna)
    sizes = length_sets(assembly, species, pirna, pirna_lengths, sirna_lengths)
    mature = read_mature(mirbase, species)
    index = mature_index(mature)
    by_id = {r['unit_id']: r for r in rows}
    seqs = {}
    for name, sequence, _ in records:
        orientation = by_id[name]['orientation']
        if (LOW <= len(sequence) <= HIGH and not set(sequence) - set('ACGT')
                and orientation in ('p5_to_p7', 'p7_to_p5')):
            seqs[name] = reverse_complement(sequence) if orientation == 'p7_to_p5' else sequence
    queries = sorted(set(seqs.values()))
    if genome_size is None:
        if mapper == 'starlong':
            sizes = Path(genome) / 'chrNameLength.txt'
            genome_size = sum(int(line.split()[1]) for line in sizes.read_text().splitlines() if line.strip())
        else:
            genome_size = genome_bp(genome)
    policy = Policy(genome_size, rate, HIGH)

    def locate(sequences):
        if mapper == 'bowtie2':
            return place(sequences, bowtie2, genome, policy, threads)
        return place(sequences, starlong, genome, policy, threads, mapper=mapper)

    placements = locate(queries)
    # Mature tRNAs end in a non-templated CCA. Units that fail full-length placement are tried again
    # without it and kept only if the rest falls on a tRNA.
    tailed = {q: q[:-3] for q in queries if placements[q][0] in ('no_match', 'too_divergent')
              and q.endswith('CCA') and len(q) - 3 >= policy.min_length}
    trimmed = locate(sorted(set(tailed.values()))) if tailed else {}
    placed = {locus for _, loci in (*placements.values(), *trimmed.values()) for locus in loci}
    repeats = Repeats(repeatmasker, placed)
    calls = {}
    for q in queries:
        status, loci = placements[q]
        mirna = mature_match(q, index)
        if mirna:
            calls[q] = (*mirna, status, loci, '')
        elif loci:
            kind, target, orientation = combine([locus_class(locus, annotation, repeats, len(q), pirna, sizes) for locus in loci])
            calls[q] = (kind, target, '', status, loci, orientation)
        else:
            calls[q] = ('unplaced', '', '', status, [], '')
            if q in tailed and trimmed[tailed[q]][1]:
                short_status, short_loci = trimmed[tailed[q]]
                kind, target, _ = combine([locus_class(locus, annotation, repeats, len(q) - 3, pirna, sizes) for locus in short_loci])
                if kind == 'tRNA':
                    calls[q] = ('tRNA', target, '3prime_CCA', short_status, short_loci, '')
    sites = defaultdict(lambda: defaultdict(set))
    detect = bool(repeatmasker and sizes[0] and species != 'cel')
    evidence, scopes = [], defaultdict(list)
    for r in rows:
        name, size = r['unit_id'], r['analysis_length']
        q = seqs.get(name)
        kind, target, match, status, loci, orientation = calls[q] if q else ('unplaced', '', '', 'not_screened', [], '')
        chrom, start, end, strand = loci[0] if status == 'unique' else ('', None, None, '')
        row = dict(unit_id=name, scope_id=r['scope_id'] or 'unassigned', length=size, category=kind,
                   family=FAMILY[kind], target=target, match=match, placement=status, loci=len(loci),
                   repeat_orientation=orientation, first_u=int(q[0] == 'T') if q else None,
                   tenth_a=int(q[9] == 'A') if q else None, chrom=chrom,
                   five_prime_0based=None if start is None else start if strand == '+' else end - 1, strand=strand)
        evidence.append(row)
        scope = row['scope_id']
        scopes[scope].append(row)
        if (detect and kind == 'piRNA candidate' and orientation in ('sense', 'antisense')
                and status in ('unique', 'multiple') and scope != 'unassigned'):
            for locus in loci:
                _, left, right, direction = locus
                for element in repeats.te_sites.get(locus, ()):
                    five = left if direction == '+' else right - 1
                    sites[scope][element, five, direction].add(q)
    summary = {'assembly': assembly, 'mirbase_species': species, 'mature_sequences': len(mature),
               'resources': {'mirbase_sha256': file_digest(mirbase), 'repeatmasker_sha256': file_digest(repeatmasker),
                             'annotation_sha256': annotation.metadata.get('sha256') if annotation else None},
               'missing_resources': [name for name, value in (('miRBase', mature), ('RepeatMasker', repeatmasker)) if not value],
               'placement_policy': {**policy.describe(), 'mapper': mapper, 'max_loci': MAX_LOCI, 'max_edits': MAX_EDITS},
               'pirna_pathway': pirna,
               'lengths': {'window': [LOW, HIGH], 'siRNA_like': sorted(sizes[1]),
                           'piRNA_candidate': sorted(sizes[0]) or None, 'discrete': True}}
    warnings = []
    if repeatmasker and placed:
        unmatched = sum(locus[0] not in repeats.contigs for locus in placed)
        if unmatched > len(placed) / 2:
            warnings.append(f'{unmatched:,} of {len(placed):,} placed loci are on contigs the RepeatMasker table never names. '
                            'Check that the table uses the same contig names as the host index.')
    summary['warnings'] = warnings
    per_scope = {scope: summarize(scopes[scope], pirna) for scope in sorted(scopes)}
    total = summarize(evidence, pirna)
    if detect:
        # Pair within libraries only. Total percentages use pooled counts, not mean percentages.
        assigned = [scope for scope in per_scope if scope != 'unassigned']
        for scope in assigned:
            per_scope[scope]['te_strands'] = te_strands(scopes[scope])
            per_scope[scope]['pairs_10nt'] = ten_nt_pairs(sites[scope])
        if assigned:
            total['te_strands'] = te_strands(row for scope in assigned for row in scopes[scope])
            total['pairs_10nt'] = sum(per_scope[k]['pairs_10nt'] for k in assigned)
    summary['scopes'] = {'total': total, **per_scope}
    return summary, evidence
