"""Recognise a single-cell or spatial library before analysing it (Beta).

From the first reads of one FASTQ this tells scRNA-seq, scATAC-seq and spatial transcriptomics apart,
names the platform and kit, and says where the barcodes sit. It then runs the matching workflow.

Every known layout of the three library types is tested on the same reads, and one rule decides
(``sc_calls.settle``). When no known layout fits, the reads are described without any barcode list:
where the anchor sits, and how many of the bases before it repeat between reads.
"""
import gzip
import json
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import sc_calls
import sc_layouts
import scatac_qc
import scrna_chemistry
import scrna_qc
import scrna_resources
import spatial_qc
from library_sequences import edit_distance, fastq_records, rc

PROBE_READS = 3000
TYPES = {'scrna': 'scRNA-seq', 'scatac': 'scATAC-seq', 'spatial': 'Spatial transcriptomics'}
WORKFLOWS = {'scrna': scrna_qc.run, 'scatac': scatac_qc.run, 'spatial': spatial_qc.run}
PLATFORMS = {'parse': 'Parse Biosciences', 'mgi': 'MGI DNBelab', '10x': '10x Genomics Chromium',
             'visium': '10x Genomics Visium', 'custom': 'Custom array'}
SCRNA_KITS = {
    scrna_chemistry.PARSE: ('Evercode WT', 'A 10-base UMI and three 8-base barcodes separated by two linkers, '
                                           'read from the Read 2 end'),
    scrna_chemistry.C4: ('C4, linked barcode pair', 'Two 10-base barcodes between fixed linkers, a 10-base UMI '
                                                     'and poly(T) at the start of Read 1'),
    scrna_chemistry.C4_COMPACT: ('C4, contiguous barcode pair', 'Two adjacent 10-base barcodes, a 10-base UMI '
                                                                 'and poly(T) at the start of Read 1'),
    '10x-3p-v2': 'Single Cell 3′ v2', '10x-3p-v3': 'Single Cell 3′ v3 / v3.1', '10x-3p-v4': 'Single Cell 3′ v4 (GEM-X)',
    '10x-multiome-gex': 'Multiome Gene Expression', '10x-5p-v1-v2': 'Single Cell 5′ v1 / v2',
    '10x-5p-v3': 'Single Cell 5′ v3 (GEM-X)',
}
# Describing reads without a list
ANCHOR_SPAN = 90      # bases from the start of an end in which an anchor is looked for
MIN_ANCHORED = .30    # share of units whose anchor starts within one base of the most common position
MIN_SHARING = .10     # share of reads whose start is also the start of another read, for it to be a barcode
KEEPS = .6            # in a barcode, adding a base keeps most pairs that agree; in a UMI it keeps a quarter


def sentence(text):
    """Capital first letter, the rest as written (UMI and poly(T) keep theirs)."""
    return text[:1].upper() + text[1:]


def catalogue(spatial_kits):
    """Every layout the probe tests: library type, platform, kit and where its barcodes sit."""
    entries = {}
    for key in scrna_chemistry.LABELS:
        family = key.partition('-')[0]
        if key in scrna_chemistry.TENX:
            book, umi, anchor = scrna_chemistry.TENX[key]
            name = SCRNA_KITS[key]
            after = 'poly(T)' if anchor == 'polyT' else 'the template-switch sequence'
            list_name = {**scrna_resources.TENX, **scrna_resources.OPTIONAL}[book].split('.')[0]
            barcoding = f'16-base barcode, {umi}-base UMI and {after} at the start of Read 1 (list {list_name})'
        else:
            name, barcoding = SCRNA_KITS[key]
        entries[key] = {'type': 'scrna', 'platform': PLATFORMS[family], 'kit': name, 'barcoding': barcoding}
    for kit in sc_layouts.ATAC_KITS:
        tokens = sc_layouts.parse_layout(kit.layout)
        entries[kit.key] = {'type': 'scatac', 'platform': PLATFORMS[kit.family],
                            'kit': kit.label.replace('10x Chromium ', ''),
                            'barcoding': sentence(sc_layouts.describe(tokens))
                            + f' between P5 and Read 1, the i5 position (list {kit.resource.split(".")[0]})'}
    for key, (kit, tokens, table) in spatial_kits.items():
        entries[key] = {'type': 'spatial', 'platform': PLATFORMS.get(kit.family, kit.family),
                        'kit': sentence(kit.label.replace('10x Visium · ', '')),
                        'barcoding': sentence(sc_layouts.describe(tokens))
                        + f' at the start of Read 1 ({len(table):,} listed positions)'}
    return entries


def head(fastq, path, reads):
    """Copy the first reads of a FASTQ. Returns how many there were."""
    count = 0
    with gzip.open(path, 'wt', compresslevel=1) as out:
        for name, seq, qual in fastq_records([fastq]):
            out.write(f'@{name}\n{seq}\n+\n{qual}\n')
            count += 1
            if count == reads:
                break
    return count


def rna_units(sample, fastq, work):
    """The probe reads as the scRNA and spatial workflows see them: units read from Read 1 to Read 2."""
    work.mkdir()
    files = {'inserts': 'inserts.fq.gz', 'legs': 'legs.fq.gz', 'leg1': 'leg1.fq.gz', 'leg2': 'leg2.fq.gz',
             'read-table': 'reads.tsv.gz', 'index-assignments': 'assign.tsv.gz', 'summary': 'adapter.json',
             'raw-lengths': 'raw.tsv', 'insert-lengths': 'insert.tsv'}
    command = [sys.executable, str(Path(__file__).with_name('ont_qc.py')), 'prepare', '--assay', 'rnaseq',
               '--sample', sample, '--fastq', str(fastq)]
    for key, filename in files.items():
        command.extend(['--' + key, str(work / filename)])
    subprocess.run(command, check=True, stdout=subprocess.DEVNULL)
    adapter = json.loads((work / 'adapter.json').read_text())
    return scrna_qc.load_units(fastq, work), adapter.get('adapter_families', {})


def repeat_rate(keys):
    """The share of pairs of reads that carry the same sequence."""
    n = len(keys)
    return sum(c * (c - 1) for c in Counter(keys).values()) / (n * (n - 1)) if n > 1 else 0.0


def sharing(keys):
    """The share of reads whose sequence another read carries too."""
    counts = Counter(keys)
    return sum(c for c in counts.values() if c > 1) / len(keys) if keys else 0.0


def one_sequence(keys):
    """Do the repeats come from one sequence and its misreads? A primer handle or a sample index does that;
    barcodes are many sequences far apart."""
    counts = Counter(keys)
    top = counts.most_common(1)[0][0]
    repeated = {key: n for key, n in counts.items() if n > 1}
    close = sum(n for key, n in repeated.items() if edit_distance(key, top, 3) <= 3)
    return close >= .5 * sum(repeated.values())


def repeated_start(prefixes, to_anchor=False):
    """How many leading bases behave like a barcode: the same few sequences in many reads.

    Among reads that agree on a barcode's first bases, most agree on its next base too. In a UMI only a
    quarter do. The barcode ends where that changes. A few reads that agree over their whole start are
    copies of one molecule, not a barcode, so a tenth of the reads must share their start. Reads of an
    abundant RNA agree for as long as they are compared, so the end of the barcode must be seen, unless
    the prefixes stop at an anchor (``to_anchor``).
    Returns (length, repeat rate at that length) or None.
    """
    if len(prefixes) < 2:
        return None
    length = min(map(len, prefixes))
    rates = [repeat_rate([p[:n] for p in prefixes]) for n in range(1, length + 1)]
    keeps = [False] + [later >= KEEPS * earlier > 0 for earlier, later in zip(rates, rates[1:])]
    for n in range(6, length + 1):
        if (all(keeps[n - 4:n]) and (not keeps[n] if n < length else to_anchor) and rates[n - 1] >= 50 * 4.0 ** -n
                and sharing([p[:n] for p in prefixes]) >= MIN_SHARING):
            return n, rates[n - 1]
    return None


def parts(sequences, length):
    """Split a repeated start into barcode and fixed stretches (four or more columns with one base in most reads)."""
    columns = [Counter(seq[i] for seq in sequences).most_common(1)[0] for i in range(length)]
    fixed = [count >= .85 * len(sequences) for _, count in columns]
    tokens, start = [], 0
    while start < length:
        end = start
        while end < length and fixed[end] == fixed[start]:
            end += 1
        if fixed[start] and end - start >= 4:
            tokens.append(('L', ''.join(base for base, _ in columns[start:end])))
        elif tokens and tokens[-1][0] == 'B':
            tokens[-1] = ('B', tokens[-1][1] + end - start)
        else:
            tokens.append(('B', end - start))
        start = end
    return tokens


def written(tokens, umi=0, tail=False):
    """Tokens in the layout grammar of ``sc_layouts``, when they can be written in it."""
    if any((kind == 'B' and size > 99) or (kind == 'L' and not 4 <= len(size) <= 40) for kind, size in tokens) or umi > 99:
        return None
    words = [f'B{size}' if kind == 'B' else f'L:{size}' for kind, size in tokens]
    return ' '.join(words + ([f'U{umi}'] if umi else []) + (['T'] if tail else []))


def anchor_start(seq, kind):
    """Where an anchor starts within the first bases of an end, or -1. ONT breaks long poly(T) runs, so two of twelve may differ."""
    if kind != 'poly(T)':
        return seq.find(scrna_chemistry.TENX_TSO, 8, ANCHOR_SPAN + len(scrna_chemistry.TENX_TSO))
    for at in range(8, min(ANCHOR_SPAN, len(seq) - 12) + 1):
        if seq[at] == 'T' == seq[at + 1] and seq.count('T', at, at + 12) >= 10:
            return at
    return -1


def observe_end(sequences):
    """Describe one end of a set of units with no kit assumed. ``sequences`` holds one unit per ONT read."""
    result = {'units': len(sequences), 'anchor': None, 'barcode_bases': None, 'umi_bases': None, 'layout': None}
    starts = {kind: [anchor_start(seq, kind) for seq in sequences] for kind in ('poly(T)', 'template-switch sequence')}
    best = None
    for kind, found in starts.items():
        counts = Counter(at for at in found if at >= 0)
        if counts:
            at = counts.most_common(1)[0][0]
            near = sum(counts[at + shift] for shift in (-1, 0, 1))
            if near >= MIN_ANCHORED * len(sequences) and (best is None or near > best[2]):
                best = (kind, at, near)
    if best:
        kind, at, near = best
        result['anchor'] = {'kind': kind, 'position': at, 'share': round(near / len(sequences), 4)}
        prefixes = [seq[:at] for seq, start in zip(sequences, starts[kind]) if start == at]
    else:
        prefixes = [seq[:40] for seq in sequences if len(seq) >= 40]
    prefixes = [prefix for prefix in prefixes if set(prefix) <= set('ACGT')]
    start = repeated_start(prefixes, to_anchor=bool(best))
    if not start:
        return result
    size, rate = start
    tokens = parts(prefixes, size)
    barcode = sum(n for kind, n in tokens if kind == 'B')
    if barcode < 6 or one_sequence([prefix[:size] for prefix in prefixes]):  # a primer handle repeats too
        return result
    umi = best[1] - size if best else 0
    result.update(barcode_bases=barcode, umi_bases=umi or None, effective_barcodes=round(1 / rate),
                  units_compared=len(prefixes))
    if best and umi <= 30:
        result['layout'] = written(tokens, umi, best[0] == 'poly(T)')
    return result


def observe(units, gaps):
    """What the reads show without a barcode list, at Read 1, at Read 2 and at the i5 position."""
    first = {}
    for unit in units:
        first.setdefault(unit.parent, unit.seq)
    seen = {'read1': observe_end(list(first.values())), 'read2': observe_end([rc(seq) for seq in first.values()])}
    position = {}
    for read, gap in gaps:
        position.setdefault(read, gap)
    lengths = Counter(map(len, position.values()))
    i5 = {'units': len(position), 'bases': None, 'share': None, 'barcode_bases': None, 'layout': None}
    if lengths:
        size, count = lengths.most_common(1)[0]
        same = [gap for gap in position.values() if len(gap) == size and set(gap) <= set('ACGT')]
        i5.update(bases=size, share=round(count / len(position), 4))
        tokens = parts(same, size) if same else []
        barcode = sum(n for kind, n in tokens if kind == 'B')
        if barcode >= 8 and sharing(same) >= MIN_SHARING and not one_sequence(same):
            i5.update(barcode_bases=barcode, layout=written(tokens), effective_barcodes=round(1 / repeat_rate(same)))
    seen['i5'] = i5
    return seen


def decide(supported, evidence, kits, found=None):
    """The library type from the kits its reads support: one type, a mixture, or none."""
    by_type = defaultdict(list)
    reads = Counter()
    parents = defaultdict(set)
    taken = set()
    # With equal parent support, an overlapping barcode list cannot decide the
    # modality by iteration order. Keep unrelated, independently supported kits.
    tied = set()
    for key in supported:
        other = evidence[key].get('rival_of')
        if other and kits[key]['type'] != kits[other]['type'] and evidence[key]['parents'] == evidence[other]['parents']:
            tied.add(other)
    for key in supported:
        row = evidence[key]
        if row.get('verdict') == 'rival':
            continue
        if key in tied:
            if found is not None:
                taken.update(found[key])
            continue
        kind = kits[key]['type']
        by_type[kind].append(key)
        if found is None:
            reads[kind] += row['own_parents']
        else:
            # Match settle's ownership rule and count concatemer parents once per modality.
            parents[kind].update(parent for unit, (parent, _) in found[key].items() if unit not in taken)
            taken.update(found[key])
            reads[kind] = len(parents[kind])
    order = sorted(by_type, key=lambda kind: -reads[kind])
    if not order:
        return {'status': 'unrecognised', 'type': None, 'kits': [], 'also': []}
    return {'status': 'identified' if len(order) == 1 else 'mixed', 'type': order[0], 'kits': by_type[order[0]],
            'supporting_reads': reads[order[0]], 'also': [{'type': kind, 'kits': by_type[kind], 'reads': reads[kind]} for kind in order[1:]]}


def fallback(seen, families):
    """The report frame for a library with no recognised layout: RNA unless its reads look like tagmentation."""
    anchored = any(seen[end]['anchor'] for end in ('read1', 'read2'))
    tagmented = bool(families) and families.get('nextera', 0) > .5 * sum(families.values())
    return 'scatac' if (tagmented or seen['i5']['barcode_bases']) and not anchored else 'spatial'


def probe(args, work):
    """Test every known layout on the first reads and describe what they show."""
    sample = work / 'probe.fq.gz'
    reads = head(args.fastq, sample, args.probe_reads)
    units, families = rna_units(args.sample, sample, work / 'rna')
    _, gaps = scatac_qc.probe(sample)
    spatial_kits = spatial_qc.load_kits(args)
    kits = catalogue(spatial_kits)
    refs = scrna_resources.load(args.barcodes, {bc for u in units for bc in (u.seq[:16], rc(u.seq[-16:]))})
    found, exact, controls, layout, _, _ = scrna_chemistry.collect(units, refs)
    exact = {key: exact.get(key, 0) for key in found}
    arrays = spatial_qc.collect([u for u in units if u.scope != 'native-unindexed'], spatial_kits)
    atac = scatac_qc.collect_layouts(gaps, args.barcodes)
    for source, (more, more_controls, more_layout, more_exact) in (('spatial', arrays), ('scatac', (*atac[:3], {}))):
        found.update(more)
        controls.update(more_controls)
        layout.update(more_layout)
        exact.update(more_exact)
    parents = len({u.parent for u in units} | {read for read, _ in gaps})
    supported, evidence = sc_calls.settle(found, parents, controls, layout, exact)
    for key, (book, _, _) in scrna_chemistry.TENX.items():
        if book not in refs['tenx']:
            evidence[key]['verdict'] = 'no_list'
    seen = observe(units, gaps)
    call = decide(supported, evidence, kits, found)
    call.update({
        'probed_reads': reads, 'reads_with_units': parents, 'adapter_families': families, 'observed': seen,
        'candidates': [{'key': key, **kits[key], **evidence[key]} for key in kits],
    })
    if call['status'] == 'unrecognised':
        call['frame'], call['frame_reason'] = fallback(seen, families), 'reads'
    return call


def references(kind, args):
    """The reference files a library type needs: scATAC-seq aligns with Bowtie 2, the RNA types with STARlong."""
    if kind == 'scatac':
        return ('--bowtie2-index', args.bowtie2_index), ('--chrom-sizes', args.chrom_sizes)
    return ('--star-index', args.star_index), ('--gtf', args.gtf)


def have(kind, args):
    return all(value for _, value in references(kind, args))


def need(kind, args):
    missing = [flag for flag, value in references(kind, args) if not value]
    if missing:
        raise ValueError(f'{TYPES[kind]} needs {" and ".join(missing)}')


def run(args):
    out = Path(args.out).resolve()
    if out.exists():
        raise FileExistsError(f'Choose a new output directory: {out}')
    if not 100 <= args.probe_reads <= 100000:
        raise ValueError('--probe-reads must be 100–100,000')
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent, prefix='.sc-probe-') as temp:
        call = probe(args, Path(temp))
    kind = (call['type'] or call['frame']) if args.type == 'auto' else args.type
    if not call['type'] and args.type == 'auto' and not have(kind, args):
        # Not recognised: use the sections whose reference files were given.
        other = 'spatial' if kind == 'scatac' else 'scatac'
        if have(other, args):
            kind = call['frame'] = other
            call['frame_reason'] = 'references'
    call['requested'], call['analysed_as'] = args.type, kind
    print(json.dumps({key: call[key] for key in ('status', 'type', 'kits', 'analysed_as')}), file=sys.stderr)
    need(kind, args)
    args.recognition = call
    WORKFLOWS[kind](args)


def add_commands(sub):
    description = 'Recognise a single-cell or spatial library and run its QC (Beta)'
    p = sub.add_parser('sc', help=description, description=description)
    p.add_argument('--fastq', required=True, type=Path, help='One ONT FASTQ or FASTQ.gz')
    p.add_argument('--sample', required=True)
    p.add_argument('--assembly', required=True)
    p.add_argument('--barcodes', required=True, type=Path, help='Directory filled by prepare-sc-barcodes')
    p.add_argument('--type', choices=('auto', *TYPES), default='auto',
                   help='Library type. The default recognises it from the reads')
    p.add_argument('--probe-reads', type=int, default=PROBE_READS, help='Reads used to recognise the library')
    p.add_argument('--star-index', type=Path, help='For scRNA-seq and spatial libraries')
    p.add_argument('--gtf', type=Path, help='Gene annotation on the same assembly')
    p.add_argument('--bowtie2-index', help='Bowtie 2 index prefix, for scATAC-seq libraries')
    p.add_argument('--chrom-sizes', type=Path, help='For scATAC-seq libraries')
    p.add_argument('--primary', default='auto', help='scATAC-seq: comma-separated primary chromosomes')
    p.add_argument('--mito', default='auto')
    p.add_argument('--layout', help='A custom array to test beside the built-in ones, for example "B8 L:TCTTCAGCGTTCCCGAGA B6 U9 T"')
    p.add_argument('--barcode-positions', type=Path, help='Custom array: barcode, x and y per line')
    p.add_argument('--kit-name', help='Name shown for the custom layout')
    p.add_argument('--parse-well-map', type=Path, help='Verified round1_barcode/well TSV for a Parse kit')
    p.add_argument('--rna-family-gtf', type=Path)
    p.add_argument('--rna-source-panel', type=Path)
    p.add_argument('--repeatmasker', type=Path)
    p.add_argument('--species-panel', type=Path)
    p.add_argument('--minimap2', default='minimap2')
    p.add_argument('--bowtie2', default='bowtie2')
    p.add_argument('--star', default='STARlong')
    p.add_argument('--samtools', default='samtools')
    p.add_argument('--threads', type=int, default=2)
    p.add_argument('--mapq', type=int, default=20)
    p.add_argument('--out', required=True, type=Path)
    p.add_argument('--single-capture', action='store_true',
                   help='Pool barcodes across sample indexes when the FASTQ is known to hold one capture')
    p.add_argument('--keep-work', action='store_true')
    p.set_defaults(func=run)
