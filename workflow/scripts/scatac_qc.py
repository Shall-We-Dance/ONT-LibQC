"""Shallow single-cell ATAC QC on reconstructed ONT units, one FASTQ per library (Beta)."""
import csv
import gzip
import json
import os
import shutil
from statistics import median
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import chromatin_alignment
import sc_barcode_sets
import sc_barcodes
import sc_calls
import sc_layouts
import scrna_resources
from library_sequences import NEX_R1, fastq_records, is_adapter_dimer
from library_structure import normalize_structure
from qc_analysis import add_indexes, find_units, read_chrom_sizes, resolve_chromosome_sets
from report_provenance import capture_analysis
from scrna_resources import digest

PROBE_UNITS = 5000
TSS_WINDOW = 2000
TSS_FLANK = 100
TSS_CENTER = 50
SIZE_CLASSES = (('nucleosome_free', 0, 147), ('mononucleosome', 147, 294), ('longer', 294, None))


def probe(fastq, max_reads=None):
    """The bases between P5 and Read 1 on tagmentation units, where droplet ATAC kits put the cell barcode."""
    structure = normalize_structure({'mode': 'custom', 'adapter_family': 'nextera'})
    gaps, reads = [], 0
    for read_id, seq, _ in fastq_records([fastq]):
        reads += 1
        units, _ = find_units(seq, 5000, structure)
        add_indexes(seq, units, structure)
        gaps.extend((read_id, unit['i5']) for unit in units if unit['i5'] is not None)
        if len(gaps) >= PROBE_UNITS or reads == max_reads:
            break
    return reads, gaps


def collect_layouts(gaps, directory, kits=sc_layouts.ATAC_KITS):
    """What each layout explains at the i5 position: found[kit][unit] = (ONT read, barcode as listed)."""
    found, controls, layout_units, orientation = {}, {}, {}, {}
    for kit in kits:
        tokens = sc_layouts.parse_layout(kit.layout)
        fits = []
        for index, (read, gap) in enumerate(gaps):
            parts = sc_layouts.walk(tokens, gap)
            if parts and parts[4] == len(gap):  # the layout fills the position exactly
                fits.append((index, read, parts[0]))
        path = sc_barcode_sets.verified(directory, kit.resource)
        matched = {}
        for reverse in (False, True):
            hits = sc_barcode_sets.listed(path, {sc_layouts.oriented(b, reverse) for _, _, b in fits})
            matched[reverse] = {('i5', index): (read, sc_layouts.oriented(b, reverse)) for index, read, b in fits
                                if sc_layouts.oriented(b, reverse) in hits}
        reverse = len(matched[True]) > len(matched[False])
        found[kit.key], controls[kit.key] = matched[reverse], len(matched[not reverse])
        layout_units[kit.key] = len(fits)
        orientation[kit.key] = 'reverse_complement' if reverse else 'as_read_from_p5'
    return found, controls, layout_units, orientation


def detect_layout(gaps, directory, kits=sc_layouts.ATAC_KITS):
    """Which known layout fills the i5 position, and in which orientation its barcodes are listed."""
    parents = len({read for read, _ in gaps})
    found, controls, layout_units, orientation = collect_layouts(gaps, directory, kits)
    supported, evidence = sc_calls.settle(found, parents, controls, layout_units)
    for key, e in evidence.items():
        e['listed_orientation'] = orientation[key]
    status, kit = sc_calls.status(supported, parents)
    lengths = Counter(len(gap) for _, gap in gaps)
    return {'status': status, 'kit': kit, 'probed_units': len(gaps), 'parents': parents, 'evidence': evidence,
            'position_lengths': dict(sorted(lengths.items()))}


def library_structure(kit):
    """Tell the standard reconstruction where the cell barcode sits, so sample indexes stay separate."""
    tokens = sc_layouts.parse_layout(kit.layout)
    spacer = ''.join(value for kind, value in tokens if kind == 'L')
    structure = {'mode': 'custom', 'adapter_family': 'nextera', 'i5_length': 0,
                 'umis': [{'position': 'before_i5', 'length': sc_layouts.barcode_length(tokens)}]}
    if spacer:
        structure['adapter_i5_sequence'] = spacer + NEX_R1
    return structure


def decode(raw, path, reverse):
    """Raw i5-position sequences -> listed barcodes, exact or one unambiguous substitution away."""
    observed = {sc_layouts.oriented(b, reverse) for b in raw if b and not set(b) - set('ACGT')}
    exact = sc_barcode_sets.listed(path, observed)
    candidates = set()
    for barcode in observed - exact:
        candidates |= sc_layouts.variants(barcode)
    near = sc_barcode_sets.listed(path, candidates)
    table = {}
    for barcode in observed:
        hit = (barcode, 0) if barcode in exact else sc_layouts.nearest(barcode, near)
        if hit:
            table[barcode] = hit
    return table


def tss_sites(gtf, chroms):
    """One transcription start per gene: the most upstream start among its annotated transcripts."""
    import numpy as np
    genes = {}
    opener = gzip.open if str(gtf).endswith('.gz') else open
    with opener(gtf, 'rt') as handle:
        for line in handle:
            if line[0] == '#':
                continue
            f = line.split('\t', 9)
            if len(f) < 9 or f[0] not in chroms or f[2] not in ('transcript', 'exon') or f[6] not in '+-':
                continue
            at = f[8].find('gene_id "')
            if at < 0:
                continue
            gene = (f[0], f[6], f[8][at + 9:f[8].index('"', at + 9)])
            position = int(f[3]) - 1 if f[6] == '+' else int(f[4]) - 1
            previous = genes.get(gene)
            if previous is None or (position < previous if f[6] == '+' else position > previous):
                genes[gene] = position
    sites = defaultdict(set)
    for (chrom, strand, _), position in genes.items():
        sites[chrom].add((position, 1 if strand == '+' else -1))
    return {chrom: (np.array([p for p, _ in sorted(values)]), np.array([s for _, s in sorted(values)]))
            for chrom, values in sites.items()}


def tss_summary(fragments, sites):
    """Cut-site pile-up around transcription starts, normalised to the outer flanks."""
    import numpy as np
    profile = np.zeros(2 * TSS_WINDOW + 1)
    near = 0
    by_chrom = defaultdict(list)
    for chrom, start, end in fragments:
        by_chrom[chrom].append((start, end))
    for chrom, spans in by_chrom.items():
        if chrom not in sites:
            continue
        positions, strands = sites[chrom]
        spans = np.array(spans)
        near += int(np.sum(np.searchsorted(positions, spans[:, 1] + 1000, 'left')
                           > np.searchsorted(positions, spans[:, 0] - 1000, 'left')))
        cuts = np.sort(np.concatenate((spans[:, 0], spans[:, 1] - 1)))
        low = np.searchsorted(positions, cuts - TSS_WINDOW, 'left')
        high = np.searchsorted(positions, cuts + TSS_WINDOW, 'right')
        counts = high - low
        if not counts.sum():
            continue
        cut_index = np.repeat(np.arange(len(cuts)), counts)
        site_index = low[cut_index] + np.arange(counts.sum()) - np.repeat(np.cumsum(counts) - counts, counts)
        relative = (cuts[cut_index] - positions[site_index]) * strands[site_index] + TSS_WINDOW
        profile += np.bincount(relative, minlength=len(profile))
    flank_cuts = int(profile[:TSS_FLANK].sum() + profile[-TSS_FLANK:].sum())
    center = profile[TSS_WINDOW - TSS_CENTER:TSS_WINDOW + TSS_CENTER + 1]
    result = {'fragments': len(fragments), 'fragments_within_1kb': near, 'sites': sum(len(p) for p, _ in sites.values()),
              'window_cuts': int(profile.sum()), 'flank_cuts': flank_cuts, 'center_cuts': int(center.sum()),
              'score': None, 'relative_error': None, 'profile': None}
    if flank_cuts >= 50:
        background = flank_cuts / (2 * TSS_FLANK)
        result['score'] = float(center.mean() / background)
        if center.sum():
            result['relative_error'] = float((1 / center.sum() + 1 / flank_cuts) ** .5)
        window = np.ones(101)
        smooth = np.convolve(profile, window, mode='same') / np.convolve(np.ones_like(profile), window, mode='same') / background
        result['profile'] = [round(float(v), 3) for v in smooth[::20]]
    return result


def size_summary(lengths):
    total = len(lengths)
    classes = {name: sum(low <= n and (high is None or n < high) for n in lengths) for name, low, high in SIZE_CLASSES}
    histogram = Counter(min(n, 1000) // 10 for n in lengths)
    free, mono = classes['nucleosome_free'], classes['mononucleosome']
    return {'fragments': total, 'classes': classes, 'nucleosome_signal': mono / free if free else None,
            'median': median(lengths) if total else None,
            'histogram_10bp': [histogram.get(i, 0) for i in range(101)]}


def repeat_pairs(fragments, tolerance=2):
    """Pairs of fragments from one barcode whose two ends agree within a few bases."""
    groups = defaultdict(list)
    for key, start, end in fragments:
        groups[key].append((start, end))
    pairs = 0
    for spans in groups.values():
        if len(spans) < 2:
            continue
        spans.sort()
        for i, (start, end) in enumerate(spans):
            for j in range(i + 1, len(spans)):
                other_start, other_end = spans[j]
                if other_start - start > tolerance:
                    break
                pairs += abs(other_end - end) <= tolerance
    return pairs


def species(args, work, units):
    if not args.species_panel:
        return {'status': 'not_configured'}
    from scrna_chemistry import scope_label
    from scrna_species import read_panel
    from species_composition import RAW, classify
    from species_screen import RANDOM_MATCH_RATE, screen
    reference, indexes = read_panel(args.species_panel, args.assembly)
    names = list(units)
    rate = json.loads(Path(args.species_panel).read_text()).get('random_match_rate', RANDOM_MATCH_RATE)
    hits, notes, policy = screen([units[name]['sequence'] for name in names], indexes, args.bowtie2, args.threads, work, rate=rate)
    rows = classify([scope_label(units[name]['scope']) for name in names], hits, indexes, reference,
                    notes=notes, policy=policy)['rows']
    return {'status': 'complete', 'method': 'competitive-insert-v1', 'host_assembly': args.assembly,
            'reference': reference, 'panel': list(indexes), 'input_units': len(names), 'policy': policy,
            'denominator': 'non_dimer_units', 'rows': [r for r in rows if r['scope'] != RAW]}


def barcode_counts(units, single_capture=False):
    per_scope, pooled = sc_barcodes.count_by((u['scope'], u['barcode']) for u in units.values() if u['barcode'])
    assigned = {scope: counts for scope, counts in per_scope.items() if scope != 'unassigned'}
    share = sc_barcodes.sharing(assigned)
    tested_scopes = {pair[key] for pair in share['pairs'] for key in ('a', 'b')}
    if share['call'] == 'one_capture' and tested_scopes != set(assigned):
        share['call'] = 'unresolved'
    one_capture = single_capture or share['call'] == 'one_capture' or len(assigned) <= 1

    if not one_capture:
        # A barcode reused by two captures describes two different observations.
        pooled = Counter({(scope, barcode): n for scope, counts in per_scope.items()
                          for barcode, n in counts.items()})
    return per_scope, pooled, share, one_capture


def analyze(args, work, call):
    """Everything after reconstruction: barcodes, alignment and the fragment-level summaries."""
    kit = next((k for k in sc_layouts.ATAC_KITS if k.key == call['kit']), None)
    reverse = bool(kit) and call['evidence'][kit.key]['listed_orientation'] == 'reverse_complement'
    with gzip.open(work / 'reads.tsv.gz', 'rt') as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    raw = {row['unit_id']: row.get('umi_before_i5') or '' for row in rows} if kit else {}
    table = decode(raw.values(), sc_barcode_sets.verified(args.barcodes, kit.resource), reverse) if kit else {}
    sequences = {name: seq for name, seq, _ in fastq_records([work / 'inserts.fq.gz'])}
    units, funnel = {}, defaultdict(Counter)
    for row in rows:
        scope = row['scope_id'] if row['assignment_status'] == 'assigned' else 'unassigned'
        counts = funnel[scope]
        counts['units'] += 1
        hit = table.get(sc_layouts.oriented(raw[row['unit_id']], reverse)) if raw.get(row['unit_id']) else None
        if kit and raw.get(row['unit_id']):
            counts['barcode_read'] += 1
        if hit:
            counts['barcode_exact' if hit[1] == 0 else 'barcode_corrected'] += 1
        if is_adapter_dimer(row):
            counts['adapter_dimer'] += 1
            continue
        counts['non_dimer'] += 1
        units[row['unit_id']] = {'scope': scope, 'barcode': hit[0] if hit else None,
                                 'length': int(row['insert_length']), 'sequence': sequences[row['unit_id']]}
    sizes = read_chrom_sizes(args.chrom_sizes)
    primary, mito = resolve_chromosome_sets(sizes, args.primary, args.mito)
    primary = set(primary)
    sam, log = work / 'inserts.sam', work / 'alignment.json'
    subprocess.run([sys.executable, str(Path(__file__).with_name('chromatin_alignment.py')), '--fastq',
                    str(work / 'inserts.fq.gz'), '--index', str(args.bowtie2_index), '--output', str(sam),
                    '--summary', str(log), '--chromosomes', ','.join(sizes), '--mapq', str(args.mapq),
                    '--bowtie2', args.bowtie2, '--threads', str(args.threads)], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    _, records = chromatin_alignment.read_sam(sam)
    # The standard metrics command reads a BAM.
    subprocess.run([args.samtools, 'sort', '-@', str(min(args.threads, 4)), '-o', str(work / 'inserts.bam'), str(sam)],
                   check=True, stderr=subprocess.DEVNULL)
    sites = tss_sites(args.gtf, primary) if args.gtf else None
    usable = defaultdict(list)
    for name, unit in units.items():
        record = records.get(name)
        counts = funnel[unit['scope']]
        if not record:
            continue
        counts['aligned'] += 1
        if not (chromatin_alignment.eligible(record) and args.mapq <= record['mapq'] < 255):
            continue
        counts['usable'] += 1
        if record['chrom'] in mito:
            counts['mitochondrial'] += 1
        elif record['chrom'] in primary:
            counts['primary'] += 1
        if unit['barcode']:
            counts['usable_with_barcode'] += 1
        unit.update(chrom=record['chrom'], start=record['start'], end=record['end'])
        usable[unit['scope']].append(unit)
    everything = [unit for group in usable.values() for unit in group]
    per_scope, pooled, share, one_capture = barcode_counts(units, args.single_capture)

    def summarize(group):
        nuclear = [u for u in group if u['chrom'] in primary]
        keyed = [((u['scope'] if not one_capture else '', u['barcode'], u['chrom']), u['start'], u['end'])
                 for u in group if u['barcode']]
        result = {'sizes': size_summary([u['length'] for u in nuclear]),
                  'complexity': sc_barcodes.distinct_molecules(len(keyed), repeat_pairs(keyed))}
        if sites is not None:
            result['tss'] = tss_summary([(u['chrom'], u['start'], u['end']) for u in nuclear], sites)
        return result

    scopes = {}
    for scope in sorted(funnel):
        scopes[scope] = dict(funnel=dict(funnel[scope]), **summarize(usable.get(scope, [])))
        if scope in per_scope:
            scopes[scope]['barcodes'] = {k: v for k, v in sc_barcodes.summarize(per_scope[scope]).items() if k != 'ranks'}
    total = Counter()
    for counts in funnel.values():
        total.update(counts)
    metrics = {'funnel': dict(total), 'scopes': scopes, 'barcodes': sc_barcodes.summarize(pooled),
               'sample_index_sharing': share, 'pooled_as_one_capture': one_capture,
               'alignment': json.loads(log.read_text()), 'primary_chromosomes': len(primary),
               'mitochondrial_chromosomes': sorted(mito), **summarize(everything)}
    metrics['species_composition'] = species(args, work, units)
    fragments = Counter()
    for unit in everything:
        if unit['barcode']:
            name = unit['barcode'] if one_capture else unit['scope'] + ':' + unit['barcode']
            fragments[unit['chrom'], unit['start'], unit['end'], name] += 1
    return metrics, fragments


def run(args):
    out = Path(args.out).resolve()
    if not 1 <= args.threads <= 64 or not 0 <= args.mapq <= 60:
        raise ValueError('Threads must be 1–64 and MAPQ must be 0–60')
    if out.exists():
        raise FileExistsError(f'Choose a new output directory: {out}')
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent, prefix='.scatac-') as temp:
        stage = Path(temp)
        work, result = stage / 'work', stage / 'result'
        work.mkdir()
        result.mkdir(mode=0o700)
        probed_reads, gaps = probe(args.fastq)
        call = detect_layout(gaps, args.barcodes)
        call['probed_reads'] = probed_reads
        kit = next((k for k in sc_layouts.ATAC_KITS if k.key == call['kit']), None)
        files = {'inserts': 'inserts.fq.gz', 'legs': 'legs.fq.gz', 'leg1': 'leg1.fq.gz', 'leg2': 'leg2.fq.gz',
                 'read-table': 'reads.tsv.gz', 'index-assignments': 'assign.tsv.gz', 'summary': 'adapter.json',
                 'raw-lengths': 'raw.tsv', 'insert-lengths': 'insert.tsv'}
        command = [sys.executable, str(Path(__file__).with_name('ont_qc.py')), 'prepare', '--assay', 'chromatin',
                   '--sample', args.sample, '--fastq', str(args.fastq)]
        if kit:
            command += ['--library-structure', json.dumps(library_structure(kit))]
        for key, filename in files.items():
            command.extend(['--' + key, str(work / filename)])
        subprocess.run(command, check=True, stdout=subprocess.DEVNULL)
        adapter = json.loads((work / 'adapter.json').read_text())
        metrics, fragments = analyze(args, work, call)
        import sc_opening
        from scrna_qc import physical_library_summary
        summary = {
            'schema_version': 1, 'modality': 'scatac', 'sample': args.sample, 'assembly': args.assembly,
            'input_sha256': digest(args.fastq), 'analysis_provenance': capture_analysis(),
            'raw_reads': adapter['raw']['count'], 'raw_median_bp': adapter['raw']['median'],
            'library_units': adapter['library_units'], 'adapter_dimer_units': adapter['adapter_dimer_units'],
            'adapter_family_counts': adapter.get('adapter_families', {}),
            'layout': call, 'metrics': metrics, 'mapq': args.mapq, 'single_capture': args.single_capture,
            'recognition': getattr(args, 'recognition', None),
            'annotation_sha256': digest(Path(args.gtf)) if args.gtf else None,
            'barcode_resources_sha256': {k.resource: sc_barcode_sets.MANIFEST[k.resource]['sha256'] for k in sc_layouts.ATAC_KITS},
            'physical_library': physical_library_summary(adapter, work, 0),
            'library_metrics': sc_opening.standard_metrics(
                work, work / 'inserts.bam', sample=args.sample, assay='chromatin', assembly=args.assembly,
                chrom_sizes=args.chrom_sizes, aligner='bowtie2', mapq=args.mapq, samtools=args.samtools,
                primary=args.primary, mito=args.mito),
        }
        with gzip.open(result / 'fragments.tsv.gz', 'wt') as handle:
            handle.write('# ONT-LibQC scATAC fragments: chrom, start, end, barcode, count. '
                         'Alignment ends, not Tn5-shifted. Usable fragments with a listed barcode.\n')
            for (chrom, start, end, barcode), count in sorted(fragments.items()):
                handle.write(f'{chrom}\t{start}\t{end}\t{barcode}\t{count}\n')
        (result / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
        from scatac_report import render
        (result / 'report.html').write_text(render(summary))
        if args.keep_work:
            shutil.move(work, result / 'work')
        os.rename(result, out)


def add_commands(sub):
    description = 'Shallow single-cell ATAC library QC (Beta)'
    p = sub.add_parser('scatac', help=description, description=description)
    p.add_argument('--fastq', required=True, type=Path, help='One ONT FASTQ or FASTQ.gz')
    p.add_argument('--sample', required=True)
    p.add_argument('--assembly', required=True)
    p.add_argument('--barcodes', required=True, type=Path, help='Directory filled by prepare-sc-barcodes')
    p.add_argument('--bowtie2-index', required=True, help='Bowtie 2 index prefix of the assembly')
    p.add_argument('--chrom-sizes', required=True, type=Path)
    p.add_argument('--gtf', type=Path, help='Gene annotation on the same assembly, for transcription start sites')
    p.add_argument('--primary', default='auto', help='Comma-separated primary chromosomes (default: all but mitochondrial)')
    p.add_argument('--mito', default='auto')
    p.add_argument('--species-panel', type=Path, help='Competitive Bowtie 2 panel JSON, as in the scRNA workflow')
    p.add_argument('--bowtie2', default='bowtie2')
    p.add_argument('--samtools', default='samtools')
    p.add_argument('--threads', type=int, default=2)
    p.add_argument('--mapq', type=int, default=20)
    p.add_argument('--out', required=True, type=Path)
    p.add_argument('--single-capture', action='store_true',
                   help='Pool barcodes across sample indexes when the FASTQ is known to hold one capture')
    p.add_argument('--keep-work', action='store_true', help='Retain intermediate FASTQ, tables and alignments locally')
    p.set_defaults(func=run)
    p = sub.add_parser('prepare-sc-barcodes',
                       help='Fetch checksum-pinned barcode lists for scRNA-seq, scATAC-seq and spatial libraries')
    p.add_argument('--out', required=True, type=Path)
    p.set_defaults(func=lambda args: (scrna_resources.prepare(args.out), sc_barcode_sets.prepare(args.out)))
