"""Shallow spatial transcriptomics QC on reconstructed ONT units, one FASTQ per capture (Beta).

The molecule accounting is the scRNA workflow's. This module adds the spatial barcode layouts and what
only a spatial library can show: where on the array the reads fall.
"""
import argparse
import gzip
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import rna_qc
import sc_barcode_sets
import sc_barcodes
import sc_calls
import sc_layouts
import sc_opening
import scrna_families
import scrna_species
from library_sequences import rc
from report_provenance import capture_analysis
from run_star_rna import align
from scrna_qc import accepted_umi, load_units, molecule_summary, physical_library_summary, reference_provenance
from scrna_resources import digest

UNRESOLVED = {'unassigned', 'native-unindexed'}
MAX_SPOT_LEVEL = 20000
BIN_TARGET = 2500
PERMUTATIONS = 199


def load_kits(args):
    """The built-in arrays of a barcode directory, and a custom layout whose barcodes and positions the user supplies."""
    if bool(args.layout) != bool(args.barcode_positions):
        raise ValueError('A custom layout needs both --layout and --barcode-positions')
    kits = {}
    if args.barcodes:
        kits = {kit.key: (kit, sc_layouts.parse_layout(kit.layout),
                          sc_barcode_sets.positions(sc_barcode_sets.verified(args.barcodes, kit.resource)))
                for kit in sc_layouts.SPATIAL_KITS}
    if args.layout:
        kit = sc_layouts.Kit('custom', args.kit_name or 'Custom layout', 'custom', args.layout, str(args.barcode_positions))
        kits[kit.key] = (kit, sc_layouts.parse_layout(kit.layout), sc_barcode_sets.positions(args.barcode_positions))
    if not kits:
        raise ValueError('Give --barcodes for the built-in arrays, or a custom --layout with --barcode-positions')
    for kit, tokens, table in kits.values():
        if len(next(iter(table))) != sc_layouts.barcode_length(tokens):
            raise ValueError(f'{kit.label}: barcode length does not match the layout')
        if not any(kind == 'U' for kind, _ in tokens):
            raise ValueError(f'{kit.label}: spatial molecule counting requires a UMI')
    return kits


def collect(group, kits):
    """What each array explains in a set of units: found[kit][unit] = (ONT read, barcode)."""
    found, controls, layout_units, exact = {}, {}, {}, {}
    for key, (_, tokens, table) in kits.items():
        head = tuple(t for t in tokens if t[0] != 'T')
        span = sc_layouts.fixed_length(tokens) + 40
        found[key], controls[key], layout_units[key], exact[key] = {}, 0, 0, 0
        for unit in group:
            parts = sc_layouts.walk(head, unit.seq)
            exact[key] += bool(parts) and parts[0] in table
            other = sc_layouts.walk(head, rc(unit.seq[-span:]))
            controls[key] += bool(other) and other[0] in table
            whole = sc_layouts.walk(tokens, unit.seq)
            layout_units[key] += bool(whole)
            if whole and whole[0] in table:
                found[key][unit.name] = (unit.parent, whole[0])
    return found, controls, layout_units, exact


def detect(group, kits):
    parents = len({u.parent for u in group})
    found, controls, layout_units, exact = collect(group, kits)
    supported, evidence = sc_calls.settle(found, parents, controls, layout_units, exact)
    for key, e in evidence.items():
        e['barcode_bases'] = sc_layouts.barcode_length(kits[key][1])
    status, kit = sc_calls.status(supported, parents)
    return {'status': status, 'kit': kit, 'units': len(group), 'parents': parents, 'evidence': evidence}


def make_queries(units, kits, cdna, single_capture=False):
    groups = defaultdict(list)
    for unit in units:
        groups[unit.scope].append(unit)
    assigned = sorted(set(groups) - UNRESOLVED)
    if single_capture and len(assigned) > 1:
        raise ValueError('--single-capture conflicts with multiple assigned physical libraries')
    capture = assigned[0] if assigned else 'single-capture'
    scopes, tagged = {}, {}
    with gzip.open(cdna, 'wt') as out:
        for scope, group in sorted(groups.items()):
            call = scopes[scope] = detect(group, kits)
            counts = call['funnel'] = Counter()
            if not call['kit']:
                continue
            _, tokens, table = kits[call['kit']]
            for unit in group:
                tag = sc_layouts.match(tokens, unit.seq, unit.qual, table, rescue=True)
                if not tag:
                    continue
                counts['barcode_exact' if tag.edits == 0 else 'barcode_corrected'] += 1
                if not accepted_umi(tag):
                    continue
                counts['valid_umi'] += 1
                seq, qual = unit.seq[tag.cut:], unit.qual[tag.cut:]
                if len(seq) < 30:
                    continue
                counts['cdna'] += 1
                tagged[unit.name] = {
                    'scope_id': scope, 'read_id': unit.parent, 'barcode': tag.barcode, 'umi': tag.umi,
                    'kit': call['kit'], 'insert_length': len(seq), 'orientation': 'p5_to_p7',
                    'assignment_status': 'assigned', 'countable': scope not in UNRESOLVED or single_capture,
                    'molecule_scope': capture if single_capture else scope,
                }
                out.write(f'@{unit.name}\n{seq}\n+\n{qual}\n')
    if single_capture and len({d['kit'] for d in scopes.values() if d['kit']}) > 1:
        raise ValueError('--single-capture conflicts with different barcode layouts')
    return scopes, tagged


def layout_points(kit, table):
    """Array positions as plot coordinates, and each position's neighbours."""
    barcodes = sorted(table)
    if kit.grid == 'hex' and len(barcodes) <= MAX_SPOT_LEVEL:
        # Visium numbers columns so that neighbours in a row differ by 2 and adjacent rows are offset by 1.
        index = {(int(x), int(y)): i for i, (x, y) in enumerate(table[b] for b in barcodes)}
        points = [(table[b][0], table[b][1] * math.sqrt(3)) for b in barcodes]
        edges = [(i, index[x + dx, y + dy]) for (x, y), i in index.items()
                 for dx, dy in ((2, 0), (1, 1), (-1, 1)) if (x + dx, y + dy) in index]
        return {'level': 'spot', 'members': [[i] for i in range(len(barcodes))], 'points': points, 'edges': edges,
                'barcodes': barcodes}
    # Any other array: square bins, about BIN_TARGET of them, each joined to the bins beside and below it.
    xs, ys = [table[b][0] for b in barcodes], [table[b][1] for b in barcodes]
    x0, y0 = min(xs), min(ys)
    width, height = (max(xs) - x0) or 1, (max(ys) - y0) or 1
    side = math.sqrt(width * height / min(BIN_TARGET, len(barcodes)))
    bins = defaultdict(list)
    for i, (x, y) in enumerate(zip(xs, ys)):
        bins[int((x - x0) / side), int((y - y0) / side)].append(i)
    keys = sorted(bins)
    index = {key: i for i, key in enumerate(keys)}
    edges = [(i, index[x + dx, y + dy]) for (x, y), i in index.items() for dx, dy in ((1, 0), (0, 1)) if (x + dx, y + dy) in index]
    return {'level': 'bin', 'members': [bins[key] for key in keys], 'edges': edges, 'barcodes': barcodes,
            'points': [(x0 + (x + .5) * side, y0 + (y + .5) * side) for x, y in keys]}


def morans_i(values, edges, seed=1):
    """Do neighbouring positions hold similar counts? Scored against shuffled positions."""
    import numpy as np
    x = np.log1p(np.asarray(values, dtype=float))
    if len(edges) < 10 or not len(x) or np.ptp(x) == 0:
        return None
    a, b = np.array(edges).T
    def statistic(v):
        d = v - v.mean()
        return float(len(v) / len(a) * (d[a] * d[b]).sum() / (d * d).sum())
    observed = statistic(x)
    rng = np.random.default_rng(seed)
    shuffled = np.array([statistic(rng.permutation(x)) for _ in range(PERMUTATIONS)])
    spread = float(shuffled.std())
    return {'i': observed, 'shuffled_mean': float(shuffled.mean()), 'shuffled_sd': spread,
            'z': (observed - float(shuffled.mean())) / spread if spread else None, 'permutations': PERMUTATIONS,
            'neighbour_pairs': len(edges)}


def spatial_summary(kit, table, reads, umis):
    """Where the reads fall. ``reads`` counts qualified cDNA and ``umis`` counted molecules, by barcode."""
    layout = layout_points(kit, table)
    names = layout['barcodes']
    read_counts = [sum(reads.get(names[i], 0) for i in members) for members in layout['members']]
    umi_counts = [sum(umis.get(names[i], 0) for i in members) for members in layout['members']]
    total = sum(read_counts)
    seen = sum(1 for b in names if reads.get(b))
    ranked = sorted((reads.get(b, 0) for b in names), reverse=True)
    half, running = 0, 0
    for half, n in enumerate(ranked, 1):
        running += n
        if running * 2 >= total:
            break
    return {'kit': kit.key, 'positions': len(names), 'positions_with_reads': seen, 'reads': total, 'umis': sum(umi_counts),
            'level': layout['level'], 'cells': len(layout['members']),
            'positions_holding_half_the_reads': half if total else None,
            'effective_positions': sc_barcodes.effective_barcodes([reads.get(b, 0) for b in names]),
            'autocorrelation': morans_i(read_counts, layout['edges']) if total else None,
            'map': {'x': [round(p[0], 3) for p in layout['points']], 'y': [round(p[1], 3) for p in layout['points']],
                    'reads': read_counts, 'umis': umi_counts}}


def run(args):
    out = Path(args.out).resolve()
    if not 1 <= args.threads <= 64 or not 0 <= args.mapq <= 60:
        raise ValueError('Threads must be 1–64 and MAPQ must be 0–60')
    if out.exists():
        raise FileExistsError(f'Choose a new output directory: {out}')
    kits = load_kits(args)
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent, prefix='.spatial-') as temp:
        stage = Path(temp)
        work, result = stage / 'work', stage / 'result'
        work.mkdir()
        result.mkdir(mode=0o700)
        files = {'inserts': 'inserts.fq.gz', 'legs': 'legs.fq.gz', 'leg1': 'leg1.fq.gz', 'leg2': 'leg2.fq.gz',
                 'read-table': 'reads.tsv.gz', 'index-assignments': 'assign.tsv.gz', 'summary': 'adapter.json',
                 'raw-lengths': 'raw.tsv', 'insert-lengths': 'insert.tsv'}
        command = [sys.executable, str(Path(__file__).with_name('ont_qc.py')), 'prepare', '--assay', 'rnaseq',
                   '--sample', args.sample, '--fastq', str(args.fastq)]
        for key, filename in files.items():
            command.extend(['--' + key, str(work / filename)])
        subprocess.run(command, check=True, stdout=subprocess.DEVNULL)
        adapter = json.loads((work / 'adapter.json').read_text())
        units = [u for u in load_units(args.fastq, work) if u.scope != 'native-unindexed']
        cdna = work / 'cdna.fq.gz'
        scopes, tagged = make_queries(units, kits, cdna, args.single_capture)
        rows, annotation_meta, families = [], None, None
        # One STARlong run for the whole library: barcode-qualified cDNA as trimmed, every other insert as it is.
        # The standard library metrics count all of them; the gene and spatial analyses use the qualified cDNA.
        query = work / 'all.fq.gz'
        with gzip.open(query, 'wt') as handle:
            with gzip.open(cdna, 'rt') as source:
                shutil.copyfileobj(source, handle)
            for unit in units:
                if unit.name not in tagged:
                    handle.write(f'@{unit.name}\n{unit.seq}\n+\n{unit.qual}\n')
        reference = reference_provenance(args.star_index, args.gtf, args.assembly)
        bam, star_log = work / 'inserts.bam', work / 'star.json'
        align(argparse.Namespace(fastq=query, index=args.star_index, output=bam, summary=star_log,
                                 star=args.star, samtools=args.samtools, threads=args.threads))
        star_version = json.loads(star_log.read_text())['version']
        if tagged:
            alignments, chroms = rna_qc.read_alignments(bam, args.samtools)
            alignments = {name: alignments[name] for name in tagged if name in alignments}
            annotation = rna_qc.read_annotation(args.gtf, transcript_regions=not args.rna_family_gtf)
            if not set(chroms).intersection(annotation.index):
                raise ValueError('No shared chromosomes between STAR index and GTF')
            annotation_meta = {k: annotation.metadata[k] for k in ('genes', 'sha256', 'gene_families')}
            rows, _ = rna_qc.analyze_units(tagged, alignments, annotation, args.mapq, collect_profiles=False)
            if args.rna_family_gtf:
                annotation = None
            families = scrna_families.analyze(args, work, rows, alignments, chroms, tagged, annotation)
            del annotation
            for row in rows:
                if row['mapping_status'] == 'unique':
                    row['mitochondrial'] = any(r['chrom'] in ('chrM', 'MT', 'chrMT', 'M') for r in alignments[row['unit_id']])
        metrics, entries = molecule_summary(rows, tagged, scopes)
        entries = list(entries)
        metrics['species_composition'] = scrna_species.analyze(args, work, tagged)
        if families:
            metrics['transcript_regions'] = families.pop('transcript_regions')
            metrics['transcript_metaplot'] = families.pop('transcript_metaplot')
            metrics['rna_families'] = families
        # One map per capture: reads of different sample indexes come from different sections.
        # Reads count every qualified cDNA of the capture; UMIs count its gene-assigned molecules.
        reads, umis = defaultdict(Counter), defaultdict(Counter)
        for unit in tagged.values():
            if unit['countable']:
                reads[unit['molecule_scope']][unit['barcode']] += 1
        for entry in entries:
            umis[entry['scope']][entry['barcode']] += entry['umis']
        spatial = {}
        for scope in sorted(reads):
            key = next(t['kit'] for t in tagged.values() if t['countable'] and t['molecule_scope'] == scope)
            spatial[scope] = spatial_summary(kits[key][0], kits[key][2], reads[scope], umis[scope])
        metrics['spatial'] = spatial
        summary = {
            'schema_version': 1, 'modality': 'spatial', 'assay_label': 'Spatial transcriptomics',
            'sample': args.sample, 'assembly': args.assembly,
            'input_sha256': digest(args.fastq), 'analysis_provenance': capture_analysis(),
            'raw_reads': adapter['raw']['count'], 'non_dimer_units': len(units),
            'reconstructed_parents': len({u.parent for u in units}), 'raw_median_bp': adapter['raw']['median'],
            'native_mgi_units': 0, 'adapter_family_counts': adapter.get('adapter_families', {}),
            'physical_indexes': {pair['scope_id']: {key: pair.get(key) for key in ('i5', 'i7')}
                                 for pair in adapter.get('index_pairing', {}).get('pairs', []) if pair.get('scope_id')},
            'scopes': scopes, 'metrics': metrics, 'mapq': args.mapq, 'star_version': star_version,
            'annotation': annotation_meta, 'reference': reference, 'single_capture': args.single_capture,
            'parse_well_map_sha256': None, 'recognition': getattr(args, 'recognition', None),
            'kits': {key: {'label': kit.label, 'layout': kit.layout, 'positions': len(table), 'source': kit.source}
                     for key, (kit, _, table) in kits.items()},
            'barcode_resources_sha256': {
                **({k.resource: sc_barcode_sets.MANIFEST[k.resource]['sha256'] for k in sc_layouts.SPATIAL_KITS} if args.barcodes else {}),
                **({'custom': digest(Path(args.barcode_positions))} if args.layout else {})},
        }
        summary['physical_library'] = physical_library_summary(adapter, work, 0)
        summary['library_metrics'] = sc_opening.standard_metrics(
            work, bam, sample=args.sample, assay='rnaseq', assembly=args.assembly,
            chrom_sizes=args.star_index / 'chrNameLength.txt', aligner='STARlong', mapq=args.mapq, samtools=args.samtools)
        rna_qc.write_tsv(result / 'barcode_gene_counts.tsv.gz', entries,
                         ['scope', 'barcode', 'gene_id', 'umis', 'exonic_umis'])
        (result / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
        import scrna_regions
        from scrna_metaplot_plot import figures as transcript_figures
        from scrna_report import family_plot
        from spatial_report import render
        figure = family_plot(families['cohorts']) if families else None
        region_figure = scrna_regions.figure(metrics['transcript_regions']) if families else None
        metaplots = transcript_figures(metrics.get('transcript_metaplot') or {})
        for name, content in (('rna_families.svg', figure), ('transcript_regions.svg', region_figure),
                              ('transcript_metaplot.svg', metaplots.get('all'))):
            if content:
                (result / name).write_bytes(content)
        (result / 'report.html').write_text(render(summary, family_figure=figure, region_figure=region_figure,
                                                  metaplot_figures=metaplots))
        if args.keep_work:
            shutil.move(work, result / 'work')
        os.rename(result, out)


def add_commands(sub):
    description = 'Shallow spatial transcriptomics library QC (Beta)'
    p = sub.add_parser('spatial', help=description, description=description)
    p.add_argument('--fastq', required=True, type=Path, help='One ONT FASTQ or FASTQ.gz')
    p.add_argument('--sample', required=True)
    p.add_argument('--assembly', required=True)
    p.add_argument('--barcodes', type=Path, help='Directory filled by prepare-sc-barcodes (built-in arrays)')
    p.add_argument('--layout', help='Custom layout, for example "B8 L:TCTTCAGCGTTCCCGAGA B6 U9 T". With --barcodes, the built-in arrays are tested too')
    p.add_argument('--barcode-positions', type=Path, help='Custom array: barcode, x and y per line')
    p.add_argument('--kit-name', help='Name shown for the custom layout')
    p.add_argument('--star-index', required=True, type=Path)
    p.add_argument('--gtf', required=True, type=Path)
    p.add_argument('--rna-family-gtf', type=Path)
    p.add_argument('--rna-source-panel', type=Path)
    p.add_argument('--repeatmasker', type=Path)
    p.add_argument('--minimap2', default='minimap2')
    p.add_argument('--species-panel', type=Path)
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
