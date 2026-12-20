"""Route pooled libraries to genome-specific downstream samples in one job."""
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
import gzip
from html import escape
import json

MIN_SUPPORT = 5


def choose(counts, references):
    """Require a strict majority of confident votes, independent of menu order."""
    votes = {key: counts.get(key, 0) for key in references}
    best = max(votes, key=votes.get)
    if votes[best] < MIN_SUPPORT:
        return None, 'Low support'
    if votes[best] * 2 <= sum(votes.values()):
        return None, 'No majority'
    return best, 'Selected'


def plan(summary, screen, references, calls):
    by_scope = {row['scope']: row for row in screen['rows']}
    pairs = [pair for pair in summary['index_pairing']['pairs'] if pair['unit_ids']]
    indexed = any(pair['i5'] or pair['i7'] for pair in pairs)
    groups = defaultdict(lambda: {'pairs': [], 'units': []})
    rows = []
    if indexed:
        for pair in pairs:
            scope = pair['scope_id']
            row = by_scope[scope]
            ref, status = choose(row['counts'], references)
            rows.append(dict(scope=scope, name=pair['name'], i5=pair['i5'], i7=pair['i7'],
                             screened=row['n'], counts=row['counts'], units=len(pair['unit_ids']),
                             raw_reads=pair.get('raw_reads'), reference=ref, status=status))
            if ref:
                group = groups[ref]
                group['pairs'].append({k: pair[k] for k in ('scope_id', 'name', 'i5', 'i7')})
                group['units'].extend(pair['unit_ids'])
    else:
        # Without physical indexes, only confident inserts can be separated.
        counts = by_scope['Total inserts']['counts']
        for call in calls:
            ref = call['species']
            if ref in references and counts.get(ref, 0) >= MIN_SUPPORT:
                groups[ref]['units'].append(call['unit_id'])
    return rows, groups


def split_reads(root, groups):
    """A concatemer can contribute to two genomes. Filter units again in prepare."""
    destinations = defaultdict(set)
    with ExitStack() as stack:
        for ref, group in groups.items():
            output = stack.enter_context(gzip.open(root / f'routed_{ref}.fastq.gz', 'wb', compresslevel=1))
            for uid in group['units']:
                destinations[uid.rsplit('|u', 1)[0].encode()].add(output)
            (root / f'{ref}.units.json').write_text(json.dumps(group))
        with gzip.open(root / 'input.fastq.gz', 'rb') as raw:
            for header in raw:
                record = header + raw.readline() + raw.readline() + raw.readline()
                for output in destinations.pop(header[1:].strip(), ()):
                    output.write(record)
    if destinations:
        raise ValueError('Pooled read identifiers changed during routing')


def route(root, cfg, sample):
    qc = root / cfg['output_dir'] / 'qc'
    summary = json.loads((qc / 'adapters' / f'{sample}.summary.json').read_text())
    prefix = qc / 'species_composition' / sample
    screen = json.loads(prefix.with_suffix('.json').read_text())
    candidates = cfg.pop('mixed_references')
    with gzip.open(prefix.with_suffix('.units.tsv.gz'), 'rt') as stream:
        rows, groups = plan(summary, screen, candidates, csv.DictReader(stream, delimiter='\t'))
    if groups:
        split_reads(root, groups)
    original = cfg['samples'].pop(sample)
    total = next(r for r in screen['rows'] if r['scope'] == 'Total inserts')
    overview = dict(sample=sample, references=list(candidates), rows=rows, total=total,
                    raw_reads=summary['raw']['count'], complete_reads=summary['complete_reads'],
                    units=summary['library_units'], reports={}, min_support=MIN_SUPPORT,
                    method=screen.get('method'), policy=screen.get('policy'), assay=original['type'],
                    screen=dict(screen, reference='mixed'))
    for ref, group in groups.items():
        name = f'{sample}_{ref}'
        cfg['samples'][name] = dict(original, **candidates[ref], reference=ref,
                                    fastq=[f'/job/routed_{ref}.fastq.gz'], routed_units=f'/job/{ref}.units.json')
        overview['reports'][ref] = dict(sample=name, units=len(group['units']))
    (root / 'routing.json').write_text(json.dumps(overview, indent=2))
    # Each child supplies its own reference, mapper and host-specific spike-in panel.
    if groups:
        cfg['default_reference'] = next(iter(groups))
    cfg['spike_in'] = {'enabled': False}


def selection_rows(total, rows):
    """Show the residual so that the table adds up even with unresolved indexes."""
    yield dict(scope='', name='Whole pool', screened=total['n'], counts=total['counts'])
    remaining = Counter(total['counts'])
    for row in rows:
        remaining.subtract(row['counts'])
        yield row
    if rows and sum(remaining.values()):
        yield dict(scope='', name='Unassigned or ambiguous index', screened=sum(remaining.values()),
                   counts=remaining, status='Unassigned')


def selection_table(overview):
    rows = overview['rows']
    total = overview['total']
    keys = overview['references']

    def cell(n, screened):
        if not screened:
            return '<td>—</td>'
        return f'<td>{n:,}<br><small class="muted">{n / screened:.1%}</small></td>'

    parts = []
    if rows:
        parts.append(f'<p>A genome needs at least {MIN_SUPPORT} matches and more than half of a '
                     'sublibrary’s confident calls. Percentages use all screened inserts in the row.</p>')
    else:
        parts.append(f'<p>Inserts are grouped by genome because the pool has no distinct indexes. '
                     f'Each group includes only confident matches and requires at least {MIN_SUPPORT} inserts.</p>')
    parts.append('<div class="table-scroll"><table><thead><tr><th>Library</th><th>Screened</th>')
    parts.extend(f'<th>{escape(k)}</th>' for k in keys)
    parts.append('<th>Unresolved</th><th>Reference</th></tr></thead><tbody>')
    for row in selection_rows(total, rows):
        sid = row['scope']
        label = escape(row['name'])
        if sid:
            label = (escape(sid)
                     + (f' · {label}' if row['name'] != sid else ''))
            label += '<br><small>' + escape(' / '.join([row['i5'] or '–', row['i7'] or '–'])) + '</small>'
        votes = [row['counts'].get(k, 0) for k in keys]
        confident = sum(votes)
        unresolved = row['screened'] - confident
        result = row.get('status', '—')
        if row.get('reference'):
            result = (escape(row['reference']) +
                      f'<br><small class="muted">{max(votes):,} of {confident:,} calls</small>')
        parts.append(f'<tr><th scope="row">{label}</th><td>{row["screened"]:,}</td>'
                     + ''.join(cell(n, row['screened']) for n in [*votes, unresolved])
                     + f'<td>{result}</td></tr>')
    parts.append('</tbody></table></div>')
    remaining = overview['units'] - sum(r['units'] for r in overview['reports'].values())
    if remaining:
        noun = 'unit' if remaining == 1 else 'units'
        parts.append(f'<p>{remaining:,} {noun} left unassigned to a genome.</p>')
    if not overview['reports']:
        parts.append('<p>Check the candidate genomes and index pairs, or add more reads to resolve this pool.</p>')
    parts.append('<a href="../data/genome-selection.json">Download selection data</a>')
    return ''.join(parts)


def finish_report(root, report):
    from report_brand import copy_mark, downloads_page
    from report_provenance import RELEASE_VERSION
    from report_mixed import render_pool
    overview = json.loads((root / 'routing.json').read_text())
    copy_mark(report / 'assets')
    for directory in ('samples', 'data'):
        (report / directory).mkdir(parents=True, exist_ok=True)
    downloads = report / 'downloads.html'
    item = '<li><a href="data/genome-selection.json">Genome selection</a></li>'
    if overview['reports']:
        contents = downloads.read_text()
        if 'data/genome-selection.json' not in contents:
            downloads.write_text(contents.replace('</ul>', item + '</ul>', 1))
    else:
        downloads.write_text(downloads_page(item))
        manifest = {'schema_version': 1, 'report_version': RELEASE_VERSION, 'samples': []}
        (report / 'manifest.json').write_text(json.dumps(manifest))
    (report / 'data/genome-selection.json').write_text(json.dumps(overview, indent=2))
    page = render_pool(report, overview, selection_table(overview))
    (report / 'samples' / (overview['sample'] + '.html')).write_text(page)
    manifest = json.loads((report / 'manifest.json').read_text())
    manifest['samples'] = [overview['sample']] if overview['reports'] else []
    (report / 'manifest.json').write_text(json.dumps(manifest, indent=2))
    for group in overview['reports'].values():
        (report / 'samples' / (group['sample'] + '.html')).unlink()
