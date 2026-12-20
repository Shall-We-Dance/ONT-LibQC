"""One sample page for a pool processed against several assemblies."""
import json
import re
from html import escape
from html.parser import HTMLParser

from report_brand import brand_bar
from report_export import add_pdf_export
from report_metrics import (COLLISION_ROWS, REPORT_CSS, REPORT_TOOLTIP_SCRIPT,
                            assay_reference_ranges, scoped_matrix_html, table_label_script, traffic_html)
from report_sublibrary import render_sublibrary_composition


class Panels(HTMLParser):
    """Retain the original per-library plots and links alongside pooled comparisons."""
    def __init__(self, page):
        super().__init__()
        self.page = page
        self.offsets = [0] + [m.end() for m in re.finditer('\n', page)]
        self.stack = []
        self.parts = {}
        self.feed(page)
        self.close()

    def position(self):
        line, col = self.getpos()
        return self.offsets[line - 1] + col

    def handle_starttag(self, tag, attrs):
        if tag in ('section', 'details', 'div'):
            self.stack.append((tag, self.position(), dict(attrs)))

    def handle_endtag(self, tag):
        if not self.stack or tag != self.stack[-1][0]:
            return
        _, start, attrs = self.stack.pop()
        key = attrs.get('id', '')
        classes = attrs.get('class', '').split()
        if 'profile-detail' in classes and not key:
            key = 'profile-' + attrs.get('data-scope', 'total')
        if 'profile-scope' in classes and 'profile-total' not in self.parts:
            self.parts['profile-total'] = self.page[start:self.page.index('>', self.position()) + 1]
        if 'library-structure-report' in classes:
            key = 'structure'
        if key:
            self.parts[key] = self.page[start:self.page.index('>', self.position()) + 1]


def section(anchor, title, body):
    return f"<section class='report-section' id='{anchor}'><h2>{title}</h2>{body}</section>"


def by_reference(groups, key):
    blocks = []
    for ref, group in groups.items():
        panel = group['parts'].get(key)
        if not panel:
            continue
        # Keep local controls and their targets in the same assembly.
        ids = set(re.findall(r"""\bid=['"]([\w-]+)['"]""", panel))
        for target in ids:
            panel = re.sub(r"""(?<=[#'"])""" + re.escape(target) + r"""(?=['"\s{])""",
                           ref + '-' + target, panel)
        panel = re.sub(r'<script>(.*?)</script>', r'<script>(()=>{\1})();</script>', panel, flags=re.S)
        blocks.append(f'<details><summary>{escape(ref)}</summary>{panel}</details>')
    return ''.join(blocks)


def custom_regions(sample, groups, labels):
    from custom_regions_ui import render_section
    assemblies, scopes = {}, {}
    for ref, group in groups.items():
        panel = group['parts'].get('custom-regions', '')
        match = re.search(r"""<script[^>]+id=['"]custom-payload['"][^>]*>(.*?)</script>""", panel, re.S)
        if not match:
            continue
        payload = json.loads(match[1])
        assemblies[ref] = {key: payload[key] for key in ('sizes', 'primary', 'parameters')}
        for sid, source in group['sources'].items():
            if source in payload['scopes']:
                scopes[sid] = dict(payload['scopes'][source], reference=ref, name=labels[sid])
    if not scopes:
        return ''
    ordered = {sid: scopes[sid] for sid in labels if sid in scopes}
    return render_section(dict(sample=sample, reference=next(iter(ordered.values()))['reference'],
                               assemblies=assemblies, scopes=ordered))


def microc_charts(sample, scopes, groups, report):
    from report_microc import mixed_comparisons
    from report_microc_layout import MicrocProfiles, overview_html
    charts = mixed_comparisons(sample, scopes, groups, report / 'data', report / 'assets')
    notes = {}
    for key in ('pairtools', 'ligation', 'mnase'):
        parts = []
        for ref, group in groups.items():
            panel = group['parts'].get(key, '')
            content = panel.partition('</summary>')[2].rpartition('</details>')[0]
            if content:
                parts.append(f'<h4>{escape(ref)}</h4>' + content)
        notes[key] = ''.join(parts)
    return overview_html('../assets/', MicrocProfiles(charts, notes, {}))


def index_table(rows, assay):
    selected = sorted({row['reference'] for row in rows if row['reference']})
    resolved = sum(bool(row['reference']) for row in rows)
    fields = [('Reference assemblies', ' / '.join(selected) or 'Unresolved'),
              ('Assay', assay), ('Library mode', 'Mixed genomes'),
              ('Assigned libraries', f'{resolved} of {len(rows)}')]
    identity = ''.join(f"<div class='identity-item'><small>{key}</small><strong>{escape(value)}</strong></div>"
                       for key, value in fields)

    parts = ["<div class='identity-card'><h3>Physical indexes</h3><div class='pair-table-scroll'>",
             "<table class='pair-table'><tr><th>Library</th><th>Genome</th><th>i5</th><th>i7</th></tr>"]
    for row in rows:
        sid = escape(row['scope'])
        parts.append(f'<tr data-sublibrary="{sid}"><td><strong>{sid}</strong></td>'
                     f'<td>{escape(row["reference"] or row["status"])}</td>'
                     f'<td>{escape(row["i5"] or "—")}</td><td>{escape(row["i7"] or "—")}</td></tr>')
    return ("<div class='identity-panel'><div class='identity-card'><h3>Library identity</h3>"
            + "<div class='identity-grid'>" + identity + '</div></div>'
            + ''.join(parts) + '</table></div></div></div>')


def rna_comparison(report, groups, labels):
    from rna_report import rna_overview_html, small_rna_block, scope_layout
    scopes, prefixes, details, small = {}, {}, [], []
    for ref, group in groups.items():
        path = 'data/rna/' + group['sample']
        data = json.loads((report / path / 'summary.json').read_text())
        for sid, source in group['sources'].items():
            if source in data['scopes']:
                scopes[sid] = data['scopes'][source]
                prefixes[sid] = '../' + path
            detail = group['parts'].get('rna-scope-' + source, '')
            if detail:
                detail = detail.replace('</summary>', ' · ' + escape(ref) + '</summary>', 1)
                details.append(detail.replace('rna-scope-total', 'rna-scope-' + sid))
        _, names, colors = scope_layout(data, labels)
        block = small_rna_block(data, names, colors, '../' + path)
        if block:
            small.append(f'<h3>{escape(ref)}</h3>' + block.replace('id="small-rna"', f'id="small-rna-{ref}"'))
    comparison = rna_overview_html({'scopes': scopes}, prefixes, labels, include_small=False)
    return comparison + ''.join(small + details)


def render_pool(report, pool, selection):
    sample = pool['sample']
    data = report / 'data'
    groups = {}
    assay = pool.get('assay', '')
    for ref, item in pool['reports'].items():
        child = item['sample']
        metrics = json.loads((data / 'metrics' / (child + '.json')).read_text())
        assay = metrics['assay']
        groups[ref] = dict(sample=child, metrics=metrics, sources={},
                           parts=Panels((report / 'samples' / (child + '.html')).read_text()).parts)

    kind = {'rnaseq': 'RNA-seq', 'chromatin': 'Chromatin', 'microc': 'Micro-C'}.get(assay, 'Pool')
    rows = pool['rows']
    libraries, scopes, sources, labels, details = [], [], {}, {}, ['']
    entries = rows or [dict(scope=f'genome{i}', reference=ref) for i, ref in enumerate(groups, 1)]
    for row in entries:
        sid, ref = row['scope'], row['reference']
        name = row.get('name') or sid
        label = sid if sid == name else f'{sid} · {name}'
        labels[sid] = f'{label} · {ref or "Unresolved"}' if rows else ref
        scope = {}
        if ref:
            group = groups[ref]
            metrics = group['metrics']
            source = sid if rows else 'total'
            original = next(s for s in metrics['sub_libraries'] if s['scope_id'] == sid) if rows else metrics
            scope = dict(original)
            group['sources'][sid] = source
            sources[sid] = group['sample'] + '.' + source
            panel = group['parts'].get('profile-' + source, '')
            details.append(panel.split('</summary>', 1)[-1].removesuffix('</details>') if panel.startswith('<details') else panel)
        units = row.get('units', scope.get('library_units', row.get('screened', 0)))
        scope.update(scope_id=sid, scope_name=name, reference_assembly=ref,
                     library_units=units, scope_unit_fraction=units / max(1, pool['units']))
        if rows:
            scope.update(i5=row['i5'], i7=row['i7'])
            libraries.append(scope)
        if ref:
            scope['complete_rate_denominator_raw_reads'] = pool['raw_reads']
            scope['complete_read_rate'] = scope['complete_reads'] / max(1, pool['raw_reads'])
            scopes.append(dict(scope, scope_name=labels[sid]))

    metric = dict(sample=sample, assay=assay, reference_assembly='mixed', raw_reads=pool['raw_reads'],
                  library_units=pool['units'], sub_libraries=libraries)
    (data / 'metrics').mkdir(exist_ok=True)
    (data / 'metrics' / (sample + '.json')).write_text(json.dumps(metric, indent=2))
    blocks = []
    if libraries:
        blocks.append(render_sublibrary_composition(dict(metric, sub_libraries=[
            dict(s, scope_name=labels[s['scope_id']]) for s in libraries])))
    if pool.get('screen'):
        from species_composition import render
        species = render(pool['screen'], labels)
        blocks.append(species.removesuffix('</section>') +
                      '<details><summary>Genome selection</summary>' + selection + '</details></section>')
    else:
        blocks.append(section('species-composition', 'Genome selection', selection))
    if scopes:
        from report_profiles import render_profiles_card
        cfg = json.loads((data / 'resolved_config.json').read_text())
        ranges = assay_reference_ranges(cfg, assay)

        blocks.insert(0, "<div class='traffic-grid'>" + ''.join(
            traffic_html(scope, ranges, assay) for scope in scopes) + '</div>')

        def matrix(*keys):
            return scoped_matrix_html(scopes, keys, ranges, summary=True)

        blocks.append(section('sequencing', 'ONT sequencing', matrix(
            'raw_reads', 'sequencing_yield_call', 'mean_read_q', 'raw_median_bp',
            'raw_n50_bp', 'complete_read_rate')))
        quality = index_table(rows, kind) if rows else ''
        quality += matrix('scope_unit_fraction', 'adapter_dimer_rate', 'insert_median_bp',
                          'outer_complete_unit_rate', 'primary_mapping_rate', 'mappable_library_units')
        quality += ("<details class='metric-group'><summary>All structure and index metrics</summary>"
                    + matrix('library_units', 'outer_complete_units', 'concatemer_rate',
                             'units_per_complete_read', 'canonical_adapter_dimer_units',
                             'probable_adapter_dimer_units', 'raw_structure_dimer_rate') + '</details>')
        structure = by_reference(groups, 'structure')
        if structure:
            quality += '<h3>Library structure</h3>' + structure
        blocks.append(section('library-shape', 'Library quality', quality))
        blocks.append(render_profiles_card(sample, [{}] + scopes, details, report / 'assets',
                                           data / 'gene_profile', '../assets/', sources=sources,
                                           rna_summary=None if assay == 'chromatin' else {}))
        if assay == 'rnaseq':
            blocks.append(section('rna-qc', 'RNA QC · Beta', rna_comparison(report, groups, labels)))
        elif assay == 'chromatin':
            blocks.append(section('assay-qc', 'Chromatin QC', matrix(
                *COLLISION_ROWS, 'collision_contributing_molecules', 'usable_fragments',
                'usable_fragment_rate', 'mitochondrial_fraction')))
            blocks.append(custom_regions(sample, groups, labels))
        elif assay == 'microc':
            blocks.append(section('assay-qc', 'Micro-C QC', matrix(
                'unique_valid_contacts', 'cis_ratio', 'long_range_cis_fraction', 'valid_contact_rate')
                + microc_charts(sample, scopes, groups, report)))
        myco = matrix('mycoplasma_status', 'mycoplasma_screened_reads', 'mycoplasma_qualifying_reads',
                       'mycoplasma_qualifying_loci', 'mycoplasma_qualifying_fraction')
        if all(s.get('mycoplasma_status') == 'NOT_CONFIGURED' for s in scopes):
            myco = "<p class='muted'>Mycoplasma screening was off for this run.</p>"
        blocks.append(section('contamination', 'Contamination screening', myco))

        panels = {}
        for ref, group in groups.items():
            path = data / 'spike_in' / (group['sample'] + '.json')
            if path.is_file():
                panels[ref] = json.loads(path.read_text()).get('candidates') or {}
        candidates = {key: entry for panel in panels.values() for key, entry in panel.items()}
        if candidates:
            from report_spike_matrix import spike_matrix_html
            blocks.append(spike_matrix_html({'candidates': candidates}, scopes, sample, panels=panels))
        else:
            spike = ("<p class='muted'>Spike-in screening was off for this run.</p>"
                     if all(s.get('spike_in_status') == 'NOT_CONFIGURED' for s in scopes)
                     else matrix('spike_in_status', 'spike_in_screened_reads', 'spike_in_reads', 'spike_in_fraction'))
            blocks.append(section('spike-screen', 'Spike-in candidate screen', spike))

    elif rows:
        blocks.append(section('library-shape', 'Library quality', index_table(rows, kind)))

    nav = ''.join(f'<a href="#{key}">{title}</a>' for key, title in [
        ('sublibrary-composition', 'Sublibraries'), ('species-composition', 'Genomes'),
        ('sequencing', 'Sequencing'), ('library-shape', 'Library quality'), ('profiles', 'Size &amp; profiles'),
        ('rna-qc', 'RNA QC'), ('assay-qc', 'Assay QC'), ('custom-regions', 'Custom regions'),
        ('contamination', 'Contamination'), ('spike-screen', 'Spike-in')]
        if any(f"id='{key}'" in block or f'id="{key}"' in block for block in blocks))
    title = escape(sample)
    return add_pdf_export(f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>{title}</title>
<style>{REPORT_CSS}</style></head><body>{brand_bar('../assets/ont-libqc-mark.svg')}
<header class="report-hero"><h1 class="sample-name">{title}</h1>
<div class="hero-meta"><span>{kind}</span><span>Mixed genomes</span><span>{pool['raw_reads']:,} raw reads</span></div></header>
<nav class="report-nav">{nav}</nav>{''.join(blocks)}
<footer class="report-footer"><p class="report-download-links"><a href="../downloads.html">Browse report files</a></p></footer>
{REPORT_TOOLTIP_SCRIPT}{table_label_script([dict(s,scope_name=labels[s['scope_id']]) for s in libraries])}</body></html>""")
