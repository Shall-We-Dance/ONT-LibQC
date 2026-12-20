#!/usr/bin/env python3
"""Validate, preview and transactionally refresh retained report presentation.

Deployment inventory lives in an external manifest, never in the repository.
This command neither maps reads nor changes retained metric/analysis records.
"""
import argparse
import datetime
import fcntl
import hashlib
import html
from html.parser import HTMLParser
import json
import os
from pathlib import Path
import re
import shutil
import tempfile
import uuid
import zipfile

from custom_regions_ui import upgrade_html as refresh_custom_controls
from report_bundle import validate
from report_export import add_pdf_export
from report_metrics import (COLLISION_ROWS, CONTACT_RATIOS, METRIC_META, REPORT_CSS, REPORT_TOOLTIP_SCRIPT,
                            contact_filter_details_html, contact_ratio_detail_rows, metric_reference_cell,
                            scope_metric_cell, scoped_metric_rows, table_label_script, MATRIX_LABELS,
                            metric_heading, contact_ratio_detail_cell)
from report_palette import scope_color
from report_profiles import render_profiles_card
from report_sublibrary import render_sublibrary_composition
from report_provenance import RELEASE_VERSION
from species_composition import render as render_species

VOID = {'area', 'base', 'br', 'col', 'embed', 'hr', 'img', 'input', 'link', 'meta', 'param', 'source', 'track', 'wbr'}


class Elements(HTMLParser):
    """Locate balanced source ranges without rewriting unrelated HTML or scripts."""
    def __init__(self, text):
        super().__init__(convert_charrefs=False)
        self.text, self.stack, self.elements = text, [], []
        self.lines = [0]
        for line in text.splitlines(True): self.lines.append(self.lines[-1]+len(line))
        self.feed(text)
        self.close()

    def position(self):
        line, col = self.getpos()
        return self.lines[line-1]+col

    def handle_starttag(self, tag, attrs):
        start = self.position()
        opened = start+len(self.get_starttag_text())
        node = dict(tag=tag, attrs=dict(attrs), start=start, end=opened, open_end=opened,
                    parent=self.stack[-1] if self.stack else None)
        self.elements.append(node)
        if tag not in VOID: self.stack.append(node)

    def handle_startendtag(self, tag, attrs):
        self.handle_starttag(tag, attrs)
        if tag not in VOID: self.stack.pop()

    def handle_endtag(self, tag):
        # Only matched, explicit closing tags are eligible replacement boundaries.
        for i in range(len(self.stack)-1, -1, -1):
            if self.stack[i]['tag'] == tag:
                node = self.stack[i]
                node['end'] = self.text.index('>', self.position())+1
                node['closed'] = True
                del self.stack[i:]
                return

    def within(self, node, parent):
        return parent['start'] < node['start'] and node['end'] < parent['end']

    def fragment(self, node):
        if not node.get('closed'): raise ValueError('Unclosed presentation element')
        return self.text[node['start']:node['end']]


def replace_ranges(text, replacements):
    end = len(text)
    # From the end of the text backwards. An insertion (an empty range) at the start of a replaced
    # element is applied after that element, so it lands in front of it.
    for node, replacement in sorted(replacements, key=lambda pair: (pair[0]['start'], pair[0]['end']), reverse=True):
        if not node.get('closed') or node['end'] > end: raise ValueError('Overlapping presentation replacements')
        text = text[:node['start']]+replacement+text[node['end']:]
        end = node['start']
    return text


# A sublibrary TSS–TES plot is a single deepTools series. Older renderers used
# navy or a previous scope palette for the curve and uncertainty band.
GENE_SERIES_PAINT = re.compile(
    r"""(\b(?:fill|stroke)(?:=["']|:\s*))(?:#000080|#2a6cbd|#23877f|#8364b2|#b66b35|"""
    r"""#2878c8|#df7a14|#219357|#9356c0|#ca4d87|#1196aa|#819610|#d34d45|"""
    r"""#427c9b|#a4547c|#68863b|#675ea4|#e64b35|#4dbbd5|#00a087|#3c5488|"""
    r"""#f39b7f|#8491b4|#91d1c2|#dc0000|#7e6148|#b09c85)\b""", re.IGNORECASE,
)


def refresh_gene_profile_color(path, sid):
    if path.is_file():
        original = path.read_text()
        color = scope_color(sid)
        updated = GENE_SERIES_PAINT.sub(lambda m: m[1] + color, original)
        if updated != original:
            path.write_text(updated)


def refresh_profile_layout(root, sample, text):
    parsed = Elements(text)
    sections = [n for n in parsed.elements if n['attrs'].get('id') == 'profiles']
    if len(sections) != 1: raise ValueError('Expected one profiles section: '+sample)
    section = sections[0]
    metric = json.loads((root/'data/metrics'/f'{sample}.json').read_text())
    scopes = [dict(metric, scope_id='total', scope_name='Total library')]+metric.get('sub_libraries', [])
    ids = [scope.get('scope_id') for scope in scopes]
    if any(not isinstance(sid, str) or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', sid) for sid in ids) or len(set(ids)) != len(ids):
        raise ValueError('Invalid retained scope identifiers')
    mixture = next((n for n in parsed.elements if n['attrs'].get('id') == 'sublibrary-composition'), None)
    composition = [(mixture, render_sublibrary_composition(metric))] if mixture else []
    if metric.get('assay') == 'microc':
        required = [root/'assets'/f"{sample}.{s['scope_id']}.full_library_profiles.tsv" for s in scopes[1:] or scopes]
        # An upgraded bundle may retain readable SVGs after their source tables
        # have been pruned. Rebuilding its card would drop those existing panels.
        embedded = {n['attrs'].get('id') for n in parsed.elements if parsed.within(n, section)}
        if 'pairtools' in embedded:
            required.append(root/'data/pairtools'/f'{sample}.json')
        if 'ligation' in embedded:
            ligation = next(n for n in parsed.elements if n['attrs'].get('id') == 'ligation' and parsed.within(n, section))
            panels = [n for n in parsed.elements if 'ligation-comparisons' in n['attrs'].get('class', '').split()
                      and parsed.within(n, ligation)]
            # Old cards combined both panels in .microc.ligation.svg. Keep that
            # image intact if either data source for it has since been pruned.
            # Split cards only need the inputs for the panels actually present.
            sources = [('ligation', 'json'), ('ligation_lengths', 'units.tsv.gz')]
            images = {Path(n['attrs'].get('src', '')).name for n in parsed.elements
                      if n['tag'] == 'img' and any(parsed.within(n, panel) for panel in panels)}
            for key, suffix in sources:
                if not panels or f'{sample}.microc.{key}.svg' in images:
                    required.append(root/'data/ligation'/f'{sample}.{suffix}')
        if 'mnase' in embedded:
            required.append(root/'data/ligation'/f'{sample}.mnase_fragments.tsv.gz')
        if any(not path.is_file() for path in required):
            return replace_ranges(text, composition)
    rna_path = root/'data/rna'/sample/'summary.json'
    rna = json.loads(rna_path.read_text()) if metric.get('assay') == 'rnaseq' and rna_path.is_file() else None
    for sid in ids[1:]:
        refresh_gene_profile_color(root/'assets'/f'{sample}.{sid}.TSS_TES.svg', sid)
    scope_html = {}
    for node in parsed.elements:
        if 'profile-scope' not in node['attrs'].get('class', '').split() or not parsed.within(node, section): continue
        ancestor = node['parent']
        sid = 'total' if len(scopes) == 1 else None
        while ancestor and ancestor is not section:
            if ancestor['attrs'].get('data-scope'): sid = ancestor['attrs']['data-scope']; break
            if 'pooled-profile' in ancestor['attrs'].get('class', '').split(): sid = 'total'; break
            ancestor = ancestor['parent']
        if sid is None and node['parent'] is section:
            # Legacy reports put every scope directly under the profiles heading.
            images = [img['attrs'].get('src', '') for img in parsed.elements
                      if img['tag'] == 'img' and parsed.within(img, node)]
            found = [scope for scope in ids if any(Path(src).name.startswith(f'{sample}.{scope}.') for src in images)]
            if len(found) == 1:
                sid = found[0]
        if sid is None or sid in scope_html: raise ValueError('Cannot identify historical profile scope: '+sample)
        scope_html[sid] = parsed.fragment(node)
    if set(scope_html) != {s['scope_id'] for s in scopes}: raise ValueError('Retained profile scopes do not match metrics: '+sample)
    microc = None
    if metric.get('assay') == 'microc':
        from report_microc_layout import prepare_microc_profiles
        microc = prepare_microc_profiles(sample, scopes, root/'data', root/'assets', '../assets/', '../data')
    chromatin = metric.get('assay') == 'chromatin'
    if chromatin:
        from report_regions import refresh_region_color
        for scope in scopes:
            sid = scope['scope_id']
            refresh_region_color(root/'assets'/f'{sample}.{sid}.regions.svg', scope_color(sid))
    if len(scopes) == 1 and rna is None and not microc and not chromatin:
        # Single-library figures are already retained verbatim. Older reports
        # embed them inside Library quality; do not add a second card frame.
        new = parsed.fragment(section)
        ancestor = section['parent']
        while ancestor and ancestor['attrs'].get('id') != 'library-shape':
            ancestor = ancestor['parent']
        if ancestor and 'report-section' in section['attrs'].get('class', '').split():
            new = ("<div class='library-profiles' id='profiles'><h3>Size and genomic profiles</h3>"
                   + scope_html['total'] + '</div>')
    else:
        new = render_profiles_card(sample, scopes, [scope_html[s['scope_id']] for s in scopes],
                                   root/'assets', root/'data/gene_profile', '../assets/',
                                   rna_summary=rna, rna_prefix='../data/rna/'+sample, microc=microc)
    replacements = [(section, new)]
    if chromatin or rna is not None or microc:
        quality = section['parent']
        while quality and chromatin and quality['attrs'].get('id') != 'library-shape':
            quality = quality['parent']
        if quality and quality['attrs'].get('id') == 'library-shape':
            # Move only the profiles section. Sibling evidence inside Library
            # quality and independent replacements keep their source ranges.
            after_quality = dict(start=quality['end'], end=quality['end'], closed=True)
            replacements = [(section, ''), (after_quality, new)]
    if chromatin or microc:
        nav_links = {n['attrs'].get('href'): n for n in parsed.elements if n['tag'] == 'a'
                     and n['parent'] and n['parent']['tag'] == 'nav'}
        profile_link = nav_links.get('#profiles')
        anchor = profile_link or nav_links.get('#library-shape')
        if anchor:
            label = 'Size &amp; Micro-C QC' if microc else 'Size &amp; profiles'
            link = f"<a href='#profiles'>{label}</a>"
            navigation = link if profile_link and microc else parsed.fragment(anchor)
            if not profile_link:
                navigation += link
            if microc:
                for panel, title in [('pairtools', 'Pairtools'), ('ligation', 'Ligation'), ('mnase', 'MNase')]:
                    if panel in microc.section_ids and '#' + panel not in nav_links:
                        navigation += f"<a href='#{panel}'>{title}</a>"
            if navigation != parsed.fragment(anchor):
                replacements.append((anchor, navigation))
    if rna is not None:
        # The family and region comparison, small RNA and the transcript metaplots open the RNA section.
        # Earlier layouts kept them in this section under other names or in the profiles card.
        from rna_report import rna_overview_html
        labels = {scope['scope_id']: scope.get('scope_name', scope['scope_id']) for scope in scopes[1:]}
        overview = rna_overview_html(rna, '../data/rna/' + sample, labels)
        assay = next((n for n in parsed.elements if n['attrs'].get('id') == 'rna-qc' and n.get('closed')), None)
        stale = []
        for node in parsed.elements:
            if not assay or node['parent'] is not assay:
                continue
            classes = set(node['attrs'].get('class', '').split())
            if classes & {'rna-comparison', 'rna-overview'} or (node['tag'] == 'style' and '.rna-comparison{' in parsed.fragment(node)):
                stale.append(node)
        if stale:
            replacements += [(stale[0], overview)] + [(node, '') for node in stale[1:]]
        elif assay:
            children = [n for n in parsed.elements if n['parent'] is assay and n.get('closed')]
            anchor = next((n for n in children if 'rna-metadata' in n['attrs'].get('class', '').split()), None) \
                or next((n for n in children if n['tag'] == 'h2'), None)
            position = anchor['end'] if anchor else assay['open_end']
            replacements.append((dict(start=position, end=position, closed=True), overview))
        # Retained RNA assay cards own their text, tables and evidence colors.
        # Update just the identity marker and the two custom properties in the header.
        for scope in scopes[1:]:
            sid = scope['scope_id']
            card = next((n for n in parsed.elements if n['tag'] == 'details' and
                         n['attrs'].get('id') == 'rna-scope-' + sid and n['attrs'].get('data-scope') == sid), None)
            if card:
                old = parsed.fragment(card)
                header, end, body = old.partition('</summary>')
                if end:
                    color = scope_color(sid)
                    header = re.sub(r'(--scope-(?:tint|border):|background:)#[0-9a-fA-F]{6}',
                                    lambda m: m[1] + color, header)
                    replacements.append((card, header + end + body))
    if microc:
        for node in parsed.elements:
            parent = node['parent']
            if parsed.within(node, section):
                continue
            if node['tag'] == 'section' and node['attrs'].get('id') in microc.section_ids:
                replacements.append((node, ''))
            if parent and parent['attrs'].get('id') == 'assay-qc':
                if node['tag'] == 'h3' and 'Micro-C valid-contact funnel' in parsed.fragment(node):
                    replacements.append((node, ''))
                if node['tag'] == 'div' and 'plots' in node['attrs'].get('class', '').split():
                    # Only the legacy native-contact gallery is moved into the scope disclosures.
                    images = [n['attrs'].get('src', '') for n in parsed.elements
                              if n['tag'] == 'img' and parsed.within(n, node)]
                    if images and all(src.endswith(('.contact_funnel.svg', '.contact_distances.svg')) for src in images):
                        replacements.append((node, ''))
    page = replace_ranges(text, replacements + composition)
    if rna is not None:
        from rna_report import color_transcript_assets
        page = color_transcript_assets(page, sample, scopes, rna, rna_path.parent,
                                       root/'assets', '../data/rna/' + sample, '../assets/')
    return page


def refresh_collision_rows(root, sample, text):
    """Update only the collision rows using the retained per-scope counts."""
    label = METRIC_META["collision_oe"][0]
    if label not in text:
        return text
    metric = json.loads((root/'data/metrics'/f'{sample}.json').read_text())
    scopes = [dict(metric, scope_name='Total library'), *metric.get('sub_libraries', [])]
    parsed = Elements(text)
    labels = [METRIC_META[k][0] for k in COLLISION_ROWS]
    rows = [n for n in parsed.elements if n['tag'] == 'tr' and
            any('>' + name + ' <b>' in parsed.fragment(n) for name in labels)]
    if not rows:
        return text
    parent = rows[0]['parent']
    headers = [html.unescape(parsed.fragment(n)[4:-5]) for n in parsed.elements
               if n['tag'] == 'th' and n['parent']['parent'] is parent]
    if (headers[1:-1] != [s.get('scope_name', s.get('scope_id')) for s in scopes]
            or any(n['parent'] is not parent for n in rows)
            or '>' + label + ' <b>' not in parsed.fragment(rows[0])):
        raise ValueError('Collision table columns do not match the retained metrics')
    rendered = scoped_metric_rows(scopes, COLLISION_ROWS, {})
    return replace_ranges(text, [(rows[0], rendered)] + [(n, '') for n in rows[1:]])


def refresh_contact_ratios(root, sample, text):
    """Move contact evidence into its existing group without replacing unrelated retained rows."""
    if not any(METRIC_META[key][0] + ' <b>' in text for key in CONTACT_RATIOS):
        return text
    metric = json.loads((root/'data/metrics'/f'{sample}.json').read_text())
    if metric.get('assay') != 'microc':
        return text
    parsed = Elements(text)
    section = next((n for n in parsed.elements if n['attrs'].get('id') == 'assay-qc'), None)
    if not section:
        return text
    tables = [n for n in parsed.elements if n['tag'] == 'table' and parsed.within(n, section)
              and 'qc-metrics' in n['attrs'].get('class', '').split()]
    if not tables:
        return text
    scopes = [dict(metric, scope_name='Total library'), *metric.get('sub_libraries', [])]
    names = [s.get('scope_name', s.get('scope_id')) for s in scopes]

    def table_cells(table):
        headers, rows = [], {}
        for node in parsed.elements:
            if parsed.within(node, table):
                if node['tag'] == 'th':
                    headers.append(node)
                elif node['tag'] == 'td':
                    rows.setdefault(node['parent']['start'], []).append(node)
        labels = [html.unescape(parsed.fragment(n).split('>', 1)[1][:-5]) for n in headers]
        if labels[1:-1] != names:
            raise ValueError('Micro-C QC columns do not match the retained metrics')
        return headers[0]['parent'], rows.values()

    def evidence_missing(scope, key, old):
        # Partially retained JSON must not erase counts or limits still present in the HTML.
        n, d, ci = CONTACT_RATIOS[key]
        return ((re.search(r'\d/[\d,]+', old) and (scope.get(n) is None or scope.get(d) is None))
                or (ci and re.search(r'(?:Wilson 95% CI |\[)\d+[.\d]*%', old)
                    and (scope.get(ci+'_ci95_low') is None or scope.get(ci+'_ci95_high') is None)))

    # Recover only the three notes emitted by earlier renderers, and only if
    # their source fields were pruned. These copies are used for display only.
    evidence_scopes = [dict(scope) for scope in scopes]

    def retain_notes(scope, key, old):
        def supply(field, value):
            if scope.get(field) is None:
                scope[field] = value
        numerator, denominator, ci = CONTACT_RATIOS[key]
        counts = re.search(r'Count ([0-9,]+)/([0-9,]+)', old)
        if counts:
            supply(numerator, int(counts[1].replace(',', '')))
            supply(denominator, int(counts[2].replace(',', '')))
        interval = re.search(r'Wilson 95% CI ([0-9.]+)%–([0-9.]+)%', old)
        if ci and interval:
            supply(ci+'_ci95_low', float(interval[1]) / 100)
            supply(ci+'_ci95_high', float(interval[2]) / 100)
        if 'Low contact count' in old:
            supply('contact_evidence_status', 'insufficient_contacts')

    updates = []
    matched = False
    _, rows = table_cells(tables[0])
    for cells in rows:
        label = parsed.fragment(cells[0])
        key = next((k for k in CONTACT_RATIOS if '>' + METRIC_META[k][0] + ' <b>' in label), None)
        if key is None:
            continue
        matched = True
        if len(cells) != len(scopes) + 2:
            raise ValueError('Micro-C QC columns do not match the retained metrics')
        for i, (cell, scope) in enumerate(zip(cells[1:-1], scopes)):
            previous = parsed.fragment(cell)
            disclosure = re.fullmatch(r"<td><details class='contact-ratio'><summary>(.*?)</summary>"
                                      r"((?:<small>(?:Count [0-9][0-9,]*/[0-9][0-9,]*|"
                                      r"Wilson 95% CI \d+(?:\.\d+)?%–\d+(?:\.\d+)?%|"
                                      r"Low contact count)</small>)+)</details></td>", previous, re.DOTALL)
            if disclosure:
                retain_notes(evidence_scopes[i], key, disclosure[2])
                reading = (scope_metric_cell(scope, key, {}) if scope.get(key) is not None
                           else '<td>' + disclosure[1] + '</td>')
                updates.append((cell, reading))
            elif scope.get(key) is not None and '<details' not in previous and not evidence_missing(scope, key, previous):
                updates.append((cell, scope_metric_cell(scope, key, {})))
        if key == 'cis_ratio':
            updates.append((cells[-1], metric_reference_cell(key, {}, scopes[0])))
    if not matched:
        return text

    summary = next((n for n in parsed.elements if n['tag'] == 'summary' and parsed.within(n, section)
                    and parsed.fragment(n).split('>', 1)[1].rsplit('<', 1)[0].strip()
                    == 'Contact counts and filtering details'), None)
    if summary:
        table = next((t for t in tables if parsed.within(t, summary['parent'])), None)
        if table is None:
            raise ValueError('Missing table in the retained contact filtering details')
        header, rows = table_cells(table)
        for cells in rows:
            row = cells[0]['parent']
            key = row['attrs'].get('data-contact-detail')
            if key not in CONTACT_RATIOS:
                continue
            if len(cells) != len(scopes) + 2:
                raise ValueError('Micro-C QC columns do not match the retained metrics')
            for i, cell in enumerate(cells[1:-1]):
                retain_notes(evidence_scopes[i], key, parsed.fragment(cell))
            updates.append((row, ''))

        updates.append((header, parsed.fragment(header) + contact_ratio_detail_rows(evidence_scopes)))
    else:
        end = section['end'] - len('</section>')
        updates.append((dict(start=end, end=end, closed=True), contact_filter_details_html(evidence_scopes)))
    return replace_ranges(text, updates)


def refresh_species_layout(root, sample, text):
    data = root / 'data/species_composition' / f'{sample}.json'
    if not data.is_file():
        return text
    parsed = Elements(text)
    sections = {n['attrs'].get('id'): n for n in parsed.elements if n['tag'] == 'section'}
    links = {n['attrs'].get('href'): n for n in parsed.elements
             if n['tag'] == 'a' and n['parent'] and n['parent']['tag'] == 'nav'}
    section = render_species(json.loads(data.read_text()))
    mixture = sections.get('sublibrary-composition')
    anchor = mixture or sections['sequencing']
    original = parsed.fragment(anchor)
    nav_anchor = links['#sequencing']
    changes = [(anchor, original + section if mixture else section + original),
               (nav_anchor, "<a href='#species-composition'>Species</a>" + parsed.fragment(nav_anchor))]
    for previous in (sections.get('species-composition'), links.get('#species-composition')):
        if previous:
            changes.append((previous, ''))
    return replace_ranges(text, changes)


def refresh_library_tables(text, metric):
    """Refresh row-per-library matrices without rebuilding unrelated metrics or custom ranges."""
    libraries = metric.get('sub_libraries', [])
    scopes = [dict(metric, scope_id='total', scope_name='Total library'), *libraries]
    parsed = Elements(text)
    scripts = [n for n in parsed.elements if n['tag'] == 'script' and 'data-libraries' in n['attrs']]
    script = table_label_script(libraries)
    changes = [(n, script if i == 0 else '') for i, n in enumerate(scripts)]
    names = {label: k for k in (*COLLISION_ROWS, *CONTACT_RATIOS)
             for label in (METRIC_META[k][0], MATRIX_LABELS.get(k, METRIC_META[k][0]))}

    def label(node):
        return html.unescape(re.sub(r'<[^>]*>', '', parsed.fragment(node))).rstrip('ⓘ').strip()

    for table in parsed.elements:
        if table['tag'] != 'table' or 'qc-matrix' not in table['attrs'].get('class', '').split():
            continue
        groups = {'thead': {}, 'tbody': {}, 'tfoot': {}}
        for cell in parsed.elements:
            if cell['tag'] not in ('th', 'td') or not parsed.within(cell, table):
                continue
            row = cell['parent']
            group = row['parent']
            if group['parent'] is table:
                groups[group['tag']].setdefault(row['start'], []).append(cell)
        headers, = groups['thead'].values()
        rows = list(groups['tbody'].values())
        # Clear contamination screens put the pooled count in the caption.
        has_total = bool(rows and rows[0] and 'matrix-total' in rows[0][0]['parent']['attrs'].get('class', '').split())
        row_scopes = scopes if has_total else libraries
        if (len(rows) != len(row_scopes) or any(len(row) != len(headers) for row in rows)
                or any(label(row[0]) != s.get('scope_name', s['scope_id']) for row, s in zip(rows, row_scopes))):
            raise ValueError('Library matrix does not match the retained metrics')
        for cells, scope in zip(rows[1:] if has_total else rows, libraries):
            row = cells[0]['parent']
            opening = text[row['start']:row['open_end']]
            color = scope_color(scope['scope_id'])
            updated = re.sub(r'--library-color:#[0-9a-fA-F]{6}', '--library-color:' + color, opening)
            if updated != opening:
                changes.append((dict(row, end=row['open_end']), updated))

        keys = [names.get(label(h)) for h in headers]
        for col, key in enumerate(keys):
            if not key:
                continue
            detail = key in CONTACT_RATIOS and 'metric-tip' not in parsed.fragment(headers[col])
            missing = [k for k in COLLISION_ROWS[1:] if k not in keys] if key == 'collision_oe' else []
            if not detail:
                headings = ''.join(f"<th scope='col'>{metric_heading(k, compact=True)}</th>" for k in [key, *missing])
                changes.append((headers[col], headings))
            for cells, scope in zip(rows, row_scopes):
                old = parsed.fragment(cells[col])
                value = old
                if detail:
                    n, d, ci = CONTACT_RATIOS[key]
                    complete = scope.get(n) is not None and scope.get(d) is not None
                    if ci and 'Wilson' in old:
                        complete &= all(scope.get(ci + suffix) is not None for suffix in ('_ci95_low', '_ci95_high'))
                    if complete and ('Low contact count' not in old or scope.get('contact_evidence_status')):
                        value = contact_ratio_detail_cell(scope, key)
                elif scope.get(key) is not None and '<details' not in old:
                    value = scope_metric_cell(scope, key, {}).replace(" tabindex='0'", "")
                extra = ''.join(scope_metric_cell(scope, k, {}) for k in missing).replace(" tabindex='0'", "")
                changes.append((cells[col], value + extra))
            for footer in groups['tfoot'].values():
                if missing or (key == 'cis_ratio' and not detail):
                    changes.append((footer[col], ''.join(metric_reference_cell(k, {}, scopes[0]) for k in [key, *missing])))
    result = replace_ranges(text, changes)
    if script and not scripts:
        result = result.replace('</body>', script + '</body>', 1)
    return result


def refresh_tables(root, sample, text):
    metric = json.loads((root/'data/metrics'/f'{sample}.json').read_text())
    text = refresh_library_tables(text, metric)
    text = refresh_collision_rows(root, sample, text)
    text = refresh_contact_ratios(root, sample, text)
    text = refresh_species_layout(root, sample, text)
    return refresh_presentation(text)


def refresh_page(root, sample):
    page = root/'samples'/f'{sample}.html'
    text = refresh_profile_layout(root, sample, page.read_text())
    page.write_text(refresh_custom_controls(refresh_tables(root, sample, text)))


def refresh_presentation(text):
    """Refresh owned resources without replacing independent component styles.

    Legacy reports have an unnamed base style. Export/print styles also mention
    hero and tooltip selectors, so content alone cannot identify ownership.
    Reinstall the export component to repair reports affected by older refreshes.
    """
    parsed = Elements(text)
    base = [node for node in parsed.elements if node['tag'] == 'style' and
            (node['attrs'].get('id') == 'report-base-style' or
             (not node['attrs'].get('id') and '.report-hero' in parsed.fragment(node)
              and '.metric-tip' in parsed.fragment(node)))]
    if not base:
        raise ValueError('Expected one base report style')
    # Older refreshes replaced the named export style with a second, unnamed
    # copy of the base CSS. Only collapse byte-identical duplicates, never
    # discard a different unowned component based on selector overlap.
    contents = [parsed.fragment(node).split('>', 1)[1].rsplit('</style>', 1)[0] for node in base]
    if len(set(contents)) != 1:
        raise ValueError('Ambiguous base report styles')
    replacements = [(base[0], '<style id="report-base-style">'+REPORT_CSS+'</style>')]
    replacements.extend((node, '') for node in base[1:])
    for node in parsed.elements:
        parent = node['parent']
        if (node['tag'] == 'span' and parent and 'hero-meta' in parent['attrs'].get('class', '').split()):
            content = parsed.fragment(node).split('>', 1)[1].rsplit('</span>', 1)[0]
            match = re.fullmatch(r'v[0-9]+\.[0-9]+\.[0-9]+(?: · r[0-9]+)?( · [^<>]+)', content)
            if match:
                replacements.append((node, '<span class="report-version" title="Report release and original analysis date">'
                                      + RELEASE_VERSION + match[1] + '</span>'))
        if node['tag'] == 'script' and "tip.id = 'metric-tooltip'" in parsed.fragment(node):
            replacements.append((node, REPORT_TOOLTIP_SCRIPT))
    return add_pdf_export(replace_ranges(text, replacements), refresh=True)



def remove_retired_cohort(root):
    page = root/'index.html'
    text = page.read_text(); parsed = Elements(text)
    nodes = [n for n in parsed.elements if n['attrs'].get('id') == 'rna-cohort']
    if nodes: page.write_text(replace_ranges(text, [(n, '') for n in nodes]))


def hashes(root):
    return {str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(root.rglob('*')) if p.is_file()}


def build_archive(root):
    target = root/'report.zip'
    if target.exists():
        with zipfile.ZipFile(target) as old:
            if any(not name.startswith('report/') for name in old.namelist()):
                raise ValueError('Unrecognized report ZIP layout')
    with zipfile.ZipFile(target, 'w', zipfile.ZIP_DEFLATED, compresslevel=3) as archive:
        for path in sorted(root.rglob('*')):
            if path.is_file() and path != target: archive.write(path, 'report/'+str(path.relative_to(root)))
    with zipfile.ZipFile(target) as archive:
        if archive.testzip(): raise ValueError('Report ZIP validation failed')


def refresh(root, apply=False, expected_manifest_sha256=None):
    original = Path(root)
    if original.is_symlink(): raise ValueError('Report root must not be a symlink')
    root = original.resolve()
    with (root.parent/('.'+root.name+'.refresh.lock')).open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        manifest = (root/'manifest.json').read_bytes()
        if expected_manifest_sha256 and hashlib.sha256(manifest).hexdigest() != expected_manifest_sha256:
            raise ValueError('Report manifest has changed')
        data = json.loads(manifest)
        samples = data.get('samples')
        if (data.get('schema_version') != 1 or not isinstance(samples, list) or not samples
                or any(not isinstance(s, str) or not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', s) for s in samples)):
            raise ValueError('Unrecognized report manifest')
        validate(root)
        sample_pages = {p.stem for p in (root/'samples').glob('*.html')}
        if len(set(samples)) != len(samples) or not set(samples) <= sample_pages:
            raise ValueError('Manifest samples must identify distinct retained report pages')
        before = hashes(root)
        with tempfile.TemporaryDirectory(prefix='.'+root.name+'.refresh-', dir=root.parent) as tmp:
            stage = Path(tmp)/'report'
            shutil.copytree(root, stage)
            for sample in samples: refresh_page(stage, sample)
            remove_retired_cohort(stage)
            audit = validate(stage)
            if {p.stem for p in (stage/'samples').glob('*.html')} != sample_pages:
                raise ValueError('Retained sample pages changed during refresh')
            # Updating presentation cannot modify scientific inputs or provenance.
            for name, digest in before.items():
                protected = name.startswith('data/') or (name != 'manifest.json' and Path(name).suffix in {'.tsv', '.csv', '.json', '.gz'})
                if protected and hashlib.sha256((stage/name).read_bytes()).hexdigest() != digest:
                    raise ValueError('Scientific record changed: '+name)
            data['report_version'] = RELEASE_VERSION
            data['validation'] = audit
            data['presentation_refresh'] = {'schema_version': 1, 'created_utc': datetime.datetime.now(datetime.timezone.utc).isoformat()}
            (stage/'manifest.json').write_text(json.dumps(data, indent=2)+'\n')
            if (root/'report.zip').is_file(): build_archive(stage)
            after = hashes(stage)
            changed = sorted(name for name in set(before)|set(after) if before.get(name) != after.get(name))
            # Preserve service-account ownership, including newly generated files.
            root_stat = root.stat()
            for target in [stage, *stage.rglob('*')]:
                source = root/target.relative_to(stage)
                stat = source.stat() if source.exists() else root_stat
                current = target.stat()
                if (current.st_uid, current.st_gid) != (stat.st_uid, stat.st_gid):
                    os.chown(target, stat.st_uid, stat.st_gid)
            if hashes(root) != before: raise ValueError('Report changed during refresh; retry when idle')
            result = dict(report=str(root), applied=apply, changed_files=changed, validation=audit)
            if apply:
                backup = root.parent/('.'+root.name+'.backup-'+uuid.uuid4().hex)
                root.rename(backup)
                try: stage.rename(root)
                except BaseException:
                    backup.rename(root)
                    raise
                result['backup'] = str(backup)
            return result


def rollback(root, backup):
    original, saved = Path(root), Path(backup)
    if original.is_symlink() or saved.is_symlink(): raise ValueError('Symlink report roots are not supported')
    root, backup = original.resolve(), saved.resolve()
    if backup.parent != root.parent or not re.fullmatch(re.escape('.'+root.name+'.backup-')+r'[0-9a-f]{32}', backup.name):
        raise ValueError('Backup does not belong to this report')
    validate(backup)
    with (root.parent/('.'+root.name+'.refresh.lock')).open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        displaced = root.parent/('.'+root.name+'.backup-'+uuid.uuid4().hex)
        root.rename(displaced)
        try: backup.rename(root)
        except BaseException:
            displaced.rename(root)
            raise
    return dict(report=str(root), restored=True, backup=str(displaced))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', type=Path, help='External JSON inventory: schema_version=1, reports=[{root: ...}]')
    parser.add_argument('--apply', action='store_true', help='Publish after validation; default is dry run')
    parser.add_argument('--rollback', nargs=2, metavar=('REPORT', 'BACKUP'))
    args = parser.parse_args()
    if args.rollback:
        if args.manifest or args.apply: parser.error('--rollback is a separate operation')
        print(json.dumps(rollback(*args.rollback), indent=2)); return
    if not args.manifest: parser.error('--manifest is required')
    config = json.loads(args.manifest.read_text())
    if config.get('schema_version') != 1 or not isinstance(config.get('reports'), list) or not config['reports']:
        raise ValueError('Invalid refresh inventory')
    for entry in config['reports']:
        print(json.dumps(refresh(entry['root'], args.apply, entry.get('manifest_sha256')), indent=2))


if __name__ == '__main__': main()
