"""How a report says what the library was recognised as, and on what evidence."""
import html

from sc_calls import MIN_LISTED, MIN_PARENTS, MIN_SHARE, VERDICTS
from sc_detect import TYPES

CSS = """
.sc-recognised {display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:.5rem;margin:0 0 .75rem}
.sc-recognised>div {padding:.65rem .9rem;background:var(--wash);border-radius:5px;min-width:0}
.sc-recognised>div.wide {grid-column:1/-1}
.sc-recognised dt {color:var(--muted);font-size:.8rem}
.sc-recognised dd {margin:.1rem 0 0;color:var(--ink);font-weight:600;overflow-wrap:anywhere}
.sc-recognised .wide dd {font-weight:400}
.sc-table :is(th,td).sc-text {text-align:left}
.sc-table tr.sc-called :is(th,td) {font-weight:600}
@media (max-width:680px) {.sc-recognised {grid-template-columns:1fr} .sc-evidence .sc-desk {display:none}}
@media print {.sc-recognised>div {break-inside:avoid}}
"""
NOT_RECOGNISED = 'Single cell or spatial · not recognised'
SECTIONS = {'scatac': 'chromatin', 'spatial': 'RNA'}
REASONS = {('scatac', 'reads'): ', because its units carry tagmentation adapters or a barcode between P5 and Read 1, '
                                'and no poly(T) or template-switch anchor',
           ('spatial', 'reads'): '',
           ('scatac', 'references'): ', because only Bowtie 2 reference files were given',
           ('spatial', 'references'): ', because only STAR reference files were given'}
ENDS = {'read1': 'Read 1', 'read2': 'the Read 2 end'}


def unrecognised(summary):
    call = summary.get('recognition')
    return bool(call) and call['status'] == 'unrecognised' and call['requested'] == 'auto'


def hero(summary, label):
    """The line under the sample name: the recognised type, or that there is none."""
    return NOT_RECOGNISED if unrecognised(summary) else label


def join(values):
    values = list(dict.fromkeys(values))
    return ' + '.join(values)


def percent(n, d):
    return f'{100 * n / d:.1f}%' if d else '—'


def observed_text(seen):
    """What the reads show with no barcode list, in sentences."""
    lines = []
    for end, name in ENDS.items():
        data = seen[end]
        anchor = data['anchor']
        if data['barcode_bases']:
            text = (f'The first {data["barcode_bases"]} bases of {name} repeat between reads like a barcode '
                    f'(about {data["effective_barcodes"]:,} barcodes in effect)')
            if data['umi_bases']:
                text += f', the next {data["umi_bases"]} do not, like a UMI'
            if anchor:
                text += f', and {anchor["kind"]} follows in {anchor["share"]:.0%} of units'
            text += '.'
            if data['layout']:
                text += f' Written as a layout: <code>{html.escape(data["layout"])}</code>.'
            lines.append(text)
        elif anchor:
            lines.append(f'{anchor["kind"].capitalize()} starts {anchor["position"]} bases into {name} in '
                         f'{anchor["share"]:.0%} of units. The bases before it do not start with a repeated barcode.')
    i5 = seen['i5']
    if i5['barcode_bases']:
        text = (f'{i5["share"]:.0%} of tagmentation units have {i5["bases"]} bases between P5 and Read 1. '
                f'{i5["barcode_bases"]} of them differ between reads and repeat like a cell barcode '
                f'(about {i5["effective_barcodes"]:,} barcodes in effect).')
        if i5['layout']:
            text += f' Written as a layout: <code>{html.escape(i5["layout"])}</code>.'
        lines.append(text)
    return lines or ['No repeated barcode starts Read 1, the Read 2 end or the position between P5 and Read 1. '
                     'A barcode that follows a UMI is not found this way.']


def evidence_table(call):
    """Layouts with any evidence, as a table. The rest are named in one sentence."""
    called = set(call['kits']) | {key for other in call['also'] for key in other['kits']}
    floor = MIN_SHARE * call['reads_with_units']
    rows = sorted(call['candidates'], key=lambda c: (c['key'] not in called, -c['parents'], -(c['layout_units'] or 0)))
    shown = [c for c in rows if c['key'] in called or c['supported_units'] or (c['layout_units'] or 0) >= floor]
    body = []
    for c in shown:
        layout = '—' if c['layout_units'] is None else f'{c["layout_units"]:,}'
        mark = ' class="sc-called"' if c['key'] in called else ''
        body.append(f'<tr{mark}>'
                    f'<th scope="row">{html.escape(c["platform"] + " · " + c["kit"])}</th>'
                    f'<td class="sc-text sc-desk">{TYPES[c["type"]]}</td><td>{layout}</td><td>{c["supported_units"]:,}</td>'
                    f'<td class="sc-desk">{c["parents"]:,}</td><td class="sc-text">{VERDICTS[c["verdict"]]}</td></tr>')
    # A phone shows four columns: the library type and the read count are left to wider screens.
    head = ''.join(f'<th scope="col" class="{style}">{name}</th>' for name, style in (
        ('Platform and kit', ''), ('Library type', 'sc-text sc-desk'), ('Units with the layout', ''),
        ('With a listed barcode', ''), ('Reads', 'sc-desk'), ('Result', 'sc-text')))
    table = ''
    if shown:
        table = ('<div class="sc-wrap"><table class="sc-table sc-evidence"><thead><tr>' + head + '</tr></thead><tbody>'
                 + ''.join(body) + '</tbody></table></div>')
    rest = [c for c in rows if c not in shown]
    if rest:
        names = '; '.join(html.escape(c['platform'] + ' ' + c['kit']) for c in rest)
        table += (f'<p>{"Nothing was found" if shown else "Nothing was found for any layout"}'
                  f'{" for the other " + str(len(rest)) + " layouts" if shown else ""}: {names}.</p>')
    return table


def block(summary, *, compact=False):
    """The recognition result that opens a report's barcode-layout section. Empty when the type was not probed."""
    call = summary.get('recognition')
    if not call:
        return ''
    kits = {c['key']: c for c in call['candidates']}
    tested = call['reads_with_units']
    facts, notes = [], []
    if call['kits']:
        found = [kits[key] for key in call['kits']]
        reads = call.get('supporting_reads', sum(c['own_parents'] for c in found))
        facts = [('Detected type' if call['analysed_as'] != call['type'] else 'Library type', TYPES[call['type']], ''), ('Platform', join(c['platform'] for c in found), ''),
                 ('Kit', join(c['kit'] for c in found), ''), ('Barcoding', join(c['barcoding'] for c in found), 'wide')]
        notes.append(f'Recognised from the first {call["probed_reads"]:,} reads: {reads:,} of the {tested:,} reads with '
                     f'a library unit ({percent(reads, tested)}) carry this layout with a listed barcode.')
    else:
        facts = [('Library type', 'Not recognised', '')]
        notes.append(f'None of the {len(kits)} layouts tested fits the first {call["probed_reads"]:,} reads.')
        notes.extend(observed_text(call['observed']))
        if call['requested'] == 'auto':
            notes.append(f'It is shown with the {SECTIONS[call["frame"]]} sections'
                         f'{REASONS[call["frame"], call.get("frame_reason", "reads")]}.')
    for other in call['also']:
        names = join(kits[key]['platform'] + ' ' + kits[key]['kit'] for key in other['kits'])
        notes.append(f'<strong>This file also holds {TYPES[other["type"]]} reads</strong> ({html.escape(names)}; '
                     f'{other["reads"]:,} reads, {percent(other["reads"], tested)} of those tested).')
    if call['also']:
        selected = call['analysed_as']
        detected = [call['type'], *(other['type'] for other in call['also'])]
        if selected in detected:
            notes.append(f'This report analyses the {TYPES[selected]} part.')
        for kind in detected:
            if kind != selected:
                notes.append(f'Run the {TYPES[kind]} analysis with <code>--type {kind}</code>.')
    if call['requested'] != 'auto' and call['requested'] != call['type']:
        notes.append(f'The library type was set to {TYPES[call["requested"]]} with <code>--type</code>; '
                     'the reads did not decide it.')
    lead, rest = notes[:1 + (0 if call['kits'] else 2)], notes[1 + (0 if call['kits'] else 2):]
    notes = [' '.join(lead)] + rest
    support = ''
    if compact and call['kits']:
        # Keep the sampling denominator separate from whole-library barcode recovery.
        facts = facts[:3]
        recognition_note, *notes = notes
        support = (f'<div class="atac-support"><strong>Layout support</strong>'
                   f'<span>{reads:,} of {tested:,} sampled reads with library units</span>'
                   f'<b>{percent(reads, tested)}</b></div>')
    grid = ''.join(f'<div class="{wide}"><dt>{label}</dt><dd>{html.escape(value)}</dd></div>'
                   for label, value, wide in facts)
    detail = (f'<p>Every layout below was tested on the same reads. A kit is recognised when at least {MIN_PARENTS} '
              f'reads and {MIN_SHARE:.0%} of the reads carry its whole layout with a listed barcode. Barcode lists '
              'can overlap. The support for a library type counts each parent read once. A list must contain '
              f'at least {MIN_LISTED:.0%} of the units with its layout. The control is the same barcode test where no '
              'barcode belongs: listed barcodes must be three times as common in the right place.</p>'
              + evidence_table(call))
    if call['kits']:
        if compact:
            detail = ('<p>' + html.escape(join(c['barcoding'] for c in found)) + '</p><p>'
                      + recognition_note + '</p>' + detail)
        detail += '<p><strong>Without a barcode list.</strong> ' + ' '.join(observed_text(call['observed'])) + '</p>'
    return ('<dl class="sc-recognised">' + grid + '</dl>' + support + ''.join(f'<p>{note}</p>' for note in notes)
            + '<details><summary>How the library type was recognised</summary>' + detail + '</details>')
