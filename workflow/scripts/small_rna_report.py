"""Small RNA composition, a breakdown of the RNA family distribution.

``render`` draws one block for the whole sample: the composition of every library side by
side, the length distribution, and folded tables. ``scope_details`` draws the folded detail
of one library, which the RNA report places inside that library's own card.
"""
import math
from html import escape
from pathlib import Path

from report_palette import bar_ink
from rna_report import table
from small_rna import PLACEMENT, PLACEMENT_LABELS

# One colour per class, in stacking order. Neighbouring classes stay apart under red-green colour-vision
# deficiency; the two miRNA classes share a hue. Units without a class use the slate of the "no confident match" reasons.
MATURE_CLASSES = ('miRNA', 'miRNA-like')
GROUPS = (
    ('Mature miRNA', '#1b64be', MATURE_CLASSES),
    ('miRNA locus only', '#84b9f3', ('miRNA locus',)),
    ('piRNA candidate', '#f47230', ('piRNA candidate', 'piRNA locus')),
    ('siRNA-like (repeat)', '#00b894', ('siRNA-like',)),
    ('Other repeat', '#f2a600', ('other repeat',)),
    ('Structural RNA', '#ee7fac', ('rRNA', 'mt-rRNA', 'tRNA', 'snRNA', 'snoRNA', 'other ncRNA')),
    ('mRNA / lncRNA / gene', '#6a4ce2', ('protein-coding exon', 'mt-mRNA', 'protein-coding intron', 'lncRNA', 'other gene')),
    ('Intergenic', '#728191', ('intergenic',)),
    ('Unplaced', '#a0afc0', ('unplaced',)),
)
CSS = Path(__file__).with_name('small_rna.css').read_text()


def nice_ticks(peak):
    """Round axis ticks that reach at least the peak: 812 -> 0, 500, 1,000."""
    if peak <= 4:
        return list(range(max(peak, 1) + 1))
    raw = peak / 3
    scale = 10 ** math.floor(math.log10(raw))
    step = next(int(m * scale) for m in (1, 2, 5, 10) if m * scale >= raw)
    return list(range(0, step * math.ceil(peak / step) + 1, step))


def rate(n, d):
    return f'{n/d:.1%}' if d else '—'


def group_counts(counts):
    return [sum(counts.get(k, 0) for k in keys) for _, _, keys in GROUPS]


def histogram(title, bins, start, xlabel):
    """Stacked counts on a common linear axis, with no external chart dependency."""
    ticks = nice_ticks(max(sum(values) for values in bins))
    peak = ticks[-1]
    step = 500 / len(bins)
    svg = [f'<svg viewBox="0 0 570 252" role="img" aria-label="{escape(title)}">',
           f'<title>{escape(title)}</title>']
    for tick in ticks:
        y = 203 - 178 * tick / peak
        svg.append(f'<path d="M50 {y}h500" stroke="#dce4ee"/><text x="44" y="{y+4}" text-anchor="end">{tick:,}</text>')
    for i, values in enumerate(bins):
        x, base = 50 + (i + .5) * step, 203
        for j, n in enumerate(values):
            if not n:
                continue
            h = n * 178 / peak
            base -= h
            svg.append(f'<rect x="{x-step*.39:.2f}" y="{base:.2f}" width="{step*.78:.2f}" height="{h:.2f}" fill="{GROUPS[j][1]}">'
                       f'<title>{i+start} nt · {GROUPS[j][0]} · {n:,}</title></rect>')
        svg.append(f'<text x="{x}" y="220" text-anchor="middle">{i+start}</text>')
    svg.append(f'<text x="300" y="245" text-anchor="middle">{xlabel}</text></svg>')
    return ''.join(svg)


def legend(present):
    return '<div class="sr-key">' + ''.join(f'<span><i style="background:{color}"></i>{label}</span>'
                                            for (label, color, _), shown in zip(GROUPS, present) if shown) + '</div>'


def length_panel(data, scopes=None, labels=None):
    """Keep the total visible without scripting and print the selected distribution."""
    entries = [('Total', data)]
    if scopes:
        entries.extend((labels.get(k) or k, v) for k, v in scopes.items()
                       if k not in ('total', 'unassigned') and v['screened'])
    picker = ''
    if len(entries) > 1:
        options = ''.join(f'<option>{escape(name)}</option>' for name, _ in entries)
        picker = f'<span class="sr-picker"><select aria-label="Library for insert length by class">{options}</select></span>'
    parts = [f'<article class="sr-length"><div class="sr-length-head"><h4>Insert length by class</h4>{picker}</div>']
    for i, (name, record) in enumerate(entries):
        lengths = {int(k): v for k, v in record['lengths'].items()}
        bins = [group_counts(lengths.get(n, {})) for n in range(18, 36)]
        caption = f'{escape(name)} · ' if picker else ''
        parts.append(f'<div class="sr-length-plot"{" hidden" if i else ""}>'
                     f'<p>{caption}{record["screened"]:,} screened units · 18–35 nt</p>'
                     + histogram('Small RNA length distribution', bins, 18, 'Insert length (nt)')
                     + legend(group_counts(record['counts'])) + '</div>')
    if picker:
        parts.append("""<script>(() => {
          const card = document.currentScript.parentElement;
          const select = card.querySelector('select');
          const plots = card.querySelectorAll('.sr-length-plot');
          const show = () => plots.forEach((plot, i) => { plot.hidden = i !== select.selectedIndex; });
          select.addEventListener('change', show);
          show();
        })();</script>""")
    return ''.join(parts) + '</article>'


def strand_panel(scopes, labels):
    assigned = [key for key, record in scopes.items() if key != 'total' and 'te_strands' in record]
    if not assigned:
        return ''
    rows = []
    for key in assigned + (['total'] if len(assigned) > 1 else []):
        data = scopes[key]
        row = ['Assigned total' if key == 'total' else labels.get(key) or key]
        for strand in ('sense', 'antisense'):
            stats = data['te_strands'][strand]
            n = stats['units']
            row.extend((f'{n:,}', rate(stats['first_u'], n), rate(stats['tenth_a'], n)))
        rows.append((*row, f'{data["pairs_10nt"]:,}'))
    headers = ('Library', 'Sense', '1U', '10A', 'Antisense', '1U', '10A', '10 nt pairs')
    return ('<article class="sr-wide sr-strands"><h4>TE-derived piRNA candidates</h4>'
            '<p>1U and 10A are calculated separately for each strand. Pairs count distinct sequences '
            'with a 10 nt 5′ overlap on opposite strands of the same TE copy within one library.</p>'
            + table(headers, rows) + '</article>')


def size_label(lengths, key):
    values = lengths.get(key)
    if not values:
        return 'off'
    if not lengths.get('discrete') or len(values) == values[-1] - values[0] + 1:
        return f'{values[0]}–{values[-1]} nt' if values[0] != values[-1] else f'{values[0]} nt'
    return ', '.join(map(str, values)) + ' nt'


def peak_length(data):
    """The most common insert length among screened units, or None."""
    totals = {int(k): sum(v.values()) for k, v in data['lengths'].items()}
    return max(totals, key=lambda k: (totals[k], -k)) if totals else None


def composition_panel(scopes, labels, colors):
    """One stacked bar per library on a shared 0-100% axis, so libraries can be compared at a glance."""
    order = [k for k in scopes if k not in ('total', 'unassigned')]
    order += [k for k in ('unassigned', 'total') if k in scopes and (k == 'total' or scopes[k]['screened'])]
    present = [any(group_counts(scopes[k]['counts'])[i] for k in order) for i in range(len(GROUPS))]
    rows = []
    for key in order:
        data = scopes[key]
        screened = data['screened']
        name = 'Total' if key == 'total' else 'Unassigned' if key == 'unassigned' else labels.get(key) or key
        chip = f'<i style="background:{colors[key]}"></i>' if key in (colors or {}) else '<i class="sr-nochip"></i>'
        segments = ''.join(
            f'<span style="width:{100 * n / screened:.4f}%;background:{color};color:{bar_ink(color)}" title="{escape(name)} · {label}: {n:,} ({rate(n, screened)})"><b>{rate(n, screened)}</b></span>'
            for (label, color, _), n in zip(GROUPS, group_counts(data['counts'])) if n and screened)
        peak = peak_length(data)
        rows.append(f'<div class="sr-bar-row{" sr-total" if key == "total" else ""}"><span class="sr-bar-name">{chip}{escape(name)}</span>'
                    f'<div class="sr-bar-track" role="img" aria-label="{escape(name)} class composition">{segments}</div>'
                    f'<span class="sr-bar-n">{screened:,}</span><span class="sr-bar-n">{"—" if peak is None else f"{peak} nt"}</span></div>')
    header = ('<div class="sr-bar-row sr-bar-head"><span>Library</span><span>Share of screened units</span>'
              '<span>Screened</span><span>Peak length</span></div>')
    return ('<article class="sr-wide"><h4>Class composition by library</h4>'
            '<p>Each screened 18–35 nt unit counts once.</p>'
            + '<div class="sr-bars">' + header + ''.join(rows) + '</div>' + legend(present) + '</article>')


def ranking(data, mirna, pirna=True):
    values = data['mirnas' if mirna else 'elements']
    title = 'Mature miRNA and variants' if mirna else 'Repeat families · ' + ('piRNA candidates' if pirna else 'siRNA-like')
    rows = []
    for name, n in list(values.items())[:8]:
        bar = 100 * n / max(values.values())
        exact = data['mirna_exact'].get(name, 0)
        detail = f'<td>{exact:,}</td><td>{n-exact:,}</td>' if mirna else ''
        rows.append(f'<tr><th scope="row">{escape(name)}</th>{detail}<td>{n:,}'
                    f'<div class="sr-track{" sr-mir" if mirna else ""}"><i style="width:{bar:.2f}%"></i></div></td></tr>')
    headings = '<th>Exact</th><th>Variant</th>' if mirna else ''
    note = 'Tied names share one count.' if mirna else 'Units whose best loci share one repeat name.'
    content = (f'<table><thead><tr><th>Top hits</th>{headings}<th>Units</th></tr></thead>'
               f'<tbody>{"".join(rows)}</tbody></table>') if rows else '<p>No matching units</p>'
    return f'<article><h4>{title}</h4><p>{note}</p>{content}</article>'


def comparisons(scopes, labels, pirna=True):
    rows = []
    for key, data in scopes.items():
        c = data['counts']
        pi = data['pirna']
        mir = sum(c.get(k, 0) for k in MATURE_CLASSES)
        orient = data.get('repeat_orientation', {})
        label = 'Total' if key == 'total' else 'Unassigned' if key == 'unassigned' else labels.get(key) or key
        row = [label, f'{data["screened"]:,}', f'{mir:,} ({rate(mir, data["screened"])})']
        if pirna:
            row += [f'{pi:,} ({rate(pi, data["screened"])})', rate(data['first_u'], pi), rate(data['tenth_a'], pi)]
        else:
            si = c.get('siRNA-like', 0)
            row.append(f'{si:,} ({rate(si, data["screened"])})')
        rows.append((*row, rate(orient.get('antisense', 0), sum(orient.values()))))
    middle = ('piRNA candidates', '1U', '10A') if pirna else ('siRNA-like (repeat)',)
    return '<div class="sr-compare">' + table(('Library', 'Screened', 'Mature miRNA', *middle, 'Antisense to repeat'), rows) + '</div>'


def placement_table(data):
    screened = data['screened']
    rows = [(PLACEMENT_LABELS[key], f'{data["placement"].get(key, 0):,}', rate(data['placement'].get(key, 0), screened))
            for key in PLACEMENT if key != 'not_screened' and data['placement'].get(key)]
    unexplained = data.get('unexplained', {})
    detail = (' Units without a class: ' + ' · '.join(
        f'{PLACEMENT_LABELS[k].lower()} {n:,}' for k, n in sorted(unexplained.items(), key=lambda kv: -kv[1])) + '.') if unexplained else ''
    return (table(('Placement', 'Units', 'Share of screened'), rows)
            + f'<p class="note">Each screened unit counts once. Intergenic units are placed but lack an annotation.{escape(detail)}</p>')


def scope_details(data, scope, label=None):
    """Folded small RNA detail of one library, for that library's card. Empty when nothing was screened."""
    record = (data.get('scopes') or {}).get(scope)
    if not record or not record.get('screened') or 'placement_policy' not in data:
        return ''
    pirna = data.get('pirna_pathway', True)
    title = 'Small RNA classes' + (f' · {escape(label)}' if label else '')
    return (f'<details class="small-rna sr-scope"><summary>{title}<small>{record["screened"]:,} screened units of 18–35 nt</small></summary>'
            '<div class="sr-grid">' + length_panel(record) + ranking(record, True) + ranking(record, False, pirna) + '</div>'
            '<h4>Genome placement</h4>' + placement_table(record) + '</details>')


def methods(data, prefix):
    pirna = data.get('pirna_pathway', True)
    lengths = data['lengths']
    mapper = 'STARlong' if data.get('placement_policy', {}).get('mapper') == 'starlong' else 'Bowtie 2'
    total = data['scopes']['total']
    def span(key):
        return size_label(lengths, key)
    repeats = f'Repeat matches of {span("siRNA_like")} are siRNA-like.' if lengths['siRNA_like'] else ''
    if pirna:
        repeats += f' Those of {span("piRNA_candidate")} are piRNA candidates.'
    return ''.join([
        table(('Class', 'Units', 'Share of screened'), [(k, f'{n:,}', rate(n, total['screened'])) for k, n in
                                                         sorted(total['counts'].items(), key=lambda kv: -kv[1])]),
        f'<p>Each {span("window")} insert counts once. '
        + ('We check miRBase for mature miRNAs and close variants first. Then we match the remaining inserts '
           if data.get('mature_sequences') else 'We match inserts ')
        + f'to {escape(data["assembly"])} with {mapper}. '
        + (repeats if data['resources'].get('repeatmasker_sha256') else '') + '</p>',
        f'<p><a href="{escape(prefix)}/small_rna_counts.tsv">Library counts &amp; RPM</a> · '
        f'<a href="{escape(prefix)}/small_rna.tsv.gz">Insert classes</a></p>'])


def fold(title, body, hint=''):
    return f'<details class="sr-detail"><summary>{title}{f"<small>{hint}</small>" if hint else ""}</summary>{body}</details>'


def render(data, labels, prefix, colors=None, expanded=True):
    """Show the sample-wide composition with nested details collapsed."""
    opening = f'<style>{CSS}</style><details class="small-rna rna-subsection" id="small-rna"{" open" if expanded else ""}>'
    if data.get('status') == 'unavailable':
        return (opening + '<summary>Small RNA composition<small>not available</small></summary><p>'
                + escape(data.get('reason', 'Small RNA QC did not run.')) + '</p></details>')
    if 'placement_policy' not in data:
        return ''  # summary from the dm6-only prototype; its report keeps its own section
    pirna = data.get('pirna_pathway', True)
    scopes = data['scopes']
    total = scopes['total']
    counts = total['counts']
    pi = total['pirna']
    mir = sum(counts.get(k, 0) for k in MATURE_CLASSES)
    stats = [('Screened · 18–35 nt', rate(total['screened'], total['units']), f'{total["screened"]:,} / {total["units"]:,} units'),
             ('Mature miRNA (exact + variant)', rate(mir, total['screened']), f'{mir:,} / {total["screened"]:,}')]
    if pirna:
        stats.append(('piRNA candidates', rate(pi, total['screened']), f'{pi:,} / {total["screened"]:,}'))
        stats.append(('1U bias · piRNA', rate(total['first_u'], pi),
                      f'{total["first_u"]:,} / {pi:,} start with U' if pi else 'No piRNA candidates'))
    elif data['lengths'].get('siRNA_like'):
        si = counts.get('siRNA-like', 0)
        stats.append(('siRNA-like (repeat)', rate(si, total['screened']), f'{si:,} / {total["screened"]:,}'))
    cards = ''.join(f'<div><span>{label}</span><strong>{value}</strong> {detail}</div>' for label, value, detail in stats)
    missing = data.get('missing_resources') or []
    warning = (f'<p class="note"><strong>Missing resources:</strong> {escape(", ".join(missing))}. '
               'The matching classes cannot be assigned, so these units fall into other classes.</p>') if missing else ''
    warning += ''.join(f'<p class="note"><strong>Check resources:</strong> {escape(text)}</p>' for text in data.get('warnings', ()))
    sizes = data['lengths']
    summary = (f'<summary>Small RNA composition<small>{total["screened"]:,} of {total["units"]:,} recovered units screened at 18–35 nt '
               f'({rate(total["screened"], total["units"])})</small>'
               f'<span class="sr-limits"><span>piRNA <b>{size_label(sizes, "piRNA_candidate")}</b></span>'
               f'<span>siRNA <b>{size_label(sizes, "siRNA_like")}</b></span></span></summary>')
    compare_note = ('1U and 10A use piRNA candidates and units in annotated piRNA genes. Antisense uses candidates on repeats. '
                    if pirna else
                    'This organism has no piRNA pathway, so repeat-derived units are siRNA-like. Antisense uses siRNA-like units on repeats. ')
    if not pirna and not data['lengths'].get('siRNA_like'):
        compare_note = 'Both small RNA size filters are off. '
    compare_note += ('Mature miRNA counts exact and variant matches to mature sequences; the family distribution above also '
                     'counts other units inside miRNA genes.')
    parts = [opening, summary, f'<div class="sr-cards">{cards}</div>', warning,
             '<div class="sr-grid">', composition_panel(scopes, labels, colors), length_panel(total, scopes, labels),
             strand_panel(scopes, labels), '</div>',
             ]
    parts += ['<details class="sr-more"><summary>Small RNA details</summary>',
             fold('Library comparison', comparisons({k: v for k, v in scopes.items() if k != 'unassigned'}, labels, pirna)
                  + f'<p class="note">{compare_note}</p>', 'miRNA, repeat-derived classes and strand'),
             fold('Top miRNAs and repeat families', '<div class="sr-grid">' + ranking(total, True) + ranking(total, False, pirna) + '</div>',
                  'whole sample'),
             fold('Genome placement', placement_table(total), 'where screened units match the genome')]
    unassigned = scopes.get('unassigned')
    if unassigned and unassigned.get('screened'):
        parts.append(fold('Unassigned units', comparisons({'unassigned': unassigned}, labels, pirna)
                          + '<div class="sr-grid">' + length_panel(unassigned) + ranking(unassigned, True)
                          + ranking(unassigned, False, pirna) + '</div>' + placement_table(unassigned),
                          f'{unassigned["screened"]:,} screened units without a library'))
    parts.append(fold('Class counts and downloads', methods(data, prefix)))
    return ''.join(parts) + '</details></details>'
