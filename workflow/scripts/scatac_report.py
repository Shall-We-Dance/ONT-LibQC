"""Offline aggregate report for shallow single-cell ATAC libraries."""
import html
import io

import sc_detect_report
import sc_layouts
import sc_opening
from scrna_chemistry import scope_label
from scrna_chemistry_report import CSS as CHEMISTRY_CSS, _diagram
from scrna_report import CSS, image_uri, percent, table

BLUE, GRAY = '#2374b9', '#8ba0b5'
ATAC_CSS = '''
.sc-report .atac-summary {font-variant-numeric:tabular-nums;min-width:0}
.sc-report .atac-support,.sc-report .atac-heading,.sc-report .atac-share {
  display:flex;align-items:center;flex-wrap:wrap;gap:4px 12px;font-size:.9rem}
.sc-report .atac-heading {justify-content:space-between;margin:14px 0 10px}
.sc-report .atac-heading span,.sc-report .atac-support span,.sc-report .atac-note {
  color:var(--muted);font-size:.85rem}
.sc-report .atac-support b,.sc-report .atac-heading b {color:#2066a3;font-size:1rem}
.sc-report .atac-support b {margin-left:auto}
.sc-report .atac-locus {display:flex;align-items:center;gap:3px;margin:0 0 14px}
.sc-report .atac-locus span {background:#eaf1f8;color:#415770;padding:9px 12px;text-align:center;
  font-size:.85rem;border-radius:5px;font-weight:600}
.sc-report .atac-locus .atac-bc {flex:2;background:#dcecff;color:#1a5c9c}
.sc-report .atac-locus .atac-linker {flex:1;background:#def2f0;color:#16665f}
.sc-report .atac-locus small {display:inline-block;font-size:.8rem;font-weight:400}
.sc-report .atac-track {display:flex;overflow:hidden;border-radius:5px;background:#e5edf5;height:18px}
.sc-report .atac-key {display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:12px;margin:12px 0 16px}
.sc-report .atac-key div {font-size:.84rem;color:var(--muted);line-height:1.5}
.sc-report .atac-key i {display:inline-block;width:9px;height:9px;border-radius:2px;margin-right:6px}
.sc-report .atac-key strong {color:var(--ink);font-size:1rem;margin-right:6px}
.sc-report .atac-share {display:grid;grid-template-columns:5rem 1fr 4rem;margin:12px 0}
.sc-report .atac-share b {text-align:right}
.sc-report .atac-share .atac-track {height:10px}
.sc-report .atac-summary .sc-stat {padding:12px 14px}
.sc-report .atac-summary .sc-stat strong {font-size:1.4rem}
.sc-report .atac-summary .sc-stat small {font-size:.86rem;color:var(--muted);font-weight:500}
.sc-report .atac-summary .sc-table th,.sc-report .atac-summary .sc-table td {padding:8px 12px}
.sc-report .atac-summary .atac-note {margin:12px 0 0}
@media screen and (max-width:680px) {
  .sc-report .atac-key {grid-template-columns:repeat(2,minmax(0,1fr))}
  .sc-report .atac-locus span {font-size:.78rem;padding:7px 4px}
  .sc-report .atac-support span {order:3;width:100%}
  .sc-report .atac-summary .sc-stat {padding:10px}
  .sc-report .atac-summary .sc-stat strong {font-size:1.15rem}
  .sc-report .atac-summary .sc-stat small {display:block}
}
@media print {
  .sc-report .atac-key,.sc-report .atac-locus,.sc-report .atac-track {print-color-adjust:exact}
  .sc-report .atac-summary {break-inside:avoid}
  .sc-report .atac-summary .sc-stat {padding:5pt}
  .sc-report .atac-summary .sc-table :is(td,th) {padding:3pt;font-size:8pt}
}
'''
STATUS = {'unresolved': 'No supported cell-barcode layout was found at the i5 position.',
          'insufficient_evidence': 'Too few tagmentation units were found to test for a cell-barcode layout.',
          'mixed_or_ambiguous': 'More than one cell-barcode layout is supported, so none was used.'}
SIZE_LABELS = (('nucleosome_free', 'Nucleosome-free (under 147 bp)'), ('mononucleosome', 'One nucleosome (147–293 bp)'),
               ('longer', 'Two or more nucleosomes (294 bp and over)'))


def number(value, digits=0):
    if value is None:
        return '—'
    if digits == 0 and value >= 1000:
        # Estimates carry three significant figures, not seven.
        scale = 10 ** max(0, len(str(int(value))) - 3)
        return f'{round(value / scale) * scale:,.0f}'
    return f'{value:,.{digits}f}'


def figure(draw, size=(5.4, 3.0)):
    from matplotlib.backends.backend_svg import FigureCanvasSVG
    from matplotlib.figure import Figure
    fig = Figure(figsize=size, layout='constrained')
    ax = fig.subplots()
    draw(ax)
    ax.spines[['right', 'top']].set_visible(False)
    ax.spines[['left', 'bottom']].set_color('#c6d4e2')
    ax.tick_params(which='both', labelsize=10, colors='#50657b', length=0, pad=5)
    for axis in (ax.xaxis, ax.yaxis):
        axis.label.set_color('#394f67')
        axis.label.set_size(10)
    ax.set_axisbelow(True)
    buf = io.BytesIO()
    FigureCanvasSVG(fig).print_svg(buf, metadata={'Date': None})
    return buf.getvalue()


def size_figure(sizes):
    counts = sizes['histogram_10bp']
    total = sizes['fragments']

    def draw(ax):
        ax.bar([10 * i + 5 for i in range(len(counts))], [100 * n / total for n in counts], width=8.4, color=BLUE)
        for edge in (147, 294):
            ax.axvline(edge, color=GRAY, linewidth=1, linestyle=(0, (3, 3)))
        ax.set(xlabel='Fragment length (bp)', ylabel='% of fragments', xlim=(0, 1015), ylim=(0, None))
        ax.set_xticks([0, 200, 400, 600, 800, 1005], ['0', '200', '400', '600', '800', '≥1,000'])
        ax.grid(axis='y', alpha=.17)
    return figure(draw)


def tss_figure(tss):
    profile = tss['profile']

    def draw(ax):
        x = [20 * i - 2000 for i in range(len(profile))]
        ax.axvspan(-50, 50, color='#e1edfb', linewidth=0)
        ax.fill_between(x, profile, color=BLUE, alpha=.10)
        ax.plot(x, profile, color=BLUE, linewidth=1.8)
        ax.axhline(1, color=GRAY, linewidth=1, linestyle=(0, (4, 3)))
        ax.set(xlabel='Distance from TSS (bp)', ylabel='Relative cut density',
               xlim=(-2000, 2000), ylim=(0, 1.12 * max(1, max(profile))))
        ax.set_xticks([-2000, -1000, 0, 1000, 2000], ['−2,000', '−1,000', 'TSS', '+1,000', '+2,000'])
        ax.grid(axis='y', color='#e5edf5')
    return figure(draw, (5.6, 2.6))


def rank_figure(ranks):
    from matplotlib.ticker import StrMethodFormatter

    def draw(ax):
        x = range(1, len(ranks) + 1)
        ax.step(x, ranks, where='post', color=BLUE, linewidth=1.8)
        ax.fill_between(x, ranks, .8, step='post', color=BLUE, alpha=.10)
        ax.set(xlabel='Barcode rank', ylabel='Library units', xscale='log', yscale='log',
               ylim=(.8, max(2, max(ranks) * 1.3)), xlim=(.9, max(2, len(ranks) * 1.08)))
        for k in ((1,) if len(ranks) == 1 else (10, 100, 1000)):
            if k <= len(ranks):
                ax.scatter(k, ranks[k - 1], s=26, color=BLUE, edgecolors='white', zorder=3)
        for axis, maximum in ((ax.xaxis, len(ranks)), (ax.yaxis, max(ranks))):
            ticks = [10 ** i for i in range(len(str(maximum)))]
            if axis is ax.yaxis and ticks[-1] * 10 <= maximum * 1.3:
                ticks.append(ticks[-1] * 10)
            if maximum < 10:
                ticks = list(range(1, maximum + 1))
            axis.set_ticks(ticks)
            axis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
        ax.minorticks_off()
        ax.grid(axis='y', color='#e5edf5')
    return figure(draw, (5.6, 2.6))


def plot_block(title, svg, caption, name):
    uri = image_uri(svg)
    return (f'<figure><h3>{title}</h3><img src="{uri}" alt="{html.escape(title)}"><figcaption>{caption} '
            f'<a href="{uri}" download="{name}.svg">Download SVG</a></figcaption></figure>')


def stat_cards(cards):
    return '<div class="sc-grid">' + ''.join(
        f'<div class="sc-stat"><strong>{value}</strong><span>{label}</span></div>' for value, label in cards) + '</div>'


def structure_fold(kit, pairs):
    """The report's library-structure panel, with the cell barcode named as such."""
    blocks = [('P5', 'handle', '<small>Expected handle</small>')]
    for kind, value in sc_layouts.parse_layout(kit.layout):
        if kind == 'B':
            blocks.append(('Cell barcode', 'index', f'<small>{value} bp</small>'))
        elif kind == 'L':
            blocks.append(('Spacer', 'adapter', f'<code class="library-sequence">{value}</code><small>{len(value)} bp</small>'))
    i7 = {pair.get('i7') for pair in pairs}
    index = (f'<code class="library-sequence">{html.escape(next(iter(i7)))}</code>' if len(i7) == 1 and None not in i7
             else '<small>Varies by library</small>' if i7 else '<small>Unresolved</small>')
    blocks += [('Adapter', 'adapter', '<small>Read 1N</small>'), ('Insert', 'insert', '<small>Genomic DNA</small>'),
               ('Adapter', 'adapter', '<small>Read 2N</small>'), ('i7', 'index', index),
               ('P7', 'handle', '<small>Expected handle</small>')]
    insert = next(i for i, block in enumerate(blocks) if block[0] == 'Insert')
    body = ('<figure class="sc-molecule">' + _diagram('Physical library', blocks, (insert, insert))
            + '<p class="library-diagram-note">The cell barcode is read as the i5 index. The i7 index separates samples.</p></figure>')
    return sc_opening.structure_fold(kit.label, body)


def layout_section(s):
    call, total = s['layout'], s['metrics']['funnel']
    kit = next((k for k in sc_layouts.ATAC_KITS if k.key == call['kit']), None)
    labels = {k.key: k.label for k in sc_layouts.ATAC_KITS}
    rows = [(labels[key], e['layout_units'], e['exact_barcode_units'], e['control_exact'], e['distinct_barcodes'])
            for key, e in call['evidence'].items()]
    evidence = (f'<p>The first {call["probed_units"]:,} tagmentation units were tested. A layout fits when its parts '
                'fill the space between P5 and the Read 1 adapter exactly.</p>'
                + table(['Layout', 'Layout fits', 'Barcode on its list', 'On the list in the other orientation',
                         'Different barcodes'], rows)
                + table(['Bases between P5 and Read 1', 'Units'], sorted(call['position_lengths'].items())))
    if not kit:
        # A report that already says the library was not recognised does not repeat it.
        lead = '' if sc_detect_report.unrecognised(s) else STATUS[call['status']] + ' '
        return ('<p>' + lead + 'The fragment metrics below do not depend on a cell barcode.</p>'
                '<details><summary>Layouts tested</summary>' + evidence + '</details>')
    read = total.get('barcode_read', 0)
    exact, corrected = total.get('barcode_exact', 0), total.get('barcode_corrected', 0)
    orientation = ('as read from P5' if call['evidence'][kit.key]['listed_orientation'] == 'as_read_from_p5'
                   else 'as the reverse complement of the read from P5')
    # The recognition block above, when there is one, has already named the kit and its layout.
    named = '' if kit.key in (s.get('recognition') or {}).get('kits', []) else (f'<strong>{html.escape(kit.label)}</strong> · '
                                             f'{sc_layouts.describe(sc_layouts.parse_layout(kit.layout))} at the i5 position. ')
    parts = ['<span>P5</span>']
    for kind, value in sc_layouts.parse_layout(kit.layout):
        if kind == 'B':
            parts.append(f'<span class="atac-bc">Cell barcode <small>{value} bp</small></span>')
        elif kind == 'L':
            parts.append(f'<span class="atac-linker">Linker <small>{len(value)} bp</small></span>')
    parts.append('<span>Read 1</span>')
    n = total['units']
    outcomes = [('Exact match', exact, BLUE), ('Corrected match', corrected, '#289b91'),
                ('No match', read - exact - corrected, '#98acc1'), ('Unreadable', n - read, '#ced9e5')]
    segments = ''.join(f'<i style="flex:{count};background:{color}"></i>' for _, count, color in outcomes)
    key = ''.join(f'<div><i style="background:{color}"></i>{label}<br><strong>{count:,}</strong>{percent(count, n)}</div>'
                  for label, count, color in outcomes)
    content = ((f'<p>{named}</p>' if named else '') + '<div class="atac-summary">'
               '<div class="atac-heading"><strong>Barcode position · i5</strong>'
               '<a href="#library-shape">Library structure</a></div>'
               '<div class="atac-locus">' + ''.join(parts) + '</div>'
               '<div class="atac-heading"><strong>Barcode recovery</strong>'
               f'<span>{exact + corrected:,} of {n:,} library units &nbsp; <b>{percent(exact + corrected, n)}</b></span></div>'
               f'<div class="atac-track" aria-hidden="true">{segments}</div><div class="atac-key">{key}</div></div>')
    evidence += '<p>Corrected matches require a single unambiguous base correction. Unreadable units lack a readable barcode position.</p>'
    return content + ('<details><summary>Layouts tested</summary>' + evidence
                      + f'<p>Listed barcodes match the molecule {orientation}.</p></details>')


def alignment_table(funnel, mapq):
    non_dimer = funnel.get('non_dimer', 0)
    usable = funnel.get('usable', 0)
    rows = [('Aligned', funnel.get('aligned', 0), percent(funnel.get('aligned', 0), non_dimer)),
            (f'Usable: MAPQ ≥{mapq}, at least 30 bp and 80% of the insert aligned', usable, percent(usable, non_dimer)),
            ('Usable, on primary chromosomes', funnel.get('primary', 0), percent(funnel.get('primary', 0), non_dimer)),
            ('Usable, mitochondrial', funnel.get('mitochondrial', 0), percent(funnel.get('mitochondrial', 0), non_dimer))]
    return table(['Non-dimer units', 'Units', '% of non-dimer units'], rows)


def barcode_section(s):
    m = s['metrics']
    stats, sharing = m['barcodes'], m['sample_index_sharing']
    effective, complexity = stats['effective'], m['complexity']
    cards = [(f'{stats["barcodes"]:,}', 'Distinct barcodes'),
             (number(effective['estimate']) if effective['estimate'] else '—', 'Effective barcodes')]
    content = stat_cards(cards)
    if stats['top_share']:
        content += '<div class="atac-heading"><strong>Share of barcoded units</strong></div>'
        for k, share in sorted(stats['top_share'].items(), key=lambda item: int(item[0])):
            content += (f'<div class="atac-share"><span>Top {int(k):,}</span><div class="atac-track" aria-hidden="true">'
                        f'<i style="background:{BLUE};width:{100*share:.5f}%"></i></div><b>{share:.1%}</b></div>')
    summary = content
    detail = ''
    if effective['estimate']:
        high = number(effective['high']) if effective['high'] else 'unbounded'
        detail += (f'<p>Effective barcodes: {number(effective["estimate"])} (95% range {number(effective["low"])}–{high}), '
                    f'from {effective["repeat_pairs"]:,} pairs of units that share a barcode. This is the number of equally '
                    'used barcodes that would repeat as often. It is lower than the cell count when cells differ in '
                    'depth, and higher when many barcodes each hold a little of the library.</p>')
    elif effective['low']:
        detail += (f'<p>No two units shared a barcode, so the library uses at least {number(effective["low"])} '
                    'effective barcodes.</p>')
    if sharing['call'] == 'one_capture' and not s.get('single_capture'):
        detail += ('<p>The sample indexes carry the same cell barcodes, as one capture split over several indexes does. '
                    'Barcode statistics pool them.</p>')
    elif sharing['call'] == 'separate_captures':
        detail += '<p>Barcode overlap between sample indexes is low, consistent with separate captures.</p>'
    if s.get('single_capture'):
        detail += '<p>One capture was specified manually. Barcode counts are pooled across indexes.</p>'
    elif not m.get('pooled_as_one_capture', True):
        detail += '<p>Barcode counts keep sample indexes separate. A barcode at two indexes counts twice.</p>'
    if effective['estimate']:
        summary += f'<p class="atac-note">Effective barcodes · 95% range {number(effective["low"])}–{high}</p>'
    elif effective['low']:
        summary += f'<p class="atac-note">At least {number(effective["low"])} effective barcodes.</p>'
    content = '<div class="sc-split"><div class="atac-summary">' + summary + '</div><div class="sc-plots">' + plot_block(
        'Units per barcode', rank_figure(stats['ranks']), 'Both axes use a log scale.', 'barcode_rank') + '</div></div>'
    scopes = {k: v for k, v in m['scopes'].items() if 'barcodes' in v}
    if len(scopes) > 1:
        rows = [(scope_label(scope), d['barcodes']['units'], d['barcodes']['barcodes'],
                 number(d['barcodes']['effective']['estimate']), d['funnel'].get('usable', 0)) for scope, d in scopes.items()]
        detail += table(['Library', 'Units with a barcode', 'Different barcodes', 'Effective barcodes', 'Usable fragments'], rows)
    if sharing['pairs']:
        rows = [(f'{scope_label(r["a"])} and {scope_label(r["b"])}', r['shared_pairs'],
                 number(r.get('expected_pairs_if_one_capture'), 1), number(r['ratio'], 2),
                 {'shared': 'Same barcodes', 'distinct': 'Different barcodes'}.get(r['call'], 'Unresolved')) for r in sharing['pairs']]
        detail += ('<p>For each pair of sample indexes: the number of unit pairs that share a barcode across the two, '
                   'beside the number expected if both came from one capture.</p>'
                   + table(['Sample indexes', 'Shared pairs', 'Expected for one capture', 'Ratio', 'Reading'], rows))
    repeats = complexity['repeat_pairs']
    detail += (f'<p>Among {complexity["units"]:,} usable fragments with a barcode, {repeats:,} pairs had the same barcode and '
               'the same two ends (within 2 bp). ')
    detail += (f'That puts the usable part of the library at about {number(complexity["estimate"])} distinct fragments.</p>' if complexity['estimate']
               else f'The estimated one-sided 95% lower bound is {number(complexity["low"])} distinct fragments.</p>'
               if complexity['low'] else 'Too few fragments to estimate library size.</p>')
    return content + '<details><summary>Effective barcodes, sample indexes and repeated fragments</summary>' + detail + '</details>'


def render(s):
    esc = html.escape
    m = s['metrics']
    total = m['funnel']
    navigation, sections = [], []

    def section(title, content, anchor, nav=None):
        navigation.append((anchor, nav or title))
        markup = f'<section class="report-section" id="{anchor}"><h2>{title}</h2>{content}</section>'
        sections.append(markup)

    section('Cell barcode layout', sc_detect_report.block(s, compact=bool(s['layout']['kit'])) + layout_section(s), 'barcode-layout', 'Barcode layout')
    sizes = m['sizes']
    if sizes['fragments']:
        rows = [(label, sizes['classes'][key], percent(sizes['classes'][key], sizes['fragments'])) for key, label in SIZE_LABELS]
        signal = sizes['nucleosome_signal']
        text = (f'<p>{sizes["fragments"]:,} usable fragments on primary chromosomes, median {format(sizes["median"], ",.1f").removesuffix(".0")} bp.'
                + (f' One-nucleosome fragments are {signal:.2f} times as frequent as nucleosome-free ones.' if signal is not None else '') + '</p>')
        content = ('<div class="sc-split"><div class="sc-plots">'
                   + plot_block('Fragment length', size_figure(sizes), 'Insert length between adapters. The final bin includes all fragments ≥1,000 bp.', 'fragment_length')
                   + '</div><div>' + text + table(['Fragment class', 'Fragments', '% of fragments'], rows) + '</div></div>')
        section('Fragments', content, 'fragments')
    else:
        section('Fragments', '<p>No usable fragments aligned to primary chromosomes.</p>', 'fragments')
    non_dimer = total.get('non_dimer', 0)
    text = (f'<p>{total.get("units", 0):,} library units were reconstructed, {total.get("adapter_dimer", 0):,} of them adapter dimers. '
            f'The {non_dimer:,} non-dimer units were aligned to {esc(s["assembly"])} with Bowtie 2.</p>')
    content = text + alignment_table(total, s['mapq'])
    libraries = [scope for scope in m['scopes'] if scope != 'unassigned']
    if len(libraries) > 1:
        rows = []
        for scope in libraries:
            f, d = m['scopes'][scope]['funnel'], m['scopes'][scope]
            tss = d.get('tss') or {}
            rows.append((scope_label(scope), f.get('non_dimer', 0), percent(f.get('usable', 0), f.get('non_dimer', 0)),
                         percent(f.get('mitochondrial', 0), f.get('usable', 0)),
                         percent(d['sizes']['classes']['nucleosome_free'], d['sizes']['fragments']),
                         number(tss.get('score'), 1)))
        content += ('<details><summary>By library</summary>'
                    + table(['Library', 'Non-dimer units', 'Usable', 'Mitochondrial, of usable', 'Nucleosome-free', 'TSS enrichment'], rows)
                    + '</details>')
    section('Genome alignment', content, 'alignment', 'Alignment')

    tss = m.get('tss')
    scored = bool(tss and tss['score'] is not None)
    if scored:
        score = f'{tss["score"]:.1f}×'
        if tss['relative_error'] is not None:
            score += f' <small>± {tss["relative_error"] * tss["score"]:.1f}</small>'
        cards = [(score, 'Enrichment over flanks'),
                 (percent(tss['fragments_within_1kb'], tss['fragments']), 'Fragments within 1 kb of TSS')]
        counts = [('Transcription starts', tss['sites']), ('Central cuts (±50 bp)', tss['center_cuts']),
                  ('Flank cuts (outer 100 bp per side)', tss['flank_cuts'])]
        content = ('<div class="sc-split"><div class="atac-summary">' + stat_cards(cards)
                   + table(['TSS profile', 'Count'], counts)
                   + '</div><div class="sc-plots">'
                   + plot_block('Cut sites around transcription starts', tss_figure(tss),
                                '±50 bp band · Dashed line at the flank mean', 'tss_profile') + '</div></div>'
                   f'<details><summary>How it is calculated</summary><p>Both ends of each fragment count as cut sites. Cuts are pooled over {tss["sites"]:,} '
                   'transcription starts, after collapsing identical gene starts on the same strand, within 2,000 bp on either side and oriented by strand. The pile-up is '
                   'divided by its mean over the outer 100 bp on each side. The score is the mean of the central 101 bp. '
                   f'It rests on {tss["center_cuts"]:,} central and {tss["flank_cuts"]:,} flank cut sites. '
                   'The plotted curve is smoothed over 101 bp.</p></details>')
        section('TSS enrichment', content, 'tss')
    elif tss:
        section('TSS enrichment', f'<p>Too few cut sites near transcription starts to score ({tss["flank_cuts"]:,} in the flanks; 50 are needed).</p>', 'tss')
    kit = next((k for k in sc_layouts.ATAC_KITS if k.key == s['layout']['kit']), None)
    if kit and m['barcodes']['units']:
        section('Cell barcodes', barcode_section(s), 'barcodes', 'Barcodes')
    # The opening is the standard report's. Only the structure panel differs: the standard one has no word for a cell barcode.
    structure = structure_fold(kit, s['physical_library']['index_pairing']['pairs']) if kit else None
    lost = sc_detect_report.unrecognised(s)
    page, scopes = sc_opening.opening(s, sc_detect_report.hero(s, 'scATAC-seq · Beta'),
                                      'Not recognised' if lost else 'scATAC-seq', navigation,
                                      extra_css=CHEMISTRY_CSS + CSS + sc_detect_report.CSS + ATAC_CSS, structure=structure)
    return sc_opening.finish(page, scopes, s, sections)
