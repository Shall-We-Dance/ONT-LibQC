"""Shared visual components for single-cell and spatial reports."""
import html
import io

BLUE, GRAY = '#2374b9', '#8ba0b5'
# Only style the assay panels. The shared hero, QC tables, navigation and export retain the standard CSS.
CSS = '''
.sc-report .sc-grid {gap:12px;margin-bottom:16px}
.sc-report .sc-stat {min-width:0;border:1px solid var(--line);border-radius:8px;padding:14px 16px}
.sc-report .sc-stat strong {font-size:1.45rem;line-height:1.2;letter-spacing:-.025em;color:var(--ink)}
.sc-report .sc-stat span {display:block;margin-top:5px;font-size:.88rem;line-height:1.4}
.sc-report .sc-wrap {border:1px solid var(--line);border-radius:8px;margin:14px 0}
.sc-report .sc-table {margin:0;font-size:.9rem}
.sc-report .sc-table th,.sc-report .sc-table td {vertical-align:middle;line-height:1.4;padding:10px 12px}
.sc-report .sc-table tbody tr:last-child>* {border-bottom:0}
.sc-report .sc-plots {margin:12px 0}
.sc-report .sc-plots figure {display:flex;flex-direction:column;padding:16px;border-radius:8px}
.sc-report .sc-plots h3 {font-size:1rem;margin:0 0 10px}
.sc-report .sc-plots img {min-width:0;object-fit:contain}
.sc-report .sc-plots figcaption {display:flex;flex-wrap:wrap;gap:4px 12px;justify-content:space-between;
  font-size:.82rem;line-height:1.45;margin-top:auto;padding-top:10px}
.sc-report .sc-plots figcaption a {white-space:nowrap;margin-left:auto}
.sc-report .sc-recognised {gap:10px;margin-bottom:16px}
.sc-report .sc-recognised>div {border-left:3px solid var(--line);padding:.75rem 1rem}
.sc-report .sc-recognised>div:only-child {grid-column:1/-1}
.sc-report .sc-recognised dd {margin-top:4px}
.sc-report .sc-molecule {padding:12px 16px}
.sc-report .sc-molecule h4 {margin-top:.4rem}
.sc-report .sc-molecule .library-diagram-note {text-align:center}
.sc-report .sc-split {display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:22px;align-items:center}
.sc-report .sc-split>* {min-width:0}
.sc-report .sc-split .sc-plots,.sc-report .sc-plots:has(>figure:only-child) {grid-template-columns:minmax(0,1fr)}
.sc-report .sc-plots>figure:only-child {box-sizing:border-box;width:100%;max-width:660px;justify-self:center}
.sc-report .sc-split .sc-plots {margin:0}
.sc-report .sc-split p {line-height:1.55}
.sc-report .sc-split p:first-child {margin-top:0}
.sc-report .sc-split .sc-wrap:last-child {margin-bottom:0}
.sc-report .sc-section-pair>.report-section {margin:0}
@media screen and (min-width:960px){
  .sc-report #spatial .sc-grid {grid-template-columns:repeat(4,minmax(0,1fr))}
  .sc-report .sc-section-pair {align-items:stretch;gap:18px}
}
@media screen and (max-width:959px){
  .sc-report .sc-split {grid-template-columns:minmax(0,1fr);gap:14px}
  .sc-report .sc-section-pair>.report-section {margin:18px 0}
}
@media screen and (max-width:680px){
  .sc-report .sc-stat,.sc-report .sc-plots figure {padding:10px}
  .sc-report .sc-grid {gap:8px}
  .sc-report .sc-stat strong {font-size:1.16rem}
  .sc-report .sc-table th,.sc-report .sc-table td {font-size:.8rem;padding:8px 6px}
  .sc-report .sc-stat span {font-size:.8rem}
}
@media print {
  .sc-report .report-section>h2 {margin-bottom:2mm;padding-bottom:1mm}
  .sc-report .report-section {margin-top:3mm}
  .sc-report p {font-size:9pt;margin:2mm 0}
  .sc-report .sc-split {display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:10pt;break-inside:avoid}
  .sc-report .sc-split .sc-grid {gap:4pt}
  .sc-report .sc-stat {padding:6pt}
  .sc-report .sc-stat strong {font-size:13pt}
  .sc-report .sc-stat span,.sc-report .sc-split p {font-size:8pt}
  .sc-report .sc-split .sc-table :is(th,td) {font-size:8pt}
  .sc-report #spatial .sc-grid {grid-template-columns:repeat(4,minmax(0,1fr))}
  .sc-report .sc-split .sc-plots img {max-height:56mm}
  .sc-report .sc-plots,.sc-report .sc-grid {break-inside:avoid}
  .sc-report .sc-plots figure {display:block;padding:6px}
  .sc-report .sc-plots img {max-height:80mm}
  .sc-report a[download] {display:none}
  .sc-report .sc-wrap {overflow:visible}
  .sc-report .sc-table :is(td,th) {white-space:normal;overflow-wrap:anywhere;font-size:8pt;padding:4pt}
}
'''


CSS += '''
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

CSS += '''
.sc-report .sc-read {flex-wrap:wrap}
.sc-report .sc-read span {flex:auto;min-width:54px;overflow-wrap:anywhere}
.sc-report .sc-read .atac-bc,.sc-report .sc-read .atac-linker {flex:auto}
.sc-report .sc-read small {margin-left:.25em}
.sc-report .sc-flow .atac-share {grid-template-columns:minmax(8em,1.35fr) minmax(45px,1fr) 4.2em 3.6em;
  gap:8px;font-size:.87rem;margin:16px 0;line-height:1.4}
.sc-report .sc-flow .atac-share em {font-style:normal;text-align:right;color:var(--muted)}
.sc-report .sc-flow .atac-share b {color:var(--ink)}
.sc-report .sc-flow {font-variant-numeric:tabular-nums;break-inside:avoid}
.sc-report .sc-flow .atac-track {height:9px}
.sc-report .sc-flow .atac-track i {background:#2374b9}
.sc-report .sc-flow .atac-share:last-child i {background:#218b81}
.sc-report .sc-yield .atac-key {grid-template-columns:repeat(2,minmax(0,1fr))}
.sc-report .sc-recovery .atac-key {grid-template-columns:repeat(3,minmax(0,1fr))}
.sc-report .sc-recovery .atac-track,.sc-report .sc-yield .atac-track {height:16px}
.sc-report .sc-yield,.sc-report .sc-recovery {break-inside:avoid}
.sc-report .sc-coverage {margin:0 0 16px}
.sc-report .sc-coverage .atac-track {height:9px}
@media screen and (max-width:680px) {
  .sc-report .sc-flow .atac-share {grid-template-columns:1fr auto auto;margin:12px 0;gap:5px}
  .sc-report .sc-flow .atac-track {grid-row:2;grid-column:1/-1}
  .sc-report .sc-recovery .atac-key {grid-template-columns:1fr;gap:5px}
  .sc-report .sc-recovery .atac-key div {display:flex;align-items:center}
  .sc-report .sc-recovery .atac-key strong {margin-left:auto}
  .sc-report .sc-read span {padding:7px}
}
@media print {
  .sc-report .sc-flow .atac-share {font-size:8pt;margin:6pt 0}
  .sc-report .sc-recovery .atac-key div {font-size:8pt}
}
'''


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


def rank_figure(ranks, xlabel='Barcode rank', ylabel='Library units'):
    from matplotlib.ticker import StrMethodFormatter

    def draw(ax):
        x = range(1, len(ranks) + 1)
        ax.step(x, ranks, where='post', color=BLUE, linewidth=1.8)
        ax.fill_between(x, ranks, .8, step='post', color=BLUE, alpha=.10)
        ax.set(xlabel=xlabel, ylabel=ylabel, xscale='log', yscale='log',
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



def composition(title, groups, summary='', kind='sc-yield'):
    total = sum(n for _, n, _ in groups)
    if not total:
        return ''
    segments = ''.join(f'<i style="flex:{n};background:{color}"></i>' for _, n, color in groups)
    labels = ''.join(f'<div><i style="background:{color}"></i>{label}<br/><strong>{n:,}</strong>{n/total:.1%}</div>'
                     for label, n, color in groups)
    return (f'<div class="atac-summary {kind}"><div class="atac-heading"><strong>{title}</strong>'
            f'<span>{summary}</span></div><div class="atac-track" aria-hidden="true">{segments}</div>'
            f'<div class="atac-key">{labels}</div></div>')


def recovery(scopes, diagrams):
    total = sum(d['units'] for d in scopes.values())
    exact, corrected = (sum(d['funnel'].get(k, 0) for d in scopes.values())
                        for k in ('barcode_exact', 'barcode_corrected'))
    if not total:
        return ''
    blocks = []
    for title, parts in diagrams:
        blocks.append(f'<div class="atac-heading"><strong>{html.escape(title)}</strong></div>')
        blocks.append('<div class="atac-locus sc-read">')
        for label, role, length in parts:
            style = {'barcode': 'atac-bc', 'umi': 'atac-linker'}.get(role, '')
            size = f'{length} bp' if isinstance(length, int) else length
            blocks.append(f'<span class="{style}">{html.escape(label)} <small>{html.escape(size)}</small></span>')
        blocks.append('</div>')
    groups = [('Exact match', exact, BLUE), ('Corrected match', corrected, '#289b91'),
              ('Not decoded', total - exact - corrected, '#ced9e5')]
    return ''.join(blocks) + composition('Barcode recovery', groups,
        f'{exact+corrected:,} of {total:,} non-dimer units &#160; <b>{(exact+corrected)/total:.1%}</b>', 'sc-recovery')


def flow(stages, total):
    if not total:
        return ''
    rows = []
    for label, n in stages:
        rows.append(f'<div class="atac-share"><span>{html.escape(label)}</span><div class="atac-track" aria-hidden="true">'
                    f'<i style="width:{n/total:.6%}"></i></div><em>{n:,}</em><b>{n/total:.1%}</b></div>')
    return f'<div class="sc-flow"><div class="atac-note">Share of {total:,} non-dimer units</div>' + ''.join(rows) + '</div>'
