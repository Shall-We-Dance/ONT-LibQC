"""Report sections that only a spatial library has. Everything else is the scRNA report."""
import html
import io
import math

import sc_layouts
import sc_visuals
import scrna_report
from scrna_chemistry import scope_label
from scrna_chemistry_report import _diagram
from scrna_report import image_uri, percent

EMPTY = '#e6ebf1'
STATUS = {'unresolved': 'No supported spatial barcode layout was found.',
          'insufficient_evidence': 'Too few reads to test for a spatial barcode layout.',
          'mixed_or_ambiguous': 'More than one spatial barcode layout is supported, so none was used.'}


def number(value):
    if value is None:
        return '—'
    if value >= 1000:
        scale = 10 ** max(0, len(str(int(value))) - 3)
        return f'{round(value / scale) * scale:,.0f}'
    return f'{value:,.0f}'


def structure_diagram(layout):
    names = {'B': ('Spatial barcode', 'index'), 'U': ('UMI', 'umi')}
    blocks = []
    for kind, value in sc_layouts.parse_layout(layout):
        if kind in names:
            blocks.append((names[kind][0], names[kind][1], f'<small>{value} bp</small>'))
        elif kind == 'L':
            blocks.append(('Linker', 'adapter', f'<small>{len(value)} bp</small>'))
        else:
            blocks.append(('Poly(T)', 'adapter', '<small>≥6 bp</small>'))
    blocks.append(('cDNA', 'insert', '<small>Variable length</small>'))
    return ('<figure class="sc-molecule"><figcaption>Library structure</figcaption>'
            + _diagram('Reconstructed insert', blocks, (0, len(blocks) - 1))
            + '<p class="library-diagram-note">Read 1 carries the spatial barcode and UMI. Read 2 starts at the cDNA end.</p></figure>')


def chemistry(s, table):
    scopes, kits = s['scopes'], s['kits']
    found = sorted({d['kit'] for d in scopes.values() if d['kit']})
    content = ''
    diagrams = []
    for key in found:
        parts = []
        for kind, value in sc_layouts.parse_layout(kits[key]['layout']):
            if kind == 'B':
                parts.append(('Spatial barcode', 'barcode', value))
            elif kind == 'U':
                parts.append(('UMI', 'umi', value))
            elif kind == 'L':
                parts.append(('Linker', 'anchor', len(value)))
            else:
                parts.append(('Poly(T)', 'anchor', '≥6 bp'))
        parts.append(('cDNA', 'cdna', 'Variable length'))
        diagrams.append((kits[key]['label'] + ' · Read 1', parts))
        kit = kits[key]
        members = [d for d in scopes.values() if d['kit'] == key]
        decoded = sum(d['funnel'].get('barcode_exact', 0) + d['funnel'].get('barcode_corrected', 0) for d in members)
        units = sum(d['units'] for d in members)
        if key not in (s.get('recognition') or {}).get('kits', []) or len(found) > 1:
            content += (f'<p><strong>{html.escape(kit["label"])}</strong> · '
                        f'{sc_layouts.describe(sc_layouts.parse_layout(kit["layout"]))} at the start of Read 1.</p>')
        content += (f'<p>{decoded:,} of {units:,} non-dimer units match this layout with a listed barcode '
                    f'({percent(decoded, units)}).</p>'
                    + '<details><summary>Spatial barcode and UMI structure</summary>'
                    + structure_diagram(kit['layout']) + '</details>')
    if found:
        content = (sc_visuals.recovery(scopes, diagrams)
                   + '<details><summary>Layout matches and library structure</summary>' + content + '</details>')
    unresolved = [(scope, d) for scope, d in scopes.items() if not d['kit']]
    import sc_detect_report
    if not found and not sc_detect_report.unrecognised(s):
        statuses = {d['status'] for _, d in unresolved}
        content += '<p>' + (STATUS[statuses.pop()] if len(statuses) == 1 else STATUS['unresolved']) + '</p>'
    elif found and unresolved:
        content += '<p>No layout was called for ' + ', '.join(html.escape(scope_label(scope)) for scope, _ in unresolved) + '.</p>'
    if not found:
        content += '<p>Spatial maps and gene counts require a supported barcode layout.</p>'
    rows = []
    for scope, d in scopes.items():
        for key, e in d['evidence'].items():
            if e['exact_barcode_units'] or e['control_exact'] or key == d['kit'] or len(kits) == 1:
                rows.append((scope_label(scope), kits[key]['label'], e['exact_barcode_units'], e['control_exact'],
                             e['supported_units'], e['distinct_barcodes']))
    detail = ('<p>A layout is called when its barcodes sit at the start of Read 1 at least three times as often as at '
              'the Read 2 end, in at least 10 reads, 3 different barcodes and 5% of the reads of that library.</p>')
    if rows:
        detail += table(['Library', 'Layout', 'Listed barcode at the Read 1 start', 'Same test at the Read 2 end',
                         'Complete layout', 'Different barcodes'], rows)
    tested = ', '.join(f'{html.escape(kit["label"])} ({kit["positions"]:,} positions)' for kit in kits.values())
    return content + '<details><summary>Layouts tested</summary>' + detail + f'<p>Tested: {tested}.</p></details>'


def map_figure(data, level, label):
    from matplotlib.backends.backend_svg import FigureCanvasSVG
    from matplotlib.colors import LinearSegmentedColormap, LogNorm
    from matplotlib.figure import Figure
    x, y, values = data['x'], data['y'], data[label]
    width, height = (max(x) - min(x)) or 1, (max(y) - min(y)) or 1
    # Keep tall or single-column custom arrays within the same physical page as Visium.
    side = 5.2
    plot_height = min(6., max(3., side * height / width))
    fig = Figure(figsize=(side + 1.0, plot_height + .2), layout='constrained', dpi=150)
    ax = fig.subplots()
    cmap = LinearSegmentedColormap.from_list('density', ['#a5cff3', '#5a9eda', sc_visuals.BLUE, '#103e75'])
    seen = [i for i, v in enumerate(values) if v]
    empty = [i for i, v in enumerate(values) if not v]
    # Marker area in points^2, so that neighbouring positions nearly touch.
    pitch = 2 if level == 'spot' else math.sqrt(width * height / len(x))
    spacing = min(24, min(side / width, plot_height / height) * 72 * .93 * pitch)
    size, marker = (spacing * .98) ** 2, 'h' if level == 'spot' else 's'
    ax.scatter([x[i] for i in empty], [y[i] for i in empty], s=size, marker=marker, color=EMPTY, linewidths=0, rasterized=True)
    top = max(values) if seen else 1
    points = ax.scatter([x[i] for i in seen], [y[i] for i in seen], s=size, marker=marker, c=[values[i] for i in seen],
                        cmap=cmap, norm=LogNorm(vmin=1, vmax=max(top, 2)), linewidths=0, rasterized=True)
    ax.set_aspect('equal')
    ax.invert_yaxis()
    ax.axis('off')
    bar = fig.colorbar(points, ax=ax, shrink=.55, pad=.02)
    bar.set_label('Qualified cDNA' if label == 'reads' else 'Counted UMIs', fontsize=9)
    ticks = [1]
    for power in range(int(math.log10(max(top, 2))) + 1):
        for factor in (2, 5, 10):
            value = factor * 10 ** power
            if value <= max(top, 2):
                ticks.append(value)
    ticks = ticks[::max(1, math.ceil(len(ticks) / 7))]
    bar.set_ticks(ticks, labels=[f'{v:,}' for v in ticks])
    bar.ax.minorticks_off()
    bar.ax.tick_params(labelsize=9, colors='#50657b', length=0, pad=5)
    bar.ax.yaxis.label.set_color('#394f67')
    bar.outline.set_visible(False)
    buf = io.BytesIO()
    FigureCanvasSVG(fig).print_svg(buf, metadata={'Date': None})
    return buf.getvalue()


def capture_map(s, d):
    kit = s['kits'][d['kit']]
    spot = d['level'] == 'spot'
    place, places = ('spot', 'spots') if spot else ('position', 'positions')
    effective, auto = d['effective_positions'], d['autocorrelation']
    cards = [(f'{d["reads"]:,}', 'Qualified cDNA on array'),
             (number(effective['estimate']), f'Effective {places}'),
             (f'{d["positions_holding_half_the_reads"]:,}' if d['positions_holding_half_the_reads'] else '—',
              f'{places.capitalize()} holding half of the reads'),
             (f'{auto["i"]:.2f}' if auto else '—', 'Neighbour similarity (Moran’s I)')]
    content = '<div class="sc-grid">' + ''.join(
        f'<div class="sc-stat"><strong>{value}</strong><span>{label}</span></div>' for value, label in cards) + '</div>'
    if d['positions']:
        coverage = d['positions_with_reads'] / d['positions']
        content += (f'<div class="sc-coverage"><div class="atac-heading"><strong>Array coverage</strong>'
                    f'<span>{d["positions_with_reads"]:,} of {d["positions"]:,} {places} with reads &#160; '
                    f'<b>{coverage:.1%}</b></span></div><div class="atac-track" aria-hidden="true">'
                    f'<i style="width:{coverage:.6%};background:{sc_visuals.BLUE}"></i></div></div>')
    unit = place if spot else 'bin'
    figures = []
    for label, title, caption in (('reads', f'Qualified cDNA per {unit}', 'Every cDNA with a listed barcode and a valid UMI.'),
                                  ('umis', f'Counted UMIs per {unit}', 'Molecules assigned to one gene.')):
        if sum(d['map'][label]):
            uri = image_uri(map_figure(d['map'], d['level'], label))
            figures.append(f'<figure><h3>{title}</h3><img src="{uri}" alt="{html.escape(title)} across the array">'
                           f'<figcaption>{caption} Grey {unit}s have none. '
                           f'<a href="{uri}" download="spatial_{label}.svg">Download SVG</a></figcaption></figure>')
    content += '<div class="sc-plots">' + ''.join(figures) + '</div>'
    group = places if spot else 'bins'
    if auto and auto['z'] is not None:
        mean = f'{auto["shuffled_mean"]:.2f}'.replace('-0.00', '0.00')
        shuffled = f'{mean} ± {auto["shuffled_sd"]:.2f} when the counts are shuffled over the array'
        if auto['z'] >= 3:
            content += (f'<p>Neighbouring {group} hold similar numbers of reads (Moran’s I {auto["i"]:.2f}; '
                        f'{shuffled}), so the reads follow a spatial pattern.</p>')
        elif auto['z'] <= -3:
            content += (f'<p>Neighbouring {group} have more dissimilar counts than expected after shuffling '
                        f'(Moran’s I {auto["i"]:.2f}, {shuffled}).</p>')
        else:
            content += (f'<p>Inconclusive spatial evidence at this depth. Moran’s I was {auto["i"]:.2f} '
                        f'compared with {shuffled}.</p>')
    detail = f'<p>{d["reads"]:,} qualified cDNA and {d["umis"]:,} counted UMIs are placed on {html.escape(kit["label"])}.</p>'
    if effective['estimate']:
        high = number(effective['high']) if effective['high'] else 'unbounded'
        detail += (f'<p>Effective {places}: {number(effective["estimate"])} (95% range {number(effective["low"])}–{high}). '
                   f'This is the number of equally used {places} that would give the same chance of two reads sharing a {place}. '
                   'It approximates the part of the array that carries the library.</p>')
    if not spot:
        detail += f'<p>Positions are grouped into {d["cells"]:,} square bins for the map and the neighbour comparison.</p>'
    if auto:
        detail += (f'<p>Moran’s I compares log counts across {auto["neighbour_pairs"]:,} pairs of neighbours. '
                   'It is near 0 without a spatial pattern and approaches 1 when neighbours match. '
                   f'The comparison uses {auto["permutations"]} shuffles.</p>')
    return content + '<details><summary>How these are calculated</summary>' + detail + '</details>'


def map_sections(s):
    """One section; each capture (sample index) has its own map, the first one open."""
    spatial = s['metrics'].get('spatial') or {}
    if not spatial:
        return
    if len(spatial) == 1:
        content = capture_map(s, next(iter(spatial.values())))
    else:
        content = ('<p>Each sample index is a separate capture and has its own map.</p>' + ''.join(
            f'<details{" open" if i == 0 else ""}><summary>{html.escape(scope_label(scope))}</summary>{capture_map(s, d)}</details>'
            for i, (scope, d) in enumerate(spatial.items())))
    yield 'Spatial distribution', content, 'spatial'


def frame(s, navigation, sections):
    """The standard report's opening, then the sections of this report."""
    import sc_opening
    from scrna_chemistry_report import CSS as CHEMISTRY_CSS
    short = {'spatial': 'Spatial map', 'transcript-regions': 'Regions'}
    navigation = [(anchor, short.get(anchor, label)) for anchor, label in navigation]
    import sc_detect_report
    lost = sc_detect_report.unrecognised(s)
    page, scopes = sc_opening.opening(
        s, sc_detect_report.hero(s, 'Spatial transcriptomics · Beta'),
        'Not recognised' if lost else 'Spatial transcriptomics', navigation,
        extra_css=CHEMISTRY_CSS + scrna_report.CSS + sc_detect_report.CSS)
    return sc_opening.finish(page, scopes, s, sections)


def render(s, family_figure=None, region_figure=None, metaplot_figures=None):
    spots = all(d['level'] == 'spot' for d in (s['metrics'].get('spatial') or {}).values())
    variant = dict(scrna_report.SCRNA, chemistry_title='Barcode layout', chemistry_nav='Barcode layout',
                   chemistry=chemistry, unit='Spot' if spots else 'Barcode', units='spots' if spots else 'barcodes',
                   cell_note='', extra=lambda summary: list(map_sections(summary)), frame=frame)
    return scrna_report.render(s, family_figure=family_figure, region_figure=region_figure,
                               metaplot_figures=metaplot_figures, variant=variant)
