"""Self-contained, printable short RNA panels for RNA-seq reports."""
from html import escape
from pathlib import Path

from rna_report import table

GROUPS = (
    ('TE · piRNA candidates', '#186e83', ('piRNA candidate',)),
    ('Mature miRNA', '#bd4a32', ('miRNA',)),
    ('miRNA-like', '#f6a56e', ('miRNA-like',)),
    ('TE · 21 nt', '#7661ab', ('siRNA-like',)),
    ('Other TE', '#60b7bc', ('other TE',)),
    ('Structural RNA', '#d7a43b', ('rRNA', 'tRNA', 'snRNA', 'snoRNA', 'structural tie')),
    ('Other mapped', '#9aafc6', ('other mapped',)),
    ('Unclassified', '#dce4ee', ('unclassified',)),
)


def rate(n, d):
    return f'{n/d:.1%}' if d else '—'


def histogram(title, bins, start, xlabel, highlight=None):
    """Stacked counts on a common linear axis, with no external chart dependency."""
    peak = max(1, max(sum(values) for values in bins))
    step = 500 / len(bins)
    svg = [f'<svg viewBox="0 0 570 252" role="img" aria-label="{escape(title)}">',
           f'<title>{escape(title)}</title>']
    for tick in sorted({0, peak // 2, peak}):
        y = 203 - 178 * tick / peak
        svg.append(f'<path d="M50 {y}h500" stroke="#dce4ee"/><text x="44" y="{y+4}" text-anchor="end">{tick:,}</text>')
    for i, values in enumerate(bins):
        x, base = 50 + (i + .5) * step, 203
        for j, n in enumerate(values):
            if not n:
                continue
            h = n * 178 / peak
            base -= h
            fill = '#bd4a32' if i + start == highlight else GROUPS[j][1]
            label = GROUPS[j][0] if highlight is None else 'pairs'
            svg.append(f'<rect x="{x-step*.39:.2f}" y="{base:.2f}" width="{step*.78:.2f}" height="{h:.2f}" fill="{fill}">'
                       f'<title>{i+start} nt · {label} · {n:,}</title></rect>')
        if highlight is None or i + start == highlight or i % 2 == 0:
            svg.append(f'<text x="{x}" y="220" text-anchor="middle">{i+start}</text>')
    svg.append(f'<text x="300" y="245" text-anchor="middle">{xlabel}</text></svg>')
    return ''.join(svg)


def composition(data):
    counts = data['counts']
    lengths = {int(k): v for k, v in data['lengths'].items()}
    bins = [[sum(lengths.get(i, {}).get(k, 0) for k in keys)
             for _, _, keys in GROUPS] for i in range(18, 36)]
    legend = ''.join(f'<span><i style="background:{color}"></i>{label} <b>{sum(counts.get(k, 0) for k in keys):,}</b></span>'
                     for label, color, keys in GROUPS)
    return ('<article><h4>Insert length by class</h4><p>Units after technical trimming</p>'
            + histogram('Small RNA length distribution', bins, 18, 'Insert length (nt)')
            + '<div class="sr-key">' + legend + '</div></article>')


def overlap(data):
    pairs = data['te_overlaps']
    return ('<article><h4>Ping-pong · TE consensus</h4><p>Distinct opposing 5′ site pairs</p>'
            + histogram('Opposite-strand 5′ overlaps', [[n] for n in pairs], 1, '5′ overlap (nt)', 10)
            + f'<p><strong>{pairs[9]:,} pairs at 10 nt</strong> · {sum(pairs):,} across 1–23 nt. '
            + f'The independent dm6 screen found {data["overlaps"][9]:,} at 10 nt.</p>'
            + ('<p>Few pairs at 10 nt. Treat this profile as exploratory.</p>' if pairs[9] < 10 else '')
            + '</article>')


def ranking(data, mirna):
    values = data['mirnas' if mirna else 'elements']
    title = 'Mature miRNA and related sequences' if mirna else 'TE families · piRNA candidates'
    rows = []
    for name, n in list(values.items())[:8]:
        bar = 100 * n / max(values.values())
        exact = data['mirna_exact'].get(name, 0)
        detail = f'<td>{exact:,}</td><td>{n-exact:,}</td>' if mirna else ''
        rows.append(f'<tr><th scope="row">{escape(name)}</th>{detail}<td>{n:,}'
                    f'<div class="sr-track"><i style="width:{bar:.2f}%"></i></div></td></tr>')
    headings = '<th>Exact</th><th>Like</th>' if mirna else ''
    note = 'Tied names share one count.' if mirna else 'Only single-family matches are ranked.'
    content = (f'<table><thead><tr><th>Top hits</th>{headings}<th>Units</th></tr></thead>'
               f'<tbody>{"".join(rows)}</tbody></table>') if rows else '<p>No matching units</p>'
    return f'<article><h4>{title}</h4><p>{note}</p>{content}</article>'


def panels(data):
    return ('<div class="sr-grid">' + composition(data) + overlap(data)
            + ranking(data, True) + ranking(data, False) + '</div>')


def comparisons(scopes, labels):
    rows = []
    for key, data in scopes.items():
        c = data['counts']
        pi = c.get('piRNA candidate', 0)
        label = 'Total' if key == 'total' else labels.get(key) or key
        rows.append((label, f'{data["units"]:,}', f'{c.get("miRNA", 0):,}', f'{c.get("miRNA-like", 0):,}',
                     f'{pi:,} ({rate(pi, data["units"])})', rate(data['first_u'], pi),
                     rate(data['tenth_a'], pi), rate(data['strands'].get('antisense', 0), pi),
                     str(data['te_overlaps'][9])))
    return table(('Library', 'Units', 'miRNA', 'miRNA-like', 'TE · piRNA', '1U', '10A', 'Antisense', '10 nt pairs'), rows)


def render(data, labels, prefix):
    scopes = data['scopes']
    total = scopes['total']
    counts, genome = total['counts'], total['genome']
    pi = counts.get('piRNA candidate', 0)
    screened = total['units'] - genome.get('not_screened', 0)
    stats = [('Screened · 18–35 nt', screened, total['units']), ('Exact miRNA', counts.get('miRNA', 0), total['units']),
             ('TE · piRNA candidates', pi, total['units']), ('1U in candidates', total['first_u'], pi)]
    css = Path(__file__).with_name('small_rna.css').read_text()
    cards = ''.join(f'<div><span>{label}</span><strong>{rate(n, d)}</strong> {n:,} / {d:,}</div>'
                    for label, n, d in stats)
    parts = [f'<style>{css}</style><section class="report-section" id="small-rna"><h2>Small RNA · dm6</h2>',
             f'<div class="sr-cards">{cards}</div>', panels(total),
             '<h3>Library comparison</h3>',
             comparisons({k: v for k, v in scopes.items() if k != 'unassigned'}, labels),
             '<p class="note">1U, 10A and antisense use TE-associated piRNA candidates as the denominator. '
             '10 nt pairs use distinct sites on TE consensus sequences. '
             + ('Totals sum pairs within assigned libraries only.' if data['within_assigned_scopes'] else 'Pairs use the whole sample.')
             + '</p>']
    for key, scope in scopes.items():
        if key == 'total':
            continue
        label = labels.get(key) or key
        parts.append(f'<details class="sr-detail"><summary>{escape(label)} · {scope["units"]:,} units</summary>')
        if key == 'unassigned':
            parts.append(comparisons({key: scope}, labels))
        parts.append(panels(scope) + '</details>')
    parts.extend(['<details class="sr-detail"><summary>Classification, mapping and data</summary>',
                  table(('Class', 'Units', 'Share'), [(k, f'{n:,}', rate(n, total['units'])) for k, n in
                                                       sorted(counts.items(), key=lambda kv: -kv[1])]),
                  '<p>Each non-dimer unit counts once. We orient inserts from P5 to P7 and screen 18–35 nt sequences with known bases. RPM uses all screened units in each library. '
                  'Exact mature miRBase matches take priority. Related sequences preserve the first eight bases and differ by one substitution or a 1–2 nt change in 3′ length. '
                  'These differences can reflect sequencing errors.</p>',
                  '<p>Next we check FlyBase structural RNAs, then TE consensus sequences on both strands, allowing one substitution. '
                  'TE hits of 23–29 nt are piRNA candidates, and 21 nt hits are siRNA-like. This screen misses non-TE piRNAs. '
                  f'{total["pi_exact"]:,} of {pi:,} piRNA candidates match a TE exactly.</p>',
                  f'<p>Bowtie2 checks dm6 independently with up to one substitution and ten reported hits. '
                  f'{genome.get("single_best", 0):,} units have one best site, {genome.get("multiple_or_capped", 0):,} have tied or capped hits, '
                  f'and {genome.get("unmapped", 0):,} have no hit. The standard RNA charts below use STARlong.</p>',
                  f'<p>Opposite-strand overlaps require one best site per candidate on the relevant reference. '
                  f'{total["single_te"]:,} candidates resolve on TE consensus sequences and {total["single_pi"]:,} on dm6. '
                  'Consensus coordinates can combine different genomic copies of a TE.</p>',
                  f'<a href="{escape(prefix)}/small_rna_counts.tsv">Counts and RPM by library</a> · '
                  f'<a href="{escape(prefix)}/small_rna.tsv.gz">Per-unit classifications</a></details></section>'])
    return ''.join(parts)
