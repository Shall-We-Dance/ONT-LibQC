"""Self-contained RNA report fragments, with explicit support denominators."""
import html
import csv
import gzip
from collections import Counter, defaultdict
import json
from pathlib import Path
import re
from urllib.parse import quote

from report_palette import WIDE_SCOPES as WIDE, scope_color
from species_composition import NAMES as SPECIES_NAMES, REASON_COLORS, SPECIES_COLORS, UNRESOLVED_RAMP
from species_screen import REASON_LABELS, REASONS


def esc(value):
    return html.escape(str(value), quote=True)


def color_transcript_assets(page, sample, scopes, rna, source_dir, asset_dir, source_prefix, asset_prefix):
    """Keep retained RNA input SVGs intact while updating displayed single-series profiles."""
    for scope in scopes:
        sid = scope['scope_id']
        name = rna.get('scopes', {}).get(sid, {}).get('plots', {}).get('profiles')
        if not name or Path(name).name != name or not name.endswith('.svg'):
            continue
        source = source_dir / name
        if not source.is_file():
            continue
        svg = source.read_text()
        # Older multi-panel plots encode transcript categories with separate
        # colors. Only the single-axis, single-curve profile uses library color.
        if 'id="axes_2"' in svg or 'Observed coverage · equal gene weighting' not in svg:
            continue
        strokes = set(re.findall(r'stroke: (#[0-9a-fA-F]{6}); stroke-width: 1\.7[;"]', svg))
        if len(strokes) != 1:
            continue
        color = scope_color(sid)
        old = strokes.pop()
        target = asset_dir / f'{sample}.{sid}.rna_transcript.svg'
        if old == color and not target.is_file():
            continue
        updated = svg.replace('stroke: ' + old + '; stroke-width: 1.7', 'stroke: ' + color + '; stroke-width: 1.7')
        updated = updated.replace('fill: ' + old + '; fill-opacity: 0.18', 'fill: ' + color + '; fill-opacity: 0.18')
        target.write_text(updated)
        old_url = esc(source_prefix + '/' + name)
        url = esc(asset_prefix + target.name)
        page = re.sub(r"""\b(href|src)=(['"])""" + re.escape(old_url) + r'\2',
                      lambda m: f'{m[1]}={m[2]}{url}{m[2]}', page)
    return page


def number(value, digits=0):
    return 'Not evaluable' if value is None else f'{value:,.{digits}f}'


def percent(value):
    return 'Not evaluable' if value is None else '&lt;0.1%' if 0 < value < .001 else f'{100 * value:.1f}%'


def table(headers, rows):
    return '<div class="table-scroll rna-table" tabindex="0"><table><thead><tr>' + ''.join('<th>' + esc(x) + '</th>' for x in headers) + '</tr></thead><tbody>' + ''.join('<tr>' + ''.join('<td>' + esc(x) + '</td>' for x in row) + '</tr>' for row in rows) + '</tbody></table></div>'

def render_structure_evidence(preparation, scope, scope_labels, prefix):
    """Keep observed scope evidence distinct from the protocol model it tests."""
    if not preparation:
        return ''
    auto = preparation.get('auto_grip') or {}
    if not auto:
        return ''
    mode = preparation.get('mode', 'passthrough')
    parts = ['<section class="rna-evidence-block rna-structure-evidence"><h3>RNA-adapter structure and UMI evidence</h3>']
    bypass = auto.get('bypass_reason')
    if bypass:
        descriptions = {'configured_umi_extraction': 'The configured UMI structure takes precedence over automatic GRIP inference.',
                        'manual_end_trimming': 'The configured end trimming takes precedence over automatic GRIP inference.',
                        'auto_disabled': 'Automatic GRIP structure inference is disabled.'}
        parts.append('<p class="muted">' + esc(descriptions.get(bypass, str(bypass).replace('_', ' '))) + '</p>')
        if mode == 'manual':
            parts.append('<p>Configured trimming: ' + number(preparation.get('p5_trim_bp', 0)) + ' bp at P5 and ' + number(preparation.get('p7_trim_bp', 0)) + ' bp at P7. These lengths are settings, not inferred structure evidence.</p>')
    else:
        parts.append('<p class="rna-structure-model"><strong>Protocol model tested</strong><code>' + esc(auto.get('expected_structure', 'P5–N5–fixed barcode–RNA insert–N10–P7')) + '</code></p>')
        parts.append('<p class="muted">The 7-nt fixed barcode is a structure landmark; P5 N5 is a random adapter tag. Only P7 N10 is interpreted as the protocol UMI. Structure support is assessed independently within each index scope; it is not a sample-wide assumption.</p>')
    evidence = auto.get('scope_evidence', {})
    selected = evidence.items() if scope == 'total' else [(scope, evidence[scope])] if scope in evidence else []
    decisions = {'supported': 'Supported', 'insufficient_eligible_units': 'Too few eligible units',
                 'insufficient_exact_barcode_support': 'Exact-barcode support insufficient',
                 'insufficient_random_tag_diversity': 'Tag diversity insufficient',
                 'bypassed_configured_umi_extraction': 'Configured UMI structure used',
                 'bypassed_manual_end_trimming': 'Configured trimming used',
                 'bypassed_auto_disabled': 'Automatic inference disabled'}
    rows = []
    for key, values in selected:
        label = scope_labels.get(key) or ('Unassigned units' if key == 'unassigned' else 'Sublibrary ' + key)
        exact, eligible = values.get('exact_barcode_units', 0), values.get('eligible_units', 0)
        rows.append((label, number(exact) + ' / ' + number(eligible) + ' · ' + percent(values.get('exact_fraction')),
                     number(values.get('p5_random_distinct', 0)) + ' / ' + number(values.get('p7_random_distinct', 0)),
                     percent(values.get('max_joint_tag_fraction')),
                     decisions.get(values.get('decision'), str(values.get('decision', 'Not evaluable')).replace('_', ' '))))
    if rows:
        parts.append(table(('Scope', 'Exact barcode / eligible units', 'Distinct P5 / P7 tags', 'Largest tag-pair fraction', 'Structure evidence'), rows))
    else:
        parts.append('<p class="muted">No per-scope structure evidence is available for these units.</p>')
    if not bypass:
        threshold = auto.get('thresholds', {})
        parts.append('<p class="muted">Support requires ≥' + number(threshold.get('minimum_eligible_units', 20)) + ' eligible units, ≥' + number(threshold.get('minimum_exact_barcode_units', 10)) + ' exact barcode observations and ≥' + percent(threshold.get('minimum_exact_fraction', .5)) + ' exact support, with ≥' + number(threshold.get('minimum_distinct_tags_each_end', 4)) + ' distinct tags at each end and no tag pair above ' + percent(threshold.get('maximum_joint_tag_fraction', .5)) + '.</p>')
        parts.append('<p class="muted">Trimming requires both a supported scope and a recoverable barcode and tags in that unit. Unsupported or uncertain units remain untrimmed. Observed P7 tags are not error-corrected molecule counts; ONT errors and tag collisions can alter apparent UMI diversity.</p>')
    if preparation.get('units_tsv_file'):
        parts.append('<p class="rna-evidence-download"><a href="' + esc(prefix + '/preparation_units.tsv.gz') + '">Per-unit structure, trimming and UMI evidence</a></p>')
    parts.append('</section>')
    return ''.join(parts)

def render_source_evidence(data, metrics, prefix):
    """Show the independent RNA panel beside genome evidence without a diagnosis."""
    panel = data.get('source_screen') or {}
    source = metrics.get('source_evidence') or {}
    if not panel:
        return ''
    parts = ['<section class="rna-evidence-block rna-source-evidence"><h3>Selected reference and RNA-source evidence</h3>']
    if panel.get('status') != 'complete' or source.get('status') in {'not_available', 'not_screened'}:
        parts.append('<p class="muted">The RNA-source panel screen was unavailable. A zero source count must not be interpreted as absence of ribosomal RNA.</p></section>')
        return ''.join(parts)
    denominator = source.get('denominator_units', metrics['units'])
    assigned = source.get('assigned_units', 0)
    ambiguous = source.get('ambiguous_taxon_units', 0)
    status = source.get('status_counts', {})
    rows = [
        ('Selected-genome mapping', number(metrics['mapped_units']) + ' / ' + number(metrics['units']), percent(metrics['mapped_fraction']) + ' · ' + str(data.get('assembly') or 'Unspecified assembly')),
        ('RNA-panel assigned units', number(assigned) + ' / ' + number(denominator), percent(assigned / denominator if denominator else None) + ' of all recovered units'),
        ('Several candidate reference organisms', number(ambiguous) + ' / ' + number(assigned), percent(ambiguous / assigned if assigned else None) + ' of panel-assigned units'),
        ('No qualifying panel match', number(status.get('unassigned', 0)), 'A limited panel cannot establish that these units are non-ribosomal'),
        ('Not screened / unavailable', number(sum(count for state, count in status.items() if state not in {'assigned', 'unassigned'})), 'Retained in the all-recovered-unit denominator'),
    ]
    parts.append(table(('Evidence', 'Observed units', 'Denominator / meaning'), rows))
    classes = source.get('class_counts', {})
    if classes:
        parts.append(table(('RNA class assigned by the panel', 'Units', 'Fraction of recovered units'),
                           [(name, number(count), percent(count / denominator if denominator else None)) for name, count in sorted(classes.items(), key=lambda item: -item[1])]))
    candidates = source.get('candidate_taxa_counts', {})
    if candidates:
        parts.append(table(('Candidate reference organism(s)', 'Unit count', 'Fraction of recovered units'),
                           [(name.replace(',', ' / ') or 'Unresolved candidate', number(count), percent(count / denominator if denominator else None)) for name, count in sorted(candidates.items(), key=lambda item: -item[1])]))
    comparison = source.get('reference_comparison') or {}
    if comparison:
        parts.append('<h4>Reference comparison</h4>')
        if comparison.get('status') == 'source_screen_not_available':
            parts.append('<p class="muted">RNA-source evidence is unavailable for these units; host versus non-host candidate fractions cannot be estimated.</p>')
        elif comparison.get('status') == 'assembly_taxon_unknown':
            parts.append('<p class="muted">No supported organism mapping is available for this assembly; host versus non-host reference candidates are not evaluated.</p>')
        else:
            comparison_rows = []
            for key, label in [('host_only_candidate_units', 'Host reference candidates only'), ('host_and_other_candidate_units', 'Host and other reference candidates'), ('non_host_only_candidate_units', 'Non-host reference candidates only'), ('unresolved_candidate_units', 'Unresolved reference candidates')]:
                count = comparison.get(key)
                comparison_rows.append((label, number(count), percent(count / denominator if count is not None and denominator else None)))
            parts.append('<p class="muted">Selected assembly: ' + esc(comparison.get('assembly') or data.get('assembly') or 'Unspecified') + ' · expected reference organism: ' + esc(comparison.get('host_reference_taxon') or 'Unspecified') + '.</p>')
            parts.append(table(('RNA-panel candidate relationship', 'Unit count', 'Fraction of recovered units'), comparison_rows))
        parts.append('<p class="muted">' + esc(comparison.get('interpretation', 'Candidate relationships describe the limited reference panel; they do not establish a sample organism, contamination, or an incorrect reference.')) + '</p>')
    parts.append('<p class="muted">Use these two evidence sources when reviewing the selected reference. Low genome mapping also depends on sequence quality and alignment filters. Conserved rRNA may support several reference organisms; candidate labels do not confirm a species or diagnose contamination.</p>')
    parts.append('<p class="muted">Panel assignments and genome-annotation evidence overlap. Their percentages must not be added. Each row listing several candidate organisms represents one unresolved candidate set, not separate assignments to every organism.</p>')
    thresholds = panel.get('thresholds', {})
    if thresholds:
        parts.append('<p class="muted">Panel matches require ≥' + percent(thresholds.get('minimum_query_coverage')) + ' query coverage, ≥' + percent(thresholds.get('minimum_identity')) + ' identity and ≥' + number(thresholds.get('minimum_aligned_matching_bases')) + ' matching bases. Competing candidates retain ≥' + percent(thresholds.get('near_best_score_fraction')) + ' of the best alignment score.</p>')
    files = data.get('files', [])
    downloads = [('source_assignments.tsv.gz', 'Per-unit RNA-source evidence'), ('source_summary.json', 'Panel settings and reference provenance')]
    links = ['<a href="' + esc(prefix + '/' + name) + '">' + label + '</a>' for name, label in downloads if name in files]
    if links:
        parts.append('<p class="rna-evidence-download">' + ' · '.join(links) + '</p>')
    parts.append('</section>')
    return ''.join(parts)


# Evidence order: the competitive species screen, then the rRNA source panel, then alignment to
# the selected genome. Units without a species call use the species-composition reasons and colours.
SOURCE_COLORS = {'Target genome': SPECIES_COLORS['hg38'], 'E. coli candidate': SPECIES_COLORS['ecoli'],
                 'Other genome candidate': '#8b68aa', 'Ambiguous species': UNRESOLVED_RAMP[0],
                 **{REASON_LABELS[k]: REASON_COLORS[k] for k in REASONS},
                 'Uncertain / unassigned': '#a4afba'}
NO_CALL = {REASON_LABELS[k] for k in REASONS}
# Bars that carry no species evidence (strand, splicing) use their own colour, not a legend colour.
PLAIN_BAR = '#2a8f86'
# The original order, with the small RNA families after snRNA.
FAMILIES = ('rRNA', 'mt-rRNA', 'mt-mRNA', 'tRNA', 'protein_coding', 'snoRNA', 'snRNA', 'miRNA', 'piRNA', 'siRNA',
            'repeat', 'lncRNA', 'other', 'unknown', 'ambiguous_family')
# Shown only when observed, so ordinary RNA-seq reports keep their layout.
OPTIONAL_FAMILIES = ('miRNA', 'piRNA', 'siRNA', 'repeat')
FAMILY_LABELS = {'miRNA': 'miRNA', 'piRNA': 'piRNA candidate', 'siRNA': 'siRNA-like (repeat)', 'repeat': 'TE / repeat (other)',
                 'protein_coding': 'Protein-coding', 'other': 'Other annotated RNA', 'unknown': 'Unclassified',
                 'ambiguous_family': 'Ambiguous family'}


def visible_families(*family_counts):
    return [name for name in FAMILIES if name not in OPTIONAL_FAMILIES or any(c.get(name) for c in family_counts)]
REGION_LABELS = {'CDS': 'CDS', 'five_prime_UTR': '5′ UTR', 'three_prime_UTR': '3′ UTR',
                 'other_exon': 'Other exon', 'intron': 'Intron', 'genic_unannotated': 'Other genic', 'intergenic': 'Intergenic'}


def source_category(row, host):
    call = row.get('species_call')
    if call == 'expected':
        return 'Target genome'
    if call == 'other':
        return 'E. coli candidate' if SPECIES_NAMES.get(row.get('species_name')) == 'E. coli' else 'Other genome candidate'
    if call == 'ambiguous':
        return 'Ambiguous species'
    found = reference_evidence(row, host)
    if call == 'none' and found == 'Uncertain / unassigned':
        # No species call and no other evidence: say why the screen left the unit unresolved.
        return REASON_LABELS.get(row.get('species_reason'), found)
    return found


def reference_evidence(row, host):
    """Evidence that does not come from the species screen: the rRNA source panel, then a unique alignment."""
    if row.get('source_status') == 'assigned':
        taxa = {x.strip() for x in row.get('source_taxon', '').split(',') if x.strip()}
        if host and taxa == {host}:
            return 'Target genome'
        if host and taxa and host not in taxa:
            return 'E. coli candidate' if taxa == {'Escherichia coli'} else 'Other genome candidate'
        return 'Uncertain / unassigned'
    if row.get('mapping_status') == 'unique':
        return 'Target genome'
    return 'Uncertain / unassigned'


def source_breakdown(rows, host):
    families, regions = defaultdict(Counter), defaultdict(Counter)
    for row in rows:
        origin = source_category(row, host)
        families[row['family']][origin] += 1
        if row['mapping_status'] == 'unique':
            for region, count in json.loads(row.get('region_bases') or '{}').items():
                regions[region][origin] += count
    return families, regions


def source_colors(assembly=None):
    """Evidence colours for one report: the target genome uses the colour its species has in Species composition."""
    return {**SOURCE_COLORS, 'Target genome': SPECIES_COLORS.get(assembly, SOURCE_COLORS['Target genome'])}


def evidence_bars(counts, denominator, breakdown=None, labels=None, palette=SOURCE_COLORS):
    """Zero categories remain visible; unavailable denominators never become 0%."""
    parts = ['<div class="rna-bars">']
    order = list(palette)
    for key, value in counts.items():
        value = value or 0
        name = (labels or {}).get(key, key)
        pieces = (breakdown or {}).get(key) if breakdown is not None else None
        if pieces:
            pieces = [(palette[origin], origin, n) for origin, n in sorted(pieces.items(), key=lambda item: order.index(item[0]))]
        else:
            pieces = [(PLAIN_BAR, name, value)]
        segments = ''.join('<span style="width:' + str(100 * n / denominator if denominator else 0) + '%;background:' + color + '" title="' + esc(origin + ': ' + number(n)) + '"></span>' for color, origin, n in pieces)
        parts.append('<div class="rna-bar-row"><span>' + esc(name) + '</span><div class="rna-bar-track">' + segments + '</div><span class="rna-bar-value">' + percent(value / denominator if denominator else None) + ' <small>(' + number(value) + ')</small></span></div>')
    return ''.join(parts) + '</div>'


def family_region_figures(metrics, rows, assembly=None):
    """Family and region bars of one library, coloured by the evidence for each unit."""
    palette = source_colors(assembly)
    host = ((metrics.get('source_evidence') or {}).get('reference_comparison') or {}).get('host_reference_taxon')
    family, regions = source_breakdown(rows, host)
    # Legacy reports without unit records retain counts but cannot infer source colors.
    if not rows:
        family = {k: {'Uncertain / unassigned': v} for k, v in metrics['family_counts'].items()}
        regions = {k: {'Uncertain / unassigned': v} for k, v in metrics['region_bases'].items()}
    present = {origin for pieces in (*family.values(), *regions.values()) for origin, n in pieces.items() if n}
    keys = [name for name in SOURCE_COLORS if name in present] or ['Target genome']
    item = lambda name: '<span><i style="background:' + palette[name] + '"></i>' + esc(name) + '</span>'
    legend = ('<div class="rna-source-legend">' + ''.join(item(k) for k in keys if k not in NO_CALL)
              + ('</div><div class="rna-source-legend rna-reasons"><span class="rna-source-group">No confident match</span>' if NO_CALL & set(keys) else '')
              + ''.join(item(k) for k in keys if k in NO_CALL) + '</div>')
    screened = any(row.get('species_call') for row in rows)
    evidence_note = ('Colors show the competitive species screen call of each unit, as in Species composition; '
                     'units without a call are split by reason.' if screened else
                     'Colors indicate reference evidence, not confirmed species identity.')
    return ''.join(['<h4>RNA family</h4>', legend,
        evidence_bars({k: metrics['family_counts'].get(k, 0) for k in visible_families(metrics['family_counts'])}, metrics['units'], family, FAMILY_LABELS, palette),
        '<p class="muted">All recovered non-dimer units. ' + evidence_note + ' Zero means no observed assignment.</p>',
        '<h4>RNA regions</h4>', evidence_bars(metrics['region_bases'], metrics['region_denominator_bases'], regions, REGION_LABELS, palette),
        '<p class="muted">' + number(metrics['region_denominator_bases']) + ' matched bases on the selected genome; skipped introns and deletions excluded. Exonic bases are split into CDS, UTRs and other exon.</p>'])


def gene_level_figures(metrics, prefix, label, small_rna=False):
    """Strand, end coverage, metaplot and splicing. These need unique spliced alignments of longer inserts."""
    if small_rna:
        return ('<h4>Transcript metaplot</h4>' + metaplot_figure(metrics, prefix, label)
                + '<p class="muted">Only inserts mapped to annotated transcripts contribute to this profile.</p>')
    parts = [
        '<h4>Strand orientation</h4>', evidence_bars(metrics['strand_counts'], metrics['units'], labels={'sense':'Sense', 'antisense':'Antisense', 'unknown':'Unknown', 'annotation_conflict':'Annotation conflict'}),
        '<p class="muted">Physical P5→P7 direction relative to annotated RNA. Sense among ' + number(metrics['strand_informative_units']) + ' informative units: <strong>' + percent(metrics['physical_sense_fraction']) + '</strong>.</p>',
        '<h4>5′ / 3′ coverage</h4>']
    bias = metrics['profiles']['bias']
    fraction = bias.get('median_five_prime_fraction')
    if fraction is None:
        supported = bias.get('eligible_terminal_supported_genes', bias.get('eligible_genes_with_both_ends', 0))
        parts.append('<p class="rna-empty">Insufficient end coverage: ' + number(supported) + ' supported gene' + ('' if supported == 1 else 's') + '; ' + number(bias['minimum_genes']) + ' required.</p>')
    else:
        parts.append('<div class="rna-end-bar"><span style="width:' + str(100*fraction) + '%"></span></div><p>5′ <strong>' + percent(fraction) + '</strong> · 3′ <strong>' + percent(1-fraction) + '</strong></p>')
    parts.append('<p class="muted">Median per-gene share of coverage in the first / last 20% of transcript exons; does not identify library chemistry.</p>')
    parts.append('<h4>Transcript metaplot</h4>' + metaplot_figure(metrics, prefix, label))
    parts.append('<h4>Splice evidence</h4><p class="muted">' + number(metrics['splice_denominator_units']) + ' unique MAPQ-pass units</p>')
    parts.append(evidence_bars({'Spliced':metrics['spliced_units'], 'No splice observed':metrics['splice_denominator_units']-metrics['spliced_units']}, metrics['splice_denominator_units']))
    parts.append('<p class="muted">Junction observations</p>' + evidence_bars({'Annotated':metrics['annotated_junction_observations'], 'Not in annotation':metrics['junction_observations']-metrics['annotated_junction_observations']}, metrics['junction_observations']))
    return ''.join(parts)


def metaplot_genes(metrics):
    """Genes behind the transcript metaplot: the best-supported of the three transcript regions. None if not recorded."""
    profiles = metrics.get('profiles') or {}
    counts = [profiles[k]['covered_genes'] for k in ('five_prime_UTR', 'CDS', 'three_prime_UTR')
              if isinstance(profiles.get(k), dict) and profiles[k].get('covered_genes') is not None]
    return max(counts) if counts else None


def metaplot_too_sparse(metrics):
    """True when the recorded gene support is below the minimum for a stable curve."""
    genes = metaplot_genes(metrics)
    minimum = ((metrics.get('profiles') or {}).get('bias') or {}).get('minimum_genes', 20)
    return genes is not None and genes < minimum


def coverage_note(metrics):
    if not metaplot_too_sparse(metrics):
        return ''
    return f'<small class="rna-low-support" title="At most {number(metaplot_genes(metrics))} genes have nonzero coverage in any one region.">Low coverage</small>'


def metaplot_figure(metrics, prefix, label):
    plot = (metrics.get('plots') or {}).get('profiles')
    if not plot or metaplot_genes(metrics) == 0:
        return '<p class="rna-empty">No transcript coverage available.</p>'
    target = esc(prefix + '/' + quote(plot, safe=''))
    return ('<figure class="plot-card"><a href="' + target + '" target="_blank" rel="noopener"><img loading="lazy" decoding="async" src="'
            + target + '" alt="' + esc(label) + ': transcript metaplot"></a></figure>' + coverage_note(metrics))


def core_figures(metrics, rows, prefix, label, small_rna=False, between='', assembly=None):
    """One library: family and regions, transcript evidence, then optional small RNA detail."""
    return ('<div class="rna-core">' + family_region_figures(metrics, rows, assembly)
            + gene_level_figures(metrics, prefix, label, small_rna) + between + '</div>')


def render_motifs(motif):
    parts = ['<h4>Sequence motif enrichment</h4>']
    if motif.get('engine') != 'HOMER':
        parts.append('<div class="rna-motif-notice" role="note">HOMER analysis has not been run for this report.</div>')
    elif motif['status'] == 'insufficient_units':
        parts.append('<div class="rna-motif-notice" role="note">Not enough distinct sequences for HOMER (' + number(motif.get('sampled_units', 0)) + ' / ' + number(motif['minimum_units']) + ' required).</div>')
    elif motif['status'] != 'complete':
        label = {'engine_unavailable':'HOMER is unavailable.', 'timed_out':'HOMER reached its time limit.', 'engine_failed':'HOMER analysis did not complete.'}.get(motif['status'], 'HOMER results are unavailable.')
        parts.append('<div class="rna-motif-notice" role="note">' + label + '</div>')
    else:
        from rna_motifs import logo_svg
        parts.append('<p class="muted">HOMER · ' + number(motif['sampled_units']) + ' distinct RNA sequences</p>')
        if motif['motifs']:
            parts.append('<div class="table-scroll rna-table"><table class="rna-motif-table"><thead><tr><th>Motif</th><th>Sequences with motif</th><th>Shuffled background</th><th>Enrichment</th></tr></thead><tbody>')
            for row in motif['motifs'][:3]:
                adapter_note = '<br><small style="color:#a65f18" title="Consensus also occurs in a standard library adapter">Adapter sequence match</small>' if row.get('adapter_sequence_match') else ''
                parts.append('<tr><td><div style="width:190px;max-width:100%" role="img" aria-label="' + esc(row['motif']) + '">' + logo_svg(row['pwm']) + '</div><code>' + esc(row['motif']) + '</code>' + adapter_note + '</td><td>' + percent(row['target_fraction']) + ' (' + number(row['observed_units']) + ')</td><td>' + percent(row['background_fraction']) + '</td><td>' + number(row['enrichment'], 2) + '×</td></tr>')
            parts.append('</tbody></table></div>')
        else:
            parts.append('<p class="muted">No recurrent enriched motif detected.</p>')
    return ''.join(parts)


def comparison_table(title, rows, scopes, sublibraries, labels, colors, cell, note):
    """Shares by category and library. ``cell(metrics, key)`` returns (count, total).

    Up to ``WIDE`` libraries: categories are rows and each cell has a small bar.
    More: each library is a row and cells are shaded by share, so one table holds any number of libraries.
    """
    def value(scope, key):
        count, total = cell(scopes.get(scope, {}), key)
        return count, total, (count / total if total else None)

    parts = ['<section class="rna-composition-card plot-card"><h3>' + esc(title) + '</h3>'
             '<div class="rna-comparison-scroll" tabindex="0">']
    if len(sublibraries) > WIDE:
        parts.append('<table class="rna-heat"><thead><tr><th scope="col">Library</th>'
                     + ''.join('<th scope="col">' + esc(label) + '</th>' for _, label in rows) + '</tr></thead><tbody>')
        # The whole sample closes the table, for reference against each library.
        for scope in [*sublibraries, *(['total'] if 'total' in scopes else [])]:
            if scope == 'total':
                parts.append('<tr class="rna-heat-total"><th scope="row">Total library</th>')
            else:
                parts.append(f'<tr><th scope="row"><i class="rna-key" style="background:{colors[scope]}"></i>{esc(labels[scope])}</th>')
            for key, _ in rows:
                count, total, share = value(scope, key)
                shade = '' if not share else f' style="--share:{share:.4f}"'
                parts.append(f'<td{shade} title="{number(count)} / {number(total)}">{"—" if share is None else percent(share)}</td>')
            parts.append('</tr>')
        note += ' Darker cells are larger shares.'
    else:
        parts.append('<table><thead><tr><th scope="col">Category</th>'
                     + ''.join(f'<th scope="col"><i class="rna-key" style="background:{colors[scope]}"></i>{esc(labels[scope])}</th>'
                               for scope in sublibraries) + '</tr></thead><tbody>')
        for key, label in rows:
            parts.append('<tr><th scope="row">' + esc(label) + '</th>')
            for scope in sublibraries:
                count, total, share = value(scope, key)
                bar = '' if share is None else f'<i style="width:{share:.6%};background:{colors[scope]}"></i>'
                parts.append(f'<td title="{number(count)} / {number(total)}">{"—" if share is None else percent(share)}'
                             f'<span class="rna-comparison-track">{bar}</span></td>')
            parts.append('</tr>')
    return ''.join(parts) + '</tbody></table></div><p class="muted">' + note + '</p></section>'


def rna_family_comparison(scopes, sublibraries, labels, colors):
    families = visible_families(*(scopes.get(scope, {}).get('family_counts', {}) for scope in sublibraries))
    return comparison_table('RNA family distribution', [(name, FAMILY_LABELS.get(name, name)) for name in families],
                            scopes, sublibraries, labels, colors,
                            lambda metrics, key: (metrics.get('family_counts', {}).get(key, 0), metrics.get('units')),
                            'Share of recovered units.')


def rna_region_table(scopes, sublibraries, labels, colors):
    if sublibraries and not any(scopes[s].get("region_denominator_bases") for s in sublibraries):
        return '<p class="rna-empty muted">RNA region distribution is unavailable because no sublibrary has matched bases for this comparison.</p>'
    return comparison_table('RNA region distribution', list(REGION_LABELS.items()), scopes, sublibraries, labels, colors,
                            lambda metrics, key: ((metrics.get('region_bases') or {}).get(key, 0),
                                                  metrics.get('region_denominator_bases')),
                            'Share of matched bases within each library.')


def small_rna_library(summary, scope):
    """True when small RNA QC ran and most of this scope's units are 18-35 nt, the routing rule of small_rna.should_screen."""
    record = ((summary.get('small_rna') or {}).get('scopes') or {}).get(scope)
    return bool(record and record.get('units') and 2 * record.get('screened', 0) >= record['units'])


def rna_scope_card(scope, label, count, color, content):
    scope_id = esc(quote(scope, safe=''))
    if color is None:
        attrs = 'class="profile-detail pooled-profile"'
        marker = ''
    else:
        attrs = (f'class="profile-detail" data-scope="{esc(scope)}" '
                 f'style="--scope-tint:{color}0f;--scope-border:{color}38"')
        marker = f'<i style="background:{color}" aria-hidden="true"></i>'
    return (f'<details {attrs} id="rna-scope-{scope_id}"><summary>{marker}{esc(label)}'
            f'<small>{count:,} recovered units</small></summary><section class="profile-scope rna-scope">'
            + content + '</section></details>')


def scope_layout(data, scope_labels=None):
    """Sublibrary ids in report order, with their labels and colours. Empty for a single library."""
    scope_labels = scope_labels or {}
    scopes = data['scopes']
    order = list(dict.fromkeys([*scope_labels, *scopes]))
    colors = {scope: scope_color(scope) for scope in order if scope != 'total'}
    sublibraries = [scope for scope in colors if scope in scopes]
    labels = {scope: scope_labels.get(scope) or scope for scope in sublibraries}
    return sublibraries, labels, colors


def transcript_panels(scopes, sublibraries, labels, colors, prefix, summary):
    """Show measured profiles, flag sparse coverage and omit empty tracks."""
    figures, skipped = [], []
    for scope in sublibraries:
        metrics = scopes.get(scope, {})
        plot = (metrics.get('plots') or {}).get('profiles')
        if not plot or metaplot_genes(metrics) == 0:
            skipped.append(labels[scope])
            continue
        label = esc(labels[scope])
        folder = prefix[scope] if isinstance(prefix, dict) else prefix
        url = esc(folder + '/' + quote(plot, safe=''))
        figures.append(f'<figure><figcaption><i style="background:{colors[scope]}"></i>{label}{coverage_note(metrics)}</figcaption>'
                       f'<a href="{url}" target="_blank" rel="noopener"><img loading="lazy" decoding="async" src="{url}" '
                       f'alt="{label} transcript coverage"></a></figure>')
    if not figures:
        return '<p class="muted">No transcript coverage available for metaplots.</p>'
    notes = 'Each panel uses its own y axis.'
    if any(small_rna_library(summary, scope) for scope in sublibraries):
        notes += ' Only inserts mapped to annotated transcripts contribute to these profiles.'
    if skipped:
        notes += ' No profile for ' + esc(', '.join(skipped)) + '.'
    body = '<div>' + ''.join(figures) + '</div><p class="muted">' + notes + '</p>'
    if len(figures) > WIDE:
        return ('<details class="rna-profile-panels plot-card"><summary>Transcript metaplots<small>'
                + number(len(figures)) + ' libraries</small></summary>' + body + '</details>')
    return '<section class="rna-profile-panels plot-card"><h3>Transcript metaplots</h3>' + body + '</section>'


def small_rna_block(data, labels, colors, prefix):
    """The small RNA breakdown of the family distribution."""
    small = data.get('small_rna')
    if not small:
        return ''
    from small_rna_report import render
    return render(small, labels, prefix, colors)


def rna_overview_html(data, prefix, scope_labels=None, include_small=True):
    """Lead with family and region composition."""
    sublibraries, labels, colors = scope_layout(data, scope_labels)
    scopes = data['scopes']
    parts = ['<div class="rna-overview"><style>' + Path(__file__).with_name('rna_comparison.css').read_text() + '</style>']
    if sublibraries:
        wide = ' rna-distributions-wide' if len(sublibraries) > WIDE else ''
        parts += [f'<div class="rna-distributions{wide}">', rna_family_comparison(scopes, sublibraries, labels, colors),
                  rna_region_table(scopes, sublibraries, labels, colors), '</div>']
        parts.append(transcript_panels(scopes, sublibraries, labels, colors, prefix, data))
    if include_small:
        parts.append(small_rna_block(data, labels, colors, prefix))
    return ''.join(parts) + '</div>'


def render_rna_section(summary_path, relative_prefix=None, scope_labels=None):
    path = Path(summary_path)
    if not path.exists():
        return '<section class="report-section" id="rna-qc"><h2>RNA QC · Beta</h2><p>RNA QC results are unavailable.</p></section>'
    data = json.loads(path.read_text())
    prefix = (relative_prefix or '../qc/rna/' + quote(data['sample'], safe='')).rstrip('/')
    title = 'RNA QC'
    scope_labels = scope_labels or {}
    parts = ['<section class="report-section rna-report" id="rna-qc"><h2>' + title + ' <span class="rna-beta">Beta</span></h2>']
    unit_path = path.parent / 'units.tsv.gz'
    with gzip.open(unit_path, 'rt') if unit_path.exists() else __import__('io').StringIO('') as handle:
        unit_rows = list(csv.DictReader(handle, delimiter='\t'))
    annotation = data['annotation']
    missing = annotation.get('missing_families', [])
    parts.append('<p class="rna-metadata"><span>Assembly <strong>' + esc(data.get('assembly') or 'Unspecified') + '</strong></span><span>' + number(annotation.get('genes', 0)) + ' annotated genes</span><span>' + number(data['scopes'].get('total', {}).get('units', 0)) + ' recovered units</span></p>')
    annotation_notes = []
    if annotation.get('genes_without_explicit_biotype'):
        evidence = annotation.get('classification_evidence_counts', {})
        annotation_notes.append('<p class="note">' + number(annotation['genes_without_explicit_biotype']) + ' genes lack an explicit RNA biotype. Where supported, CDS annotations (' + number(evidence.get('CDS_annotation', 0)) + ' genes) or RNA gene-symbol heuristics (' + number(evidence.get('gene_symbol_heuristic', 0)) + ' genes) supply descriptive family evidence; others remain unknown.</p>')
    if missing:
        annotation_notes.append('<p class="note"><strong>Incomplete RNA-family annotation:</strong> ' + esc(', '.join(missing)) + '. Zero observed assignments do not establish absence of these RNAs. Multi-family mappings remain visible.</p>')
    def scope_label(scope):
        return scope_labels.get(scope) or ('Whole sample' if scope == 'total' else 'Sublibrary ' + scope)

    scopes = data['scopes']
    sublibraries, labels, colors = scope_layout(data, scope_labels)
    small = data.get('small_rna') or {}
    # With sublibraries the comparison leads the section. A single library shows its families in its own card,
    # and its small RNA breakdown after transcript evidence.
    parts.append(rna_overview_html(data, prefix, scope_labels, include_small=bool(sublibraries)))
    cards = []
    for scope in [*sublibraries, 'total']:
        metrics = scopes[scope]
        label = labels.get(scope) or scope_label(scope)
        scope_parts = []
        strand = metrics['physical_sense_wilson95']
        confidence = 'Not evaluable' if strand[0] is None else f'{100 * strand[0]:.1f}–{100 * strand[1]:.1f}%'
        bias = metrics['profiles']['bias']
        bases = metrics['region_denominator_bases']
        regions = metrics['region_bases']
        exon = sum(regions.get(key, 0) for key in ('CDS', 'five_prime_UTR', 'three_prime_UTR', 'other_exon'))
        tails = metrics.get('terminal_poly_a_evidence', {})
        tail_n, tail_total = tails.get('terminal_a_run_ge8_units', 0), tails.get('oriented_gene_assigned_units', 0)
        ratio_display = '5′ only (no finite ratio)' if bias.get('five_to_three_ratio_status') == 'five_prime_only' else number(bias['five_to_three_ratio'], 2)
        terminal_supported = bias.get('eligible_terminal_supported_genes', bias.get('eligible_genes_with_both_ends', 0))
        umi = metrics['umi']
        preparation = data.get('preparation') or {}
        automatic_grip = preparation.get('mode') == 'auto_grip' and not (preparation.get('auto_grip') or {}).get('bypass_reason')
        umi_status = umi.get('status_counts', {})
        umi_total = sum(umi_status.values())
        umi_configured = any(count for status, count in umi_status.items() if status != 'not_configured')
        umi_label = 'Complete UMI recovery'
        umi_support = 'Recovered units with a complete configured UMI' if umi_configured else ('No UMI structure configured for these units' if umi_total else 'No recovered units with UMI evidence')
        umi_recovery = (number(umi_status.get('complete', 0)) + ' / ' + number(umi_total) if umi_configured else 'Not configured') if umi_total else 'Not evaluable'
        if automatic_grip:
            valid_p7 = umi.get('auto_grip_p7_complete_units')
            umi_label = 'Valid P7 N10 UMI recovery'
            umi_recovery = number(valid_p7) + ' / ' + number(metrics['units'])
            umi_support = percent(valid_p7 / metrics['units'] if valid_p7 is not None and metrics['units'] else None) + '; all recovered units; structure-supported, observed A/C/G/T tags only'
            umi_configured = valid_p7 is not None and valid_p7 > 0
        ribosomal = sum(metrics.get('family_counts', {}).get(family, 0) for family in ('rRNA', 'mt-rRNA'))
        rows = [
            ('Mapped units', number(metrics['mapped_units']) + ' / ' + number(metrics['units']), percent(metrics['mapped_fraction'])),
            ('Usable gene assignments', number(metrics['gene_assigned_units']), number(metrics['detected_genes']) + ' detected genes'),
            ('Ribosomal-family evidence', number(ribosomal) + ' / ' + number(metrics['units']), percent(ribosomal / metrics['units'] if metrics['units'] else None) + '; annotation or RNA-panel evidence, each unit counted once'),
            ('Physical P5→P7 sense fraction', percent(metrics['physical_sense_fraction']), number(metrics['strand_informative_units']) + ' informative units; 95% CI ' + confidence),
            ('Spliced units', number(metrics['spliced_units']) + ' / ' + number(metrics['splice_denominator_units']), 'Primary unique MAPQ-pass units'),
            ('Annotated junctions', number(metrics['annotated_junction_observations']) + ' / ' + number(metrics['junction_observations']), percent(metrics['annotated_junction_fraction'])),
            ('Exonic / intronic / intergenic matched bases', ' / '.join(percent(value / bases if bases else None) for value in (exon, regions['intron'], regions['intergenic'])), number(bases) + ' matched bases; untyped genic bases reported separately'),
            ('Terminal A-run ≥8 bp', number(tail_n) + ' / ' + number(tail_total), percent(tail_n / tail_total if tail_total else None) + '; observed homopolymer, not poly(A) selection or tail-length identification'),
            ('Median physical insert', number(metrics['insert_median_bp']) + ' bp', percent(metrics['short_insert_fraction_lt100']) + ' shorter than 100 bp'),
            ('Top 10 genes', percent(metrics['top10_gene_fraction']), 'Of assigned units; expression/target concentration is not PCR duplication'),
            (umi_label, umi_recovery, umi_support),
            ('Observed coordinate + UMI groups', number(umi['observed_exact_coordinate_umi_groups']) if umi_configured else 'Not evaluable', number(umi['eligible_coordinate_umi_units']) + ' unique MAPQ-pass alignments with physical orientation and complete UMI; no deduplication' if umi_configured else 'Requires a complete recovered UMI and usable genome coordinates'),
            ('5′ / 3′ end coverage ratio', ratio_display, number(terminal_supported) + ' terminal-supported genes; minimum ' + number(bias['minimum_genes'])),
        ]
        comparison = (metrics.get('source_evidence') or {}).get('reference_comparison') or {}
        if comparison.get('status') in {'available', 'no_assigned_source_evidence'}:
            rows.insert(3, ('Non-host-only RNA-panel candidates', number(comparison.get('non_host_only_candidate_units')) + ' / ' + number(comparison.get('denominator_units')), percent(comparison.get('non_host_only_fraction_of_all_units')) + '; candidate reference evidence, not a contamination or mismatch diagnosis'))
        selected_rows = unit_rows if scope == 'total' else [row for row in unit_rows if row['scope_id'] == scope]
        if sublibraries:
            from small_rna_report import scope_details
            between = scope_details(small, scope) if small and scope != 'total' else ''
        else:
            between = small_rna_block(data, labels, colors, prefix)
        scope_parts.append(core_figures(metrics, selected_rows, prefix, label, small_rna_library(data, scope), between, data.get('assembly')))
        motif = metrics['motifs']
        if motif['status'] != 'not_requested':
            scope_parts.append(render_motifs(motif))
            if data.get('settings', {}).get('motif_analysis') == 'auto':
                scope_parts.append('<p class="muted">Auto · Only libraries with GRIP/eCLIP X1 barcode evidence contribute to this search.</p>')
        scope_parts.append('<details class="rna-auxiliary"><summary>Counts, UMI and methods</summary>')
        if motif['status'] != 'not_requested':
            scope_parts.append('<h4>Motif method</h4><p>' + esc(motif['interpretation']) + '. ' + esc(motif.get('background', '')) + '.</p>')
            if motif.get('engine') == 'HOMER' and motif.get('motifs'):
                scope_parts.append(table(('Motif', 'HOMER log10 P (discovery score)'), [(row['motif'], number(row['homer_log10_p'], 2)) for row in motif['motifs']]))
        scope_parts.append(table(('Evidence', 'Observed', 'Denominator / interpretation'), rows))
        scope_parts.append(render_structure_evidence(preparation, scope, scope_labels, prefix))
        scope_parts.append(render_source_evidence(data, metrics, prefix))
        if scope == 'total':
            scope_parts.extend(annotation_notes)
        scope_parts.append('</details>')
        if metrics['ambiguous_family_sets']:
            scope_parts.append('<details><summary>Ambiguous RNA families</summary>' + table(('Candidate family set', 'Units'), sorted(metrics['ambiguous_family_sets'].items(), key=lambda item: -item[1])) + '</details>')
        content = ''.join(scope_parts)
        if sublibraries:
            cards.append(rna_scope_card(scope, label, metrics['units'], colors.get(scope), content))
        else:
            parts.append('<section class="profile-scope rna-scope rna-primary" id="rna-scope-total">'
                         '<header class="rna-scope-heading"><h3>' + esc(label) + '</h3></header>' + content + '</section>')
    if len(cards) > WIDE + 1:
        # Many libraries: one fold holds their cards; the whole-sample card stays in view.
        parts.append('<details class="scope-group"><summary>Sublibrary details<small>' + number(len(cards) - 1)
                     + ' libraries · family, regions and counts for each</small></summary>' + ''.join(cards[:-1]) + '</details>' + cards[-1])
    else:
        parts.extend(cards)
    parts.append('</section>')
    return ''.join(parts)
