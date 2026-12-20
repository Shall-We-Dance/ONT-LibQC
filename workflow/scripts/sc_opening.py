"""The opening that single-cell and spatial reports share with the standard sample report.

The hero, status cards, sublibrary composition, species, ONT sequencing and library quality are drawn by the
standard report's own functions from the standard metrics file, so the two cannot drift apart.
"""
import csv
import gzip
import html
import inspect
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

from library_scopes import detected_index_pairs
from qc_definitions import profile as metric_profile
from qc_reference_guide import reference_notes_html
from report_brand import MARK, brand_bar, favicon
from report_export import add_pdf_export
from report_metrics import (REPORT_CSS, REPORT_TOOLTIP_SCRIPT, assay_reference_ranges, fmt, scoped_table_html,
                            table_label_script, traffic_overview_html)
from report_provenance import RELEASE_VERSION, analysis_label
from report_render import identity_panel_html, library_structure_html
from report_sublibrary import render_sublibrary_composition
from scrna_report import image_uri
from sc_visuals import CSS as VISUAL_CSS
from species_composition import render as render_species

# The metric rows of the standard report (report_render.render_sample_report), in its order.
ONT_KEYS = ['raw_reads', 'sequencing_yield_call', 'mean_read_q', 'raw_median_bp', 'raw_n50_bp', 'complete_read_rate']
KEY_METRICS = ['adapter_dimer_call', 'adapter_dimer_rate', 'insert_median_bp', 'outer_complete_unit_rate',
               'index_assignment_rate', 'primary_mapping_rate', 'mappable_library_units']
ALL_METRICS = ['outer_complete_units', 'outer_complete_unit_rate', 'index_assignment_rate', 'index_ambiguous_fraction',
               'index_unassigned_fraction', 'unreconstructed_probable_dimer_reads', 'adapter_dimer_unit_rate',
               'concatemer_rate', 'insert_median_bp', 'library_units', 'units_per_complete_read',
               'mappable_library_units', 'canonical_adapter_dimer_units', 'probable_adapter_dimer_units',
               'adapter_dimer_rate', 'raw_structure_dimer_rate', 'adapter_dimer_call', 'primary_mapping_rate']
# Newer standard reports list one library per row in their two headline tables and leave the dimer call to
# the status cards. Follow whichever the installed report code does.
LIBRARY_ROWS = 'library_rows' in inspect.signature(scoped_table_html).parameters
UNIT_FIELDS = ('scope_id', 'assignment_status', 'family', 'p5_detected', 'p7_detected')


def standard_metrics(work, bam, *, sample, assay, assembly, chrom_sizes, aligner, mapq, samtools, primary='auto', mito='auto'):
    """Run the standard ``metrics`` command on this library and return what the opening needs from it.

    The mycoplasma and spike-in screens belong to the standard pipeline; here their records say not configured.
    """
    script = [sys.executable, str(Path(__file__).with_name('ont_qc.py'))]
    for command in ('mycoplasma', 'spikein'):
        subprocess.run(script + [command, '--fastq', str(work / 'inserts.fq.gz'), '--output', str(work / f'{command}.json')],
                       check=True, stdout=subprocess.DEVNULL)
    subprocess.run(script + ['metrics', '--sample', sample, '--assay', assay, '--bam', str(bam), '--samtools', samtools,
                             '--adapter-summary', str(work / 'adapter.json'), '--read-table', str(work / 'reads.tsv.gz'),
                             '--index-assignments', str(work / 'assign.tsv.gz'), '--assembly', assembly,
                             '--mycoplasma', str(work / 'mycoplasma.json'), '--spike-in', str(work / 'spikein.json'),
                             '--chrom-sizes', str(chrom_sizes), '--primary', primary, '--mito', mito,
                             '--aligner', aligner, '--mapq', str(mapq), '--metrics', str(work / 'metrics.json'),
                             '--fragments', str(work / 'metrics.fragments.tsv.gz'), '--pairs', str(work / 'metrics.pairs.tsv.gz')],
                   check=True, stdout=subprocess.DEVNULL)
    metric = json.loads((work / 'metrics.json').read_text())
    adapter = json.loads((work / 'adapter.json').read_text())
    # Per-unit lists and long contig lists are for the pipeline's tables, not for a report summary.
    for pair in metric.get('index_pairing', {}).get('pairs', []):
        pair.pop('unit_ids', None)
        pair.pop('raw_read_ids', None)
    metric.pop('primary_chromosomes_used', None)
    adapter = {key: value for key, value in adapter.items() if key not in ('index_pairing', 'notes')}
    # The library-structure panel counts adapters and handles per library; keep those counts, not the units.
    with gzip.open(work / 'reads.tsv.gz', 'rt') as handle:
        units = Counter(tuple(row[field] for field in UNIT_FIELDS) for row in csv.DictReader(handle, delimiter='\t'))
    return {'metric': metric, 'adapter_summary': adapter,
            'unit_counts': [[*fields, count] for fields, count in sorted(units.items())]}


def unit_rows(standard):
    rows = []
    for *fields, count in standard['unit_counts']:
        rows.extend([dict(zip(UNIT_FIELDS, fields))] * count)
    return rows


def structure_fold(mode, body):
    """A library-structure panel of the standard shape, for a layout the standard panel has no words for."""
    return ("<details class='metric-group library-structure-report'><summary>Library structure "
            f"<span class='library-mode'>{html.escape(mode)}</span></summary><div class='library-structure-body'>{body}</div></details>")


def opening(summary, hero_label, assay_label, modality_nav, *, extra_css='', structure=None):
    """Returns the page from its first byte through the library-quality section, and the library scopes."""
    standard = summary['library_metrics']
    metric, adapter, rows = dict(standard['metric']), standard['adapter_summary'], unit_rows(standard)
    metric['scope_id'], metric['scope_name'] = 'total', 'Total library'
    metric['scope_unit_fraction'] = 1.0 if metric['library_units'] else None
    scopes = [metric] + metric.get('sub_libraries', [])
    ranges = assay_reference_ranges({}, metric['assay'])
    sample = html.escape(summary['sample'])
    mark = image_uri(MARK.read_bytes())
    version = html.escape(analysis_label(summary['analysis_provenance'], report_version=RELEASE_VERSION))
    species = summary['metrics'].get('species_composition') or {}
    species_html = ''
    if species.get('status') == 'complete':
        species_html = render_species(species, {s['scope_id']: s.get('scope_name', s['scope_id']) for s in scopes[1:]})
    composition = render_sublibrary_composition(metric)
    nav = ([('sublibrary-composition', 'Sublibraries')] if composition else [])
    nav += ([('species-composition', 'Species')] if species_html else []) + [
        ('sequencing', 'Sequencing'), ('library-shape', 'Library quality')] + list(modality_nav)
    settings = metric.get('metric_settings') or metric_profile()
    minimum = max(settings.get('minimum_raw_reads', 0), (ranges.get('raw_reads') or {}).get('min') or 0)
    low_data = ''
    if metric['raw_reads'] < minimum:
        low_data = (f"<div class='report-alert' role='note'><strong>Too few reads to interpret.</strong> This library has "
                    f"{metric['raw_reads']:,} raw molecules; at least {minimum:,} are needed. Percentages, profiles and "
                    "screens below rest on very few reads and can change completely with more sequencing.</div>")
    pairing = metric.get('index_pairing', {})
    share = ['scope_unit_fraction'] if metric.get('sub_libraries') else []
    headline = {'library_rows': True} if LIBRARY_ROWS else {}
    key_metrics = share + [key for key in KEY_METRICS if not (LIBRARY_ROWS and key == 'adapter_dimer_call')]
    all_metrics = [key for key in share + ALL_METRICS
                   if key not in key_metrics and not (LIBRARY_ROWS and key == 'adapter_dimer_call')]
    if structure is None:
        structure = library_structure_html(metric, adapter, rows)
    page = f"""<!doctype html><html lang='en'><head><meta charset='utf-8'><meta name='viewport' content='width=device-width,initial-scale=1'><title>{sample} · ONT-LibQC</title>{favicon(mark)}<style id="report-base-style">{REPORT_CSS}</style><style>{extra_css}{VISUAL_CSS}</style></head><body>
{brand_bar(mark)}
<header class='report-hero'><h1 class='sample-name'>{sample}</h1><div class='hero-meta'><span>{html.escape(hero_label)}</span><span>{html.escape(summary['assembly'])}</span><span>{metric['raw_reads']:,} raw molecules</span><span class="report-version" title="Report release and original analysis date">{version}</span></div></header>
<nav class='report-nav' aria-label='Report sections'>{''.join(f"<a href='#{anchor}'>{html.escape(label)}</a>" for anchor, label in nav)}</nav>
{low_data}{traffic_overview_html(scopes, ranges, metric['assay'])}
{composition}
{species_html}
<section class='report-section' id='sequencing'><h2>ONT sequencing</h2>{scoped_table_html(scopes, ONT_KEYS, ranges, **headline)}</section>
<section class='report-section' id='library-shape'><h2>Library quality</h2>{identity_panel_html(dict(metric, assay=assay_label), pairing, detected_index_pairs(pairing), rows)}
{structure}
<div id='library-key-metrics'>{scoped_table_html(scopes, key_metrics, ranges, **headline)}</div>
<details class='metric-group' id='library-extra-metrics'><summary>All structure and index metrics</summary>{scoped_table_html(scopes, all_metrics, ranges)}</details>
{reference_notes_html()}
<details><summary>Size and adapter interpretation</summary><p>The 120–170 bp raw-size window is supportive only. Dimer-like units have a ≤{fmt(metric.get('adapter_dimer_max_bp'))}-bp central gap. Unreconstructed template matches remain candidates; resolved 11–50 bp inserts are retained.</p></details>
</section>
"""
    return page, scopes


def finish(page, scopes, summary, sections):
    """Use the same report body and sublibrary controls in all single-cell workflows."""
    from scrna_library_report import naming_assets
    body = '<main class="sc-report">' + ''.join(sections) + '</main>'
    return close(page + body + naming_assets(summary), scopes)


def close(page, scopes):
    """Finish a page begun by ``opening``: library colours in tables, metric tooltips and the PDF export."""
    return add_pdf_export(page + table_label_script(scopes[1:]) + REPORT_TOOLTIP_SCRIPT + '</body></html>')
