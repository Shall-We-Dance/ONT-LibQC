"""The report keeps one layout for a few sublibraries and switches to another for many."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'workflow/scripts'))
import report_metrics as metrics
from report_palette import SUBLIBRARY_COLORS, WIDE_SCOPES, scope_color
from report_profiles import size_comparison
from report_render import screening_html
from report_refresh import refresh_library_tables
from report_spike_matrix import spike_matrix_html
from report_sublibrary import render_sublibrary_composition
from species_composition import AMBIG, NONE, render as render_species


def scope(i, **extra):
    """One sublibrary with passing technical metrics; ``i`` = 0 is the whole sample."""
    name = 'total' if i == 0 else f'lib{i:02d}'
    record = dict(scope_id=name, scope_name='Total library' if i == 0 else f'sample_{i}', raw_reads=2500, library_units=2500,
                  sequencing_yield_call='pass', adapter_dimer_rate=.01, primary_mapping_rate=.9, complete_read_rate=.9,
                  mycoplasma_status='NOT_DETECTED_AT_THIS_DEPTH', mycoplasma_screened_reads=2000, mycoplasma_qualifying_reads=0,
                  mycoplasma_qualifying_loci=0, mycoplasma_qualifying_fraction=0.0)
    record.update(extra)
    return record


def scopes(count, **extra):
    return [scope(0)] + [scope(i, **extra) for i in range(1, count + 1)]


class ScalingTests(unittest.TestCase):
    def test_status_is_a_card_per_scope_until_there_are_many(self):
        few = metrics.traffic_overview_html(scopes(WIDE_SCOPES))
        self.assertEqual(few.count("<section class='scope-card'>"), WIDE_SCOPES + 1)
        self.assertNotIn('traffic-summary', few)
        self.assertIn('traffic-single', metrics.traffic_overview_html(scopes(0)))
        libraries = scopes(9)
        libraries[4].update(sequencing_yield_call='inconclusive_low_yield', raw_reads=100, library_units=100)
        libraries[5].update(adapter_dimer_rate=.5)
        many = metrics.traffic_overview_html(libraries)
        # The whole sample keeps its card; the sublibraries are tallied, problems first.
        self.assertEqual(many.count("<section class='scope-card'>"), 2)
        self.assertIn('<h3>9 sublibraries</h3>', many)
        self.assertIn("<span class='light amber'></span>1 low depth</span><span class='traffic-count'><span class='light green'></span>8 pass", many)
        self.assertIn("<span class='light red'></span>1 fail", many)
        # Every sublibrary is still listed, folded.
        self.assertEqual(many.count("<tr><th scope='row'>sample_"), 9)
        self.assertIn('<details class=\'traffic-all\'>', many)

    def test_summary_tables_list_even_a_few_sublibraries_as_rows(self):
        for count in (0, 1, 4, WIDE_SCOPES + 1):
            with self.subTest(count=count):
                table = metrics.scoped_table_html(scopes(count), ['raw_reads'], {}, library_rows=True)
                if not count:
                    self.assertIn("class='qc-metrics qc-single'", table)
                    continue
                self.assertIn("class='qc-matrix'", table)
                self.assertEqual(table.count("<th scope='row'>sample_"), count)
                self.assertIn("class='matrix-total'", table)
                self.assertIn("class='matrix-reference'", table)

    def test_metric_tables_put_many_libraries_on_rows(self):
        keys = ['raw_reads', 'sequencing_yield_call', 'complete_read_rate']
        few = metrics.scoped_table_html(scopes(WIDE_SCOPES), keys, {})
        self.assertIn("class='qc-metrics'", few)
        self.assertEqual(few.count('<tr>'), 1 + len(keys))
        self.assertIn("class='qc-metrics qc-single'", metrics.scoped_table_html(scopes(0), keys, {}))
        wide = metrics.scoped_table_html(scopes(WIDE_SCOPES + 1), keys, {})
        self.assertIn("class='qc-matrix'", wide)
        self.assertNotIn('qc-metrics', wide)
        self.assertIn(">Yield QC&#160;", wide)
        self.assertIn("ONT sequencing QC —", wide)
        self.assertIn(">Reconstruction&#160;", wide)
        # One row per scope with the whole sample first, the reference values as the footer.
        self.assertEqual(wide.count("<th scope='row'>sample_"), WIDE_SCOPES + 1)
        self.assertIn("<tr class='matrix-total'><th scope='row'>Total library</th>", wide)
        self.assertIn("<tfoot><tr class='matrix-reference'><th scope='row'>Reference</th>", wide)
        # Only the column headings are keyboard stops, and the repeated cell note moves to the heading.
        self.assertEqual(wide.count("tabindex='0'"), 1 + len(keys) + len(keys))
        self.assertEqual(wide.count('share of all reads'), 1)
        self.assertEqual(metrics.scoped_table_html(scopes(2), keys, {}).count('share of all reads'), 2)
        # Extra leading rows become leading columns.
        leading = [('Counts', lambda item: f"<td>n={item['raw_reads']}</td>")]
        self.assertIn("<th scope='col'>Counts</th>", metrics.scoped_table_html(scopes(8), keys, {}, leading=leading))

    def test_composition_and_size_profiles_keep_one_form_for_any_number_of_libraries(self):
        def metric(count):
            libraries = [dict(scope_id=f'lib{i:02d}', scope_name=f'sample_{i}', library_units=100 + i) for i in range(1, count + 1)]
            return dict(library_units=sum(row['library_units'] for row in libraries) + 50, sub_libraries=libraries)
        for count in (2, len(SUBLIBRARY_COLORS), 16):
            composition = render_sublibrary_composition(metric(count))
            self.assertIn('class="mixture-bar"', composition)
            self.assertIn(scope_color('lib02'), composition)
            series = [dict(id=f'lib{i:02d}', label=f'sample_{i}', color=scope_color(f'lib{i:02d}'),
                           sizes=([0, 100, 2000], [0, 100, 0])) for i in range(1, count + 1)]
            sizes = size_comparison(series)
            # Every library keeps its coloured trace and filled area.
            self.assertEqual(sizes.count('<polygon'), count)
            self.assertEqual(sizes.count('<polyline'), count)
            self.assertIn(scope_color('lib02'), sizes)

    def test_refresh_with_and_without_a_total_row(self):
        records = scopes(2)
        metric = dict(records[0], sub_libraries=records[1:])
        report = screening_html(records, include_spike=False) + screening_html(records, include_spike=True)
        refreshed = refresh_library_tables(report, metric)
        self.assertEqual(refreshed.count("class='matrix-total'"), 1)
        for i in (1, 2):
            self.assertEqual(refreshed.count(f"<th scope='row'>sample_{i}</th>"), 2)

    def test_screens_without_a_signal_fold_for_many_libraries(self):
        clear = screening_html(scopes(8), include_spike=False)
        self.assertIn('No Mycoplasma signal in the total library or in any of 8 sublibraries (2,000 inserts screened)', clear)
        self.assertIn('<details><summary>Screening values for each sublibrary</summary>', clear)
        self.assertNotIn('Spike-in', clear)
        self.assertNotIn('matrix-total', clear)
        self.assertIn('matrix-total', screening_html(scopes(2), include_spike=True))
        self.assertIn('matrix-total', screening_html(scopes(2, mycoplasma_qualifying_reads=1), include_spike=False))
        self.assertIn('matrix-total', screening_html(scopes(2, mycoplasma_status='NOT_CONFIGURED'), include_spike=False))
        # A few libraries, or any signal, keep the table in view.
        self.assertNotIn('screen-clear', screening_html(scopes(3), include_spike=False))
        hit = scopes(8)
        hit[3].update(mycoplasma_qualifying_reads=4)
        self.assertNotIn('screen-clear', screening_html(hit))
        self.assertIn('Spike-in candidate screen', screening_html(hit))

        screen = {'candidates': {'e': {'label': 'Escherichia coli'}, 'y': {'label': 'Saccharomyces cerevisiae'}}}
        libraries = [dict(scope_id=f'lib{i:02d}', spike_in_screened_reads=100, spike_in_species_counts={'e': 0, 'y': 0}) for i in range(1, 9)]
        quiet = spike_matrix_html(screen, libraries, 's')
        self.assertIn('No candidate signal in any of 8 sublibraries. Screened: E. coli, S. cerevisiae.', quiet)
        self.assertIn('<details><summary>All 8 sublibraries</summary>', quiet)
        libraries[2]['spike_in_species_counts']['e'] = 5
        flagged = spike_matrix_html(screen, libraries, 's')
        self.assertIn('<strong>1 of 8 sublibraries</strong> have a candidate signal.', flagged)
        # The flagged library shows above the fold and again in the full table.
        self.assertEqual(flagged.count('>lib03</th>'), 2)
        self.assertEqual(flagged.count('>lib01</th>'), 1)
        self.assertNotIn('<details>', spike_matrix_html(screen, libraries[:3], 's'))

    def test_species_rows_use_report_names_and_grow_downwards(self):
        def data(count):
            return dict(panel=['hg38', 'mm39'], reference='hg38', rows=[
                dict(scope=f'lib{i:02d}', n=4, counts={'hg38': 2, 'mm39': 1, AMBIG: 1, NONE: 0}, windows={}) for i in range(1, count + 1)])
        named = render_species(data(2), {'lib01': 'Control & co'})
        self.assertIn("<span class='mixture-label'>Control &amp; co</span>", named)
        self.assertIn("n = 4</span>", named)
        self.assertIn("--library-color:", named)
        self.assertIn("<th scope='col'>Control &amp; co</th>", named)
        self.assertIn("<span class='mixture-label'>lib02</span>", named)
        tall = render_species(data(WIDE_SCOPES + 1))
        self.assertIn("<th scope='col'>Library</th><th scope='col'>Screened</th><th scope='col'>Human (expected)</th>", tall)
        self.assertEqual(tall.count("<tr><th scope='row'>lib"), WIDE_SCOPES + 1)


if __name__ == '__main__':
    unittest.main()
