import sys
import unittest
import tempfile
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'workflow/scripts'))
import rna_report as report
from report_profiles import render_profiles_card

class LayoutTests(unittest.TestCase):
    def test_source_precedence_and_conserved_counts(self):
        base = dict(family='rRNA', mapping_status='unique', region_bases='{"CDS": 12}')
        rows = [dict(base, source_status='assigned', source_taxon=taxon) for taxon in ('Homo sapiens', 'Escherichia coli', 'Homo sapiens,Mus musculus')]
        rows.append(dict(base, mapping_status='unmapped', source_status='unassigned', region_bases='{}'))
        families, regions = report.source_breakdown(rows, 'Homo sapiens')
        self.assertEqual(sum(families['rRNA'].values()), 4)
        self.assertEqual(sum(regions['CDS'].values()), 36)
        self.assertEqual(families['rRNA']['E. coli candidate'], 1)
        self.assertEqual(families['rRNA']['Uncertain / unassigned'], 2)
        self.assertEqual(report.source_category(rows[1], None), 'Uncertain / unassigned')

    def test_species_calls_take_precedence_and_split_no_calls_by_reason(self):
        base = dict(family='piRNA', mapping_status='multimapped', region_bases='{}', source_status='unassigned')
        calls = [('expected', 'dm6', ''), ('other', 'ecoli', ''), ('other', 'mm39', ''), ('ambiguous', '', 'shared_sequence'),
                 ('none', '', 'too_short'), ('none', '', 'too_short'), ('none', '', 'partial_match')]
        rows = [dict(base, species_call=c, species_name=n, species_reason=r) for c, n, r in calls]
        families, _ = report.source_breakdown(rows, 'Drosophila melanogaster')
        self.assertEqual(dict(families['piRNA']), {'Target genome': 1, 'E. coli candidate': 1, 'Other genome candidate': 1,
                                                    'Ambiguous species': 1, 'Too short to place': 2,
                                                    'Only part of the insert matches': 1})
        bars = report.evidence_bars({'piRNA': 7}, 7, families)
        order = [bars.index('title="' + name) for name in ('Target genome', 'Ambiguous species', 'Only part of the insert', 'Too short')]
        self.assertEqual(order, sorted(order))
        html = report.core_figures(dict(units=7, family_counts={'piRNA': 7}, region_bases={}, region_denominator_bases=0,
                                        strand_counts={}, strand_informative_units=0, physical_sense_fraction=None,
                                        profiles={'bias': {'minimum_genes': 20}}, plots={'profiles': 'p.svg'},
                                        splice_denominator_units=0, spliced_units=0, junction_observations=0,
                                        annotated_junction_observations=0), rows, 'data', 'Total')
        legend = html.split('rna-source-legend">')[1].split('</div>')[0]
        self.assertNotIn('No confident match', legend)
        self.assertIn('rna-source-legend rna-reasons', html)
        self.assertNotIn('Uncertain / unassigned', legend)
        self.assertIn('competitive species screen', html)
        self.assertIn('Strand orientation', html)

    def test_other_evidence_fills_in_when_the_species_screen_has_no_call(self):
        none = dict(species_call='none', species_reason='too_divergent')
        # A unique alignment or an rRNA panel hit still counts; the reason shows only when nothing else is known.
        self.assertEqual(report.source_category(dict(none, mapping_status='unique'), None), 'Target genome')
        self.assertEqual(report.source_category(dict(none, mapping_status='unmapped', source_status='assigned',
                                                     source_taxon='Escherichia coli'), 'Homo sapiens'), 'E. coli candidate')
        self.assertEqual(report.source_category(dict(none, mapping_status='multimapped'), None),
                         'Too many differences for its length')
        self.assertEqual(report.source_category(dict(species_call='ambiguous', mapping_status='unique'), None),
                         'Ambiguous species')

    def test_small_rna_libraries_omit_gene_body_panels_and_plain_bars_have_their_own_colour(self):
        metrics = dict(units=7, family_counts={'piRNA': 7}, region_bases={}, region_denominator_bases=0,
                       strand_counts={'sense': 1}, strand_informative_units=1, physical_sense_fraction=1.0,
                       profiles={'bias': {'minimum_genes': 20, 'eligible_terminal_supported_genes': 1}},
                       plots={'profiles': 'p.svg'}, splice_denominator_units=0, spliced_units=0, junction_observations=0,
                       annotated_junction_observations=0)
        full = report.core_figures(metrics, [], 'data', 'Total')
        self.assertIn('1 supported gene;', full)
        self.assertIn('background:' + report.PLAIN_BAR + '" title="Sense: 1"', full)
        small = report.core_figures(metrics, [], 'data', 'Total', small_rna=True)
        for heading in ('Strand orientation', 'Splice evidence', '5′ / 3′ coverage'):
            self.assertIn(heading, full)
            self.assertNotIn('<h4>' + heading, small)
        self.assertIn('<h4>Transcript metaplot', small)
        self.assertIn('data/p.svg', small)
        # A library's small RNA detail sits after the transcript profile.
        ordered = report.core_figures(metrics, [], 'data', 'Total', between='<p id="between"></p>')
        self.assertLess(ordered.index('<h4>RNA regions'), ordered.index('id="between"'))
        self.assertLess(ordered.index('<h4>Transcript metaplot'), ordered.index('id="between"'))
        # Show sparse curves with a warning. Older summaries without the count keep the plot.
        sparse = dict(profiles={'CDS': {'covered_genes': 3}, 'bias': {'minimum_genes': 20}}, plots={'profiles': 'p.svg'})
        self.assertTrue(report.metaplot_too_sparse(sparse))
        self.assertIn('Low coverage', report.metaplot_figure(sparse, 'data', 'x'))
        self.assertIn('data/p.svg', report.metaplot_figure(sparse, 'data', 'x'))
        empty = dict(sparse, profiles={'CDS': {'covered_genes': 0}})
        self.assertNotIn('data/p.svg', report.metaplot_figure(empty, 'data', 'x'))
        self.assertFalse(report.metaplot_too_sparse({'plots': {'profiles': 'p.svg'}}))
        self.assertIn('data/p.svg', report.metaplot_figure({'plots': {'profiles': 'p.svg'}}, 'data', 'x'))
        summary = {'small_rna': {'scopes': {'lib01': {'units': 10, 'screened': 9}, 'lib02': {'units': 10, 'screened': 2}}}}
        self.assertTrue(report.small_rna_library(summary, 'lib01'))
        self.assertFalse(report.small_rna_library(summary, 'lib02'))
        self.assertFalse(report.small_rna_library({}, 'lib01'))
        self.assertEqual(report.FAMILIES[:5], ('rRNA', 'mt-rRNA', 'mt-mRNA', 'tRNA', 'protein_coding'))
        table = report.rna_region_table({'lib01': {'region_bases': {'CDS': 1, 'intron': 3999}, 'region_denominator_bases': 4000}},
                                        ['lib01'], {'lib01': 'lib01'}, {'lib01': '#123456'})
        self.assertIn('RNA region distribution', table)
        self.assertIn('title="1 / 4,000">&lt;0.1%', table)

    def test_many_libraries_use_one_row_per_library(self):
        ids = [f'lib{i:02d}' for i in range(1, 9)]
        scopes = {name: dict(units=10, family_counts={'rRNA': n}) for n, name in enumerate(ids)}
        labels, colors = {name: name for name in ids}, {name: '#123456' for name in ids}
        wide = report.rna_family_comparison(scopes, ids, labels, colors)
        self.assertEqual(wide.count('<table'), 1)
        self.assertIn('class="rna-heat"', wide)
        self.assertEqual(wide.count('<tr><th scope="row">'), len(ids))  # the whole-sample row has its own class
        self.assertIn('style="--share:0.7000" title="7 / 10">70.0%', wide)
        few = report.rna_family_comparison(scopes, ids[:report.WIDE], labels, colors)
        self.assertEqual(few.count('<table'), 1)
        self.assertNotIn('rna-heat', few)
        self.assertEqual(few.count('<th scope="col"><i class="rna-key"'), report.WIDE)

    def test_zero_categories_and_missing_denominator(self):
        text = report.evidence_bars({k:0 for k in report.FAMILIES}, 10)
        for family in report.FAMILIES:
            self.assertIn(family, text)
        self.assertEqual(text.count('>0.0%'), len(report.FAMILIES))
        empty = report.evidence_bars({'Spliced':0}, 0)
        self.assertIn('Not evaluable', empty)
        self.assertNotIn('0.0%', empty)

    def test_scope_overview_uses_local_denominators_and_links(self):
        def metrics(units, bases):
            return dict(units=units, region_denominator_bases=bases, family_counts={'rRNA': 2},
                        region_bases={'CDS': 2}, plots={'profiles': 'profile.svg'})
        scopes = {'total': metrics(20, 50), 'lib01': metrics(4, 10), 'lib02': metrics(4, 0)}
        from report_refresh import Elements
        overview = report.rna_overview_html({'scopes': scopes}, '../data/rna/s', {'lib01': 'A & B', 'lib02': 'lib02'})
        parsed = Elements(overview)
        def cards(cls):
            return [n for n in parsed.elements if cls in n['attrs'].get('class', '').split()]
        # Families lead, regions sit beside them as a table of the same kind, and the metaplots follow.
        (left, right), (lower,) = cards('rna-composition-card'), cards('rna-profile-panels')
        self.assertLess(overview.index('<h3>RNA family distribution'), overview.index('<h3>RNA region distribution'))
        self.assertIs(left['parent'], right['parent'])
        self.assertLessEqual(right['parent']['end'], lower['start'])
        self.assertIn('../data/rna/s/profile.svg', overview)
        self.assertEqual(overview.count(' transcript coverage'), 2)
        self.assertIn('A &amp; B', overview)
        self.assertIn('title="2 / 10">20.0%', overview)
        self.assertIn('title="2 / 0">—', overview)
        # A single library has no comparison: its own card shows the families.
        self.assertNotIn('<section class="rna-composition-card', report.rna_overview_html({'scopes': {'total': metrics(20, 50)}}, '../data/rna/s'))
        # The size card keeps the size profiles only.
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for scope in scopes:
                (folder/f's.{scope}.full_library_profiles.tsv').write_text(
                    'size_bp\tlength_weighted_relative_signal\n0\t0\n100\t100\n2000\t0\n')
            for ids in [('total', 'lib01', 'lib02'), ('total',)]:
                scope_rows = [dict(scope_id=s, scope_name='A & B' if s=='lib01' else s) for s in ids]
                card = render_profiles_card('s', scope_rows, ['<p>Details</p>']*len(ids), folder, folder,
                                            rna_summary={'scopes': scopes}, rna_prefix='../data/rna/s')
                self.assertIn('<h2>Size profiles</h2>', card)
                self.assertIn('virtual_gel.svg', card)
                self.assertNotIn('RNA family distribution', card)

if __name__ == '__main__':
    unittest.main()
