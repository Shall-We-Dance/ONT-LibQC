"""Mixed pools must preserve physical libraries and isolate downstream references."""
import gzip
import json
from pathlib import Path
import tempfile
import unittest

from ont_portal.catalog import job_config, public_catalog
from ont_portal.mixed_genomes import choose, plan, route, selection_rows, split_reads
from ont_portal.schema import Options
from test_rna_beta import make_catalog


class MixedGenomes(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.refs = ['synthetic', 'other']
        self.catalog = make_catalog(self.root)
        self.catalog['references']['other'] = dict(self.catalog['references']['synthetic'], assembly='other')
        self.public = public_catalog(self.catalog)

    def options(self, **changes):
        values = dict(reference='synthetic', mixed_references=self.refs, sample='Pool', assay='chromatin')
        return Options(**(values | changes)).check_catalog(self.public)

    def test_validate_all_references_and_reject_incompatible_overrides(self):
        for changes in (dict(mixed_references=['synthetic']), dict(mixed_references=['synthetic'] * 2),
                        dict(mixed_references=['synthetic', 'missing']), dict(reference='other'),
                        dict(assay='scrna'), dict(mapper='bowtie2'), dict(custom_regions=True),
                        dict(primary_chromosomes=['chr1']), dict(assay='rnaseq', pirna_lengths='24-30')):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                self.options(**changes)
        self.public['references'][1]['ready'] = False
        with self.assertRaises(ValueError):
            self.options()

    def test_assembly_specific_configuration(self):
        for assay, mapper in [('rnaseq', 'starlong'), ('chromatin', 'bowtie2'), ('microc', 'bwa-mem2')]:
            cfg, _ = job_config(self.options(assay=assay), self.catalog, self.root, 2)
            self.assertEqual(list(cfg['species_composition']['indexes']), self.refs)
            self.assertEqual(cfg['references']['other']['assembly'], 'other')
            self.assertEqual([c['mapper'] for c in cfg['mixed_references'].values()], [mapper] * 2)
        cfg, _ = job_config(self.options(mixed_references=[]), self.catalog, self.root, 1)
        self.assertNotIn('mixed_references', cfg)
        self.assertEqual(list(cfg['references']), ['synthetic'])

    def test_majority_counts_confident_votes_only(self):
        for refs in (['A', 'B', 'C'], ['C', 'B', 'A']):
            self.assertEqual(choose({'A': 4}, refs), (None, 'Low support'))
            self.assertEqual(choose({'A': 5, 'B': 5}, refs), (None, 'No majority'))
            self.assertEqual(choose({'A': 6, 'B': 5, 'C': 2}, refs), (None, 'No majority'))
            self.assertEqual(choose({'A': 5, 'B': 4, 'No confident match': 12}, refs), ('A', 'Selected'))

    def test_unindexed_units_split_only_on_confident_calls(self):
        calls = [dict(species=ref, unit_id=str(i)) for i, ref in enumerate(['A'] * 5 + ['B', ''])]
        rows, groups = plan({'index_pairing': {'pairs': []}},
                            {'rows': [dict(scope='Total inserts', counts={'A': 5, 'B': 1})]}, ['A', 'B'], calls)
        self.assertEqual(rows, [])
        self.assertEqual(dict(groups), {'A': dict(pairs=[], units=['0', '1', '2', '3', '4'])})

    def test_indexed_pool_routes_whole_libraries_and_keeps_original_ids(self):
        cfg, _ = job_config(self.options(), self.catalog, self.root, 1)
        qc = self.root / '.work/qc'
        (qc / 'adapters').mkdir(parents=True)
        (qc / 'species_composition').mkdir()
        pairs = [dict(scope_id=sid, name=sid, i5=seq, i7='TTTT', unit_ids=[f'r{i}|u{j}' for i in range(6)])
                 for j, (sid, seq) in enumerate([('lib01', 'AAAA'), ('lib02', 'CCCC'), ('lib03', 'GGGG')], 1)]
        summary = dict(index_pairing=dict(pairs=pairs), raw=dict(count=6), library_units=18, complete_reads=6)
        (qc / 'adapters/Pool.summary.json').write_text(json.dumps(summary))
        screen = dict(rows=[dict(scope='Total inserts', n=18, counts={'other': 6, 'synthetic': 5}),
                            dict(scope='lib01', n=6, counts={'other': 6}),
                            dict(scope='lib02', n=6, counts={'synthetic': 5, 'No confident match': 1}),
                            dict(scope='lib03', n=6, counts={'No confident match': 6})])
        (qc / 'species_composition/Pool.json').write_text(json.dumps(screen))
        (qc / 'species_composition/Pool.units.tsv.gz').write_bytes(gzip.compress(b''))
        reads = b''.join(f'@r{i}\nACGT\n+\nIIII\n'.encode() for i in range(6))
        (self.root / 'input.fastq.gz').write_bytes(gzip.compress(reads))
        route(self.root, cfg, 'Pool')
        self.assertEqual(set(cfg['samples']), {'Pool_synthetic', 'Pool_other'})
        for key, sid, suffix in [('synthetic', 'lib02', '2'), ('other', 'lib01', '1')]:
            self.assertEqual(cfg['samples']['Pool_' + key]['reference'], key)
            self.assertEqual(gzip.decompress((self.root / f'routed_{key}.fastq.gz').read_bytes()), reads)
            group = json.loads((self.root / f'{key}.units.json').read_text())
            self.assertEqual(group['pairs'][0]['scope_id'], sid)
            self.assertEqual(group['units'], [f'r{i}|u{suffix}' for i in range(6)])
        info = json.loads((self.root / 'routing.json').read_text())
        self.assertIsNone(info['rows'][2]['reference'])

    def test_index_residual_is_visible_but_does_not_choose_a_genome(self):
        total = dict(n=20, counts={'A': 9, 'B': 9, 'No confident match': 2})
        indexed = dict(screened=10, counts={'A': 9, 'No confident match': 1})
        rows = list(selection_rows(total, [indexed]))
        self.assertEqual(rows[-1]['status'], 'Unassigned')
        self.assertEqual(rows[-1]['screened'], 10)
        self.assertEqual(rows[-1]['counts']['B'], 9)
        self.assertNotIn('reference', rows[-1])
        self.assertEqual(len(list(selection_rows(total, []))), 1)
        self.assertEqual(len(list(selection_rows(total, [dict(screened=20, counts=total['counts'])]))), 2)

    def test_missing_read_fails_closed(self):
        (self.root / 'input.fastq.gz').write_bytes(gzip.compress(b''))
        with self.assertRaises(ValueError):
            split_reads(self.root, {'synthetic': {'units': ['missing|u1']}})

    def test_no_call_report_is_a_portable_bundle(self):
        import sys
        from unittest.mock import patch
        from ont_portal.mixed_genomes import finish_report
        from ont_portal.report_entry import direct_report

        overview = dict(sample='Pool', references=self.refs, reports={}, rows=[],
                        total=dict(n=3, counts={'other': 3}), raw_reads=5, complete_reads=3, units=3)
        (self.root / 'routing.json').write_text(json.dumps(overview))
        report = self.root / 'report'
        scripts = Path(__file__).resolve().parents[2] / 'workflow/scripts'
        with patch.object(sys, 'path', [str(scripts), *sys.path]):
            from report_bundle import validate
            finish_report(self.root, report)
            entry = direct_report(report, 'Pool')
            self.assertEqual(validate(report)['sample_reports'], 1)
        page = (report / entry).read_text()
        self.assertIn('3 units left unassigned', page)
        self.assertNotIn('Pool_other.html', page)
        self.assertEqual(json.loads((report / 'manifest.json').read_text())['samples'], [])

    def test_one_pool_page_preserves_names_references_and_pool_denominators(self):
        import sys
        from unittest.mock import patch
        from ont_portal.mixed_genomes import finish_report
        from ont_portal.sublibrary_names import scope_catalog, annotate_page

        report = self.root / 'report'
        for folder in ('samples', 'data/metrics', 'assets'):
            (report / folder).mkdir(parents=True)
        (report / 'data/resolved_config.json').write_text('{}')
        (report / 'manifest.json').write_text('{}')
        (report / 'downloads.html').write_text('<ul></ul>')
        pool = dict(sample='Pool', references=self.refs, reports={}, rows=[], raw_reads=100,
                    units=80, total=dict(n=80, counts={'synthetic': 40, 'other': 40}))
        for sid, ref in zip(('lib01', 'lib02'), self.refs):
            child = 'Pool_' + ref
            pool['reports'][ref] = dict(sample=child, units=40)
            pool['rows'].append(dict(scope=sid, name=sid, reference=ref, screened=40,
                                     i5='AAAA', i7='TTTT', units=40, counts={ref: 40}))
            scope = dict(scope_id=sid, library_units=40, raw_reads=35, complete_reads=35,
                         scope_unit_fraction=1, complete_read_rate=1)
            (report / f'data/metrics/{child}.json').write_text(json.dumps(
                dict(assay='chromatin', sub_libraries=[scope])))
            (report / f'samples/{child}.html').write_text(
                f'<details class="profile-detail" data-scope="{sid}"><summary>{sid}</summary>'
                f'<div>Chart for {sid}</div></details>')
        (self.root / 'routing.json').write_text(json.dumps(pool))
        scripts = Path(__file__).resolve().parents[2] / 'workflow/scripts'
        with patch.object(sys, 'path', [str(scripts), *sys.path]), \
             patch('report_profiles.render_profiles_card', return_value='') as profiles:
            finish_report(self.root, report)
        self.assertEqual(profiles.call_args.args[2][1:], ['<div>Chart for lib01</div>', '<div>Chart for lib02</div>'])
        self.assertEqual([p.name for p in (report / 'samples').glob('*.html')], ['Pool.html'])
        page = (report / 'samples/Pool.html').read_text()
        for label in ('lib01 · synthetic', 'lib02 · other', '50.0%', '35.0%'):
            self.assertIn(label, page)
        catalog = scope_catalog(report, 'Pool')
        self.assertIn('Control', annotate_page(page, catalog, {'lib01': 'Control'}))

    def test_one_bed_selector_uses_only_assigned_scopes_and_their_assemblies(self):
        import sys
        from unittest.mock import patch
        scripts = Path(__file__).resolve().parents[2] / 'workflow/scripts'
        with patch.object(sys, 'path', [str(scripts), *sys.path]):
            from report_mixed import custom_regions
            groups, labels = {}, {}
            for index, ref in enumerate(self.refs, 1):
                sid = f'lib{index:02}'
                labels[sid] = f'{sid} · {ref}'
                payload = dict(sizes={'chr1': index * 100}, primary=['chr1'], parameters={},
                               scopes={'total': {}, sid: {'records': []}})
                panel = f"<script id='custom-payload' type='application/json'>{json.dumps(payload)}</script>"
                groups[ref] = dict(parts={'custom-regions': panel}, sources={sid: sid})
            html = custom_regions('Pool', groups, labels)
        self.assertEqual(html.count("id='custom-scope'"), 1)
        self.assertNotIn("value='total'", html)
        data = json.loads(html.split("type='application/json'>")[1].split('</script>')[0])
        self.assertEqual(list(data['scopes']), list(labels))
        for index, sid in enumerate(labels, 1):
            ref = data['scopes'][sid]['reference']
            self.assertEqual(data['assemblies'][ref]['sizes']['chr1'], index * 100)
