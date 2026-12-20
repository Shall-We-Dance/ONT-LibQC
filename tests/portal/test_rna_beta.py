"""RNA admission must select a validated spliced mapper and reserve its RAM."""
import copy
import gzip
import json
import os
from pathlib import Path
import tempfile
import unittest

from fastapi.testclient import TestClient
from ont_portal.app import create_app
from ont_portal.catalog import job_config, public_catalog
from ont_portal.schema import Options, schema_payload
from ont_portal.mappers import resolve_mapper
from ont_portal.settings import Settings
from ont_portal.star_resources import STAR_FILES, GIB, star_ready
from ont_portal.worker import Worker


def make_catalog(root):
    for name, text in [('genome.fa', '>chr1\nACGT\n'), ('genes.gtf', 'chr1\ttest\texon\t1\t4\t.\t+\t.\tgene_id "g";\n'), ('sizes', 'chr1\t4\n')]:
        (root / name).write_text(text)
    for part in ('1', '2', '3', '4', 'rev.1', 'rev.2'):
        (root / ('bt.' + part + '.bt2')).touch()
    for part in ('0123', 'amb', 'ann', 'bwt.2bit.64', 'pac'):
        (root / ('bwa.' + part)).touch()
    index = root / 'star'; index.mkdir()
    for name in STAR_FILES:
        (index / name).write_text('synthetic-index\n')
    (index / 'genomeParameters.txt').write_text('versionGenome 2.7.4a\ngenomeSAsparseD 4\ngenomeSAindexNbases 2\n')
    marker = dict(star_version='2.7.11b', parameters=dict(genomeSAsparseD=4, genomeSAindexNbases=2),
                  index_files={name: (index / name).stat().st_size for name in STAR_FILES}, star_alignment_memory_bytes=4*GIB)
    (index / 'ontlibqc-star-index.json').write_text(json.dumps(marker))
    ref = dict(fasta=str(root/'genome.fa'), annotation=str(root/'genes.gtf'), chrom_sizes=str(root/'sizes'),
               bowtie2_index=str(root/'bt'), bwa_mem2_index=str(root/'bwa'), star_index=str(index),
               primary_chromosomes=['chr1'], assembly='synthetic')
    return {'references': {'synthetic': ref}}


class RnaBetaTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(); self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name); self.catalog = make_catalog(self.root)
        self.ref = self.catalog['references']['synthetic']

    def options(self, assay='rnaseq', **values):
        return Options(sample='Synthetic', reference='synthetic', assay=assay, **values)

    def test_small_rna_resources_mount_for_any_rna_seq_reference(self):
        repeats, mature = self.root / 'genome.fa.out.gz', self.root / 'mature.fa'
        repeats.write_bytes(b'')
        mature.write_text('>hsa-miR-1\nUGGAAUGUAAAGAAGUAUGUAU\n')
        self.ref.update(repeatmasker=str(repeats), assembly='hg38', small_rna_mirbase_species='hsa', small_rna_pirna=False)
        self.catalog['small_rna'] = {'mirbase_mature': str(mature)}
        for mode in ('auto', 'on', 'off'):
            options = self.options(small_rna=mode).check_catalog(public_catalog(self.catalog))
            cfg, mounts = job_config(options, self.catalog, self.root, 1)
            ref = cfg['references']['synthetic']
            self.assertEqual('repeatmasker' in ref, mode != 'off')
            if mode != 'off':
                self.assertEqual(mounts.exact[ref['repeatmasker']], repeats)
                self.assertEqual(mounts.exact[ref['mirbase_mature']], mature)
                self.assertTrue(ref['repeatmasker'].endswith('.out.gz'))
                self.assertEqual(ref['small_rna_mirbase_species'], 'hsa')
                self.assertIs(ref['small_rna_pirna'], False)

    def test_small_rna_uses_dedicated_table_before_legacy_repeatmasker(self):
        table = self.root / 'host.out.gz'
        table.touch()
        self.ref.update(small_rna_repeatmasker=str(table), repeatmasker='single-cell.rmsk.gz')
        cfg, mounts = job_config(self.options().check_catalog(public_catalog(self.catalog)), self.catalog, self.root, 1)
        dest = cfg['references']['synthetic']['repeatmasker']
        self.assertEqual(mounts.exact[dest], table)

    def test_short_mapper_is_independent_of_main_alignment(self):
        for mode in ('bowtie2', 'starlong'):
            opts = self.options(small_rna_mapper=mode).check_catalog(public_catalog(self.catalog))
            cfg, _ = job_config(opts, self.catalog, self.root, 1)
            self.assertEqual(cfg['samples']['Synthetic']['small_rna_mapper'], mode)
            self.assertEqual(cfg['samples']['Synthetic']['mapper'], 'starlong')
        with self.assertRaises(ValueError):
            self.options(small_rna_mapper='invalid')
        for values in (dict(assay='chromatin'), dict(small_rna='off')):
            with self.assertRaises(ValueError):
                self.options(small_rna_mapper='starlong', **values).check_catalog(public_catalog(self.catalog))

    def test_small_rna_length_options(self):
        catalog = public_catalog(self.catalog)
        options = self.options(pirna_lengths='24-29', sirna_lengths='20,22').check_catalog(catalog)
        cfg, _ = job_config(options, self.catalog, self.root, 1)
        self.assertEqual(cfg['samples']['Synthetic']['pirna_lengths'], '24-29')
        self.assertEqual(cfg['samples']['Synthetic']['sirna_lengths'], '20,22')
        for args in [dict(pirna_lengths='20-26'), dict(sirna_lengths='17'),
                     dict(small_rna='off', sirna_lengths='21'), dict(pirna_lengths='32-24')]:
            with self.assertRaises(ValueError):
                self.options(**args).check_catalog(catalog)

    def test_species_and_rna_options_reach_workflow(self):
        options = self.options().check_catalog(public_catalog(self.catalog))
        for mode in ('on', 'off', 'auto', True, False):
            self.ref['small_rna_pirna'] = mode
            for indexes in ({}, {'synthetic': self.ref['bowtie2_index']}):
                self.catalog['species_composition'] = dict(indexes=indexes, random_match_rate=0.003)
                cfg, _ = job_config(options, self.catalog, self.root, 1)
                self.assertEqual(cfg['species_composition']['random_match_rate'], 0.003)
                self.assertEqual(cfg['references']['synthetic']['small_rna_pirna'], mode)
        self.ref['small_rna_pirna'] = 'invalid'
        with self.assertRaisesRegex(ValueError, 'small_rna_pirna'):
            job_config(options, self.catalog, self.root, 1)
        self.catalog['species_composition']['random_match_rate'] = 1.1
        with self.assertRaisesRegex(ValueError, 'random_match_rate'):
            job_config(options, self.catalog, self.root, 1)

    def test_screens_default_on_with_panels_and_respect_opt_out(self):
        public = public_catalog(self.catalog)
        public['references'][0].update(mycoplasma=True, spike_in=True)
        for assay in ('chromatin', 'microc', 'rnaseq'):
            options = self.options(assay).check_catalog(public)
            self.assertTrue(options.mycoplasma)
            self.assertTrue(options.spike_in)
            self.assertFalse(options.declared_spike_in)
            disabled = self.options(assay, mycoplasma=False, spike_in=False).check_catalog(public)
            self.assertFalse(disabled.mycoplasma)
            self.assertFalse(disabled.spike_in)
        configured = copy.deepcopy(self.catalog)
        configured['references']['synthetic'].update(mycoplasma_index=str(self.root/'bt'),
            spike_in={'combined_bowtie2_index':str(self.root/'bt'), 'mode':'configured', 'target_contig_regex':'^spike_'})
        enabled = self.options().check_catalog(public_catalog(configured))
        cfg, _ = job_config(enabled, configured, self.root, 2)
        self.assertTrue(cfg['mycoplasma_screen']['enabled'])
        self.assertTrue(cfg['spike_in']['enabled'])
        unavailable = self.options().check_catalog(public_catalog(self.catalog))
        self.assertFalse(unavailable.mycoplasma)
        self.assertFalse(unavailable.spike_in)
        with self.assertRaisesRegex(ValueError, 'Mycoplasma reference is unavailable'):
            self.options(mycoplasma=True).check_catalog(public_catalog(self.catalog))
        with self.assertRaisesRegex(ValueError, 'Spike-in reference is unavailable'):
            self.options(spike_in=True).check_catalog(public_catalog(self.catalog))

    def test_single_cell_requires_its_own_resources_and_supported_settings(self):
        public = public_catalog(self.catalog)
        row = public['references'][0]
        self.assertTrue(row['rna_ready'])
        with self.assertRaisesRegex(ValueError, 'scRNA-seq .*unavailable'):
            self.options('scrna').check_catalog(public)
        row.update(scrna_ready=True, mycoplasma=True, spike_in=True)
        accepted = self.options('scrna', params={'mapq': 30}).check_catalog(public)
        self.assertFalse(accepted.mycoplasma)
        self.assertFalse(accepted.spike_in)
        self.assertEqual(resolve_mapper(accepted.mapper, accepted.assay, row), 'starlong')
        self.assertEqual(Options(**accepted.model_dump()).check_catalog(public), accepted)
        for settings in ({'mapper': 'bowtie2'}, {'mycoplasma': True}, {'spike_in': True},
                         {'custom_regions': True}, {'declared_spike_in': True},
                         {'library_structure': {'mode': 'custom'}}, {'params': {'minimum_raw_reads': 1}},
                         {'qc_reference_ranges': {'raw_reads': None}}, {'screen_minimum_reads': 40}):
            with self.subTest(settings=settings), self.assertRaises(ValueError):
                self.options('scrna', **settings).check_catalog(public)

    def test_production_microc_fallback_is_preserved(self):
        self.assertEqual(resolve_mapper('auto', 'microc', {'mappers': ['bowtie2', 'bwa-mem'], 'microc_mapper': 'bwa-mem'}), 'bwa-mem')
        self.assertEqual(resolve_mapper('auto', 'microc', {'mappers': ['bwa-mem', 'bwa-mem2']}), 'bwa-mem2')
        self.assertEqual(resolve_mapper('auto', 'microc', {'mappers': ['bwa-mem2'], 'microc_mapper': 'bwa-mem'}), 'bwa-mem')

    def test_ready_catalog_offers_one_rna_assay(self):
        public = public_catalog(self.catalog); row = public['references'][0]
        self.assertTrue(row['ready']); self.assertTrue(row['rna_ready'])
        self.assertEqual(row['assays'], ['chromatin', 'microc', 'rnaseq'])
        self.assertNotIn(str(self.root), json.dumps(public))
        self.assertEqual([a['id'] for a in schema_payload()['assays']], ['chromatin', 'microc', 'rnaseq', 'scrna'])
        for assay in ('rnaseq', 'chromatin', 'microc'):
            self.options(assay).check_catalog(public)
        for assay in ('clip', 'clipseq', 'eclip', 'iclip', 'seclip'):
            with self.assertRaises(ValueError):
                self.options(assay)
        for options in [dict(assay='chromatin', motif_analysis='on'), dict(assay='microc', small_rna='off'),
                        dict(motif_analysis='invalid')]:
            with self.assertRaises(ValueError):
                self.options(**options).check_catalog(public)
        with self.assertRaisesRegex(ValueError, 'Mapper is unavailable'):
            self.options(mapper='bowtie2').check_catalog(public)
        with self.assertRaisesRegex(ValueError, 'Mapper is unavailable'):
            self.options('chromatin', mapper='starlong').check_catalog(public)

    def test_missing_or_stale_index_blocks_only_rna(self):
        (Path(self.ref['star_index'])/'SA').write_text('truncated')
        public = public_catalog(self.catalog)
        self.assertFalse(public['references'][0]['rna_ready'])
        self.options('chromatin').check_catalog(public)
        with self.assertRaisesRegex(ValueError, 'RNA beta is unavailable'):
            self.options().check_catalog(public)

    def test_wrong_version_sparse_layout_and_missing_marker_are_rejected(self):
        directory = Path(self.ref['star_index']); path = directory/'ontlibqc-star-index.json'
        original = json.loads(path.read_text())
        for mutation in ({'star_version': '2.7.10a'}, {'parameters': {'genomeSAsparseD': 1, 'genomeSAindexNbases': 2}}, {'index_files': {}}):
            path.write_text(json.dumps(original | mutation)); self.assertFalse(star_ready(directory))
        path.unlink(); self.assertFalse(star_ready(directory))

    def test_rna_reference_does_not_require_dna_mapper_indexes(self):
        self.ref.pop('bowtie2_index'); self.ref.pop('bwa_mem2_index')
        public = public_catalog(self.catalog)
        self.assertFalse(public['references'][0]['ready']); self.assertTrue(public['references'][0]['rna_ready'])
        self.options().check_catalog(public)
        with self.assertRaisesRegex(ValueError, 'Reference is unavailable'):
            self.options('chromatin').check_catalog(public)

    def test_rna_job_mounts_index_and_preserves_explicit_overrides(self):
        for mode in ('auto', 'on', 'off'):
            cfg, mounts = job_config(self.options(motif_analysis=mode).check_catalog(public_catalog(self.catalog)), self.catalog, self.root, 2)
            self.assertEqual(cfg['samples']['Synthetic']['motif_analysis'], mode)
            self.assertEqual(cfg['samples']['Synthetic']['small_rna'], 'auto')
            self.assertEqual(cfg['samples']['Synthetic']['mapper'], 'starlong')
            self.assertEqual(cfg['samples']['Synthetic']['type'], 'rnaseq')
            self.assertTrue(cfg['references']['synthetic']['star_index'].startswith('/refs/'))
            self.assertFalse(cfg['spike_in']['enabled']); self.assertFalse(cfg['mycoplasma_screen']['enabled'])
            for metric in ('primary_mapping_rate', 'usable_fragment_rate', 'mitochondrial_fraction'):
                self.assertIsNone(cfg['qc_reference_ranges'][metric])
            self.assertTrue(all('readonly' in arg for arg in mounts.arguments() if arg != '--mount'))
        cfg, _ = job_config(self.options(qc_reference_ranges={'primary_mapping_rate': {'min': .4}}).check_catalog(public_catalog(self.catalog)), self.catalog, self.root, 2)
        self.assertEqual(cfg['qc_reference_ranges']['primary_mapping_rate']['min'], .4)
        cfg, _ = job_config(self.options('chromatin').check_catalog(public_catalog(self.catalog)), self.catalog, self.root, 2)
        self.assertEqual(cfg['samples']['Synthetic']['mapper'], 'bowtie2')
        self.assertEqual(cfg['qc_reference_ranges']['mitochondrial_fraction']['max'], .2)

    def test_compute_bridge_imports_an_admitted_single_cell_upload(self):
        from ont_portal.remote_bridge import Bridge
        from ont_portal.store import Store
        bridge = Bridge.__new__(Bridge)
        bridge.state = self.root
        bridge.store = Store(self.root)
        bridge.public = public_catalog(self.catalog)
        bridge.public['references'][0]['scrna_ready'] = True
        bridge.cfg = dict(max_upload_bytes=1000, max_pending=5, max_reserved_bytes=10**8, min_free_bytes=0)
        with bridge.store.connect() as c:
            c.execute('CREATE TABLE remote_jobs (id TEXT PRIMARY KEY)')
        options = self.options('scrna').check_catalog(bridge.public)
        row = dict(id='a' * 32, client='test', options=options.model_dump_json(), filename='synthetic.fq',
                   email='', expected_bytes=20, expires=2000000000, bed_ready=0)
        self.assertTrue(bridge.reserve(row))
        self.assertTrue(bridge.reserve(row))
        with self.assertRaises(ValueError):
            bridge.reserve(row | {'id': 'b' * 32, 'filename': '../bad.fq'})

    def test_resource_budget_cannot_be_reduced_below_index_requirement(self):
        worker = Worker.__new__(Worker); worker.memory='2g'; worker.cfg={'max_memory':'8g'}; worker.catalog=self.catalog
        self.assertEqual(worker.memory_for(self.options()), 4*GIB)
        self.ref['star_alignment_memory_bytes'] = 6*GIB
        self.assertEqual(worker.memory_for(self.options(motif_analysis='on')), 6*GIB)
        worker.cfg['max_memory']='5g'
        with self.assertRaisesRegex(ValueError, 'memory budget'):
            worker.memory_for(self.options())
        self.ref['star_alignment_memory_bytes'] = -1
        with self.assertRaisesRegex(ValueError, 'Invalid STAR'):
            worker.memory_for(self.options())

    def test_api_acceptance_keeps_private_access_and_data_policy(self):
        settings = Settings(state=self.root/'state', public_url='https://testserver', allowed_hosts=['testserver'],
                            secret='test-only-'*8, submission_key='', public_catalog=public_catalog(self.catalog), min_free_bytes=0)
        settings.public_catalog['references'][0]['scrna_ready'] = True
        app=create_app(settings); app.state.store.heartbeat()
        with TestClient(app, base_url='https://testserver', headers={'X-Portal-Request':'1'}) as client:
            for assay in ('rnaseq', 'scrna'):
                payload={'filename':'synthetic.fastq','size':32,'consent':True,'data_policy_acknowledged':True,
                         'options':{'sample':'Synthetic','reference':'synthetic','assay':assay}}
                response=client.post('/api/jobs', json=payload)
                self.assertEqual(response.status_code, 201, response.text)
                job=response.json(); saved=json.loads(app.state.store.get(job['id'])['options'])
                self.assertEqual(saved['assay'], assay); self.assertEqual(saved['mapper'], 'auto')
                self.assertEqual(client.get('/api/jobs/'+job['id']).status_code, 404)
                self.assertEqual(client.get('/api/jobs/'+job['id'],headers={'Authorization':'Bearer '+job['token']}).status_code, 200)
                payload['data_policy_acknowledged']=False
                self.assertEqual(client.post('/api/jobs',json=payload).status_code, 422)


class RnaBetaBrowserTests(unittest.TestCase):
    def test_form_beta_defaults_availability_and_dna_restore(self):
        try:
            from playwright.sync_api import sync_playwright
        except ImportError:
            self.skipTest('Install Playwright to run the RNA portal browser acceptance test')
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary); source=Path(__file__).resolve().parents[2]/'portal/static'
            catalog=public_catalog(make_catalog(root)) | schema_payload() | dict(max_files=8,max_upload_bytes=1000000,
                max_expanded_bytes=2000000,max_reads=100000,retention_days=7,mail_enabled=False,worker_online=True,
                submission_key_required=False,pipeline_url='https://github.com/Shall-We-Dance/ONT-LibQC')
            unavailable=copy.deepcopy(catalog['references'][0]); unavailable.update(id='dna_only',label='DNA only',rna_ready=False,
                assays=['chromatin','microc'],mappers=['bowtie2','bwa-mem2'])
            catalog['references'].append(unavailable)
            ready = catalog['references'][0]
            ready.update(mycoplasma=True, spike_in=True, scrna_ready=True)
            ready['assays'].append('scrna')
            errors=[]
            with sync_playwright() as playwright:
                # Use a downloaded browser through Playwright's normal installation path.
                engine = os.environ.get('ONT_TEST_BROWSER', 'chromium')
                executable = os.environ.get('PLAYWRIGHT_CHROMIUM_EXECUTABLE' if engine == 'chromium' else 'ONT_WEBKIT_EXECUTABLE')
                browser = getattr(playwright, engine).launch(headless=True, **({'executable_path': executable} if executable else {}))
                try:
                    page=browser.new_page(); page.on('pageerror', lambda error: errors.append(str(error)))
                    summaries={}; authorizations=[]
                    def serve(route):
                        from urllib.parse import urlsplit
                        path=urlsplit(route.request.url).path
                        if path=='/api/catalog': route.fulfill(json=catalog)
                        elif path in summaries:
                            authorizations.append((path, route.request.headers.get('authorization')))
                            route.fulfill(json=summaries[path])
                        else:
                            target=source/('index.html' if path=='/' else path.removeprefix('/static/'))
                            if target.is_file(): route.fulfill(path=target)
                            else: route.fulfill(status=404,body='')
                    page.route('**/*', serve); page.goto('http://portal.test/')
                    with page.expect_file_chooser() as choosing:
                        page.get_by_text('browse files', exact=True).click()
                    chooser = choosing.value
                    # Native file dialogs can disable .fastq.gz when filtering compound suffixes.
                    self.assertIsNone(chooser.element.get_attribute('accept'))
                    chooser.set_files({'name': 'synthetic.fastq.gz', 'mimeType': 'application/gzip',
                                       'buffer': gzip.compress(b'@synthetic\nACGT\n+\nIIII\n')})
                    self.assertTrue(page.evaluate("Boolean(filenameProblem('archive.tar.gz'))"))
                    page.get_by_label('Reference genomeRequired', exact=True).select_option('synthetic')
                    page.get_by_label('Library assayRequired', exact=True).select_option('rnaseq')
                    result=page.evaluate('optionsFor(files[0])')
                    self.assertEqual(result['assay'], 'rnaseq'); self.assertEqual(result['mapper'], 'auto')
                    self.assertTrue(result['mycoplasma']); self.assertTrue(result['spike_in'])
                    self.assertIsNone(result['qc_reference_ranges']['mitochondrial_fraction'])
                    menu = page.get_by_label('Library assayRequired', exact=True)
                    self.assertEqual(menu.locator('option[value="clip"]').count(), 0)
                    self.assertIn('RNA · RNA-seq / CLIP-seq / small RNA-seq', menu.inner_text())
                    for key in ('rnaseq', 'scrna'):
                        self.assertTrue(menu.locator(f'option[value="{key}"]').inner_text().endswith('(Beta)'))
                    self.assertNotIn('small_rna_mapper', result)
                    self.assertEqual(result['motif_analysis'], 'auto')
                    self.assertEqual(result['small_rna'], 'auto')
                    page.get_by_text('Advanced settings', exact=True).first.click()
                    aligner = page.get_by_label('Small RNA aligner', exact=True)
                    self.assertEqual(aligner.input_value(), 'bowtie2')
                    aligner.select_option('starlong')
                    self.assertEqual(page.evaluate('optionsFor(files[0]).small_rna_mapper'), 'starlong')
                    page.get_by_label('Sequence motif analysis', exact=True).select_option('on')
                    self.assertEqual(page.get_by_label('Alignment method').locator('option').all_text_contents(), ['Default · STARlong','STARlong'])
                    page.evaluate("files[0].piSize.value='24–30'; files[0].siSize.value='20, 22'")
                    custom = page.evaluate('optionsFor(files[0])')
                    self.assertEqual(custom['pirna_lengths'], '24-30')
                    self.assertEqual(custom['sirna_lengths'], '20,22')
                    page.evaluate('files[0].myco.input.click(); files[0].spike.input.click()')
                    page.get_by_label('Small RNA screening', exact=True).select_option('off')
                    self.assertTrue(aligner.is_disabled())
                    self.assertNotIn('small_rna_mapper', page.evaluate('optionsFor(files[0])'))
                    self.assertTrue(page.get_by_label('piRNA (nt)', exact=True).is_hidden())
                    self.assertEqual(page.evaluate('optionsFor(files[0]).motif_analysis'), 'on')
                    self.assertEqual(page.evaluate('optionsFor(files[0]).small_rna'), 'off')
                    self.assertFalse(page.evaluate('optionsFor(files[0]).mycoplasma'))
                    self.assertFalse(page.evaluate('optionsFor(files[0]).spike_in'))
                    self.assertEqual(page.evaluate('optionsFor(files[0]).assay'), 'rnaseq')
                    self.assertNotIn('pirna_lengths', page.evaluate('optionsFor(files[0])'))
                    assay_field = page.get_by_label('Library assayRequired', exact=True)
                    preview = page.locator('#report-assay-summary')
                    self.assertIn('CLIP motifs', preview.inner_text())
                    assay_field.select_option('scrna')
                    self.assertIn('barcode recovery', preview.inner_text())
                    self.assertTrue(page.get_by_text('Only scRNA-seq is available for this reference.', exact=False).is_visible())
                    self.assertTrue(page.get_by_label('Mycoplasma screen').is_hidden())
                    self.assertTrue(page.get_by_label('Alignment method').is_disabled())
                    # Invalid inactive settings cannot block the native HTML form.
                    page.evaluate("files[0].pairs.value = 'unfinished'; files[0].chromosomes.value = 'old'")
                    self.assertEqual(page.evaluate('optionsFor(files[0])'), {
                        'assay': 'scrna', 'reference': 'synthetic', 'sample': 'synthetic'})
                    page.evaluate("files[0].pairs.value = ''; files[0].chromosomes.value = ''")
                    assay_field.select_option('chromatin')
                    self.assertTrue(page.get_by_label('Mycoplasma screen').is_visible())
                    restored=page.evaluate('optionsFor(files[0])')
                    self.assertNotIn('motif_analysis', restored)
                    self.assertNotIn('small_rna', restored)
                    self.assertTrue(restored['mycoplasma']); self.assertTrue(restored['spike_in'])
                    self.assertEqual(restored['qc_reference_ranges']['mitochondrial_fraction']['max'], .2)
                    ref_field = page.get_by_label('Reference genomeRequired', exact=True)
                    ref_field.select_option('mixed:auto')
                    candidates = page.locator('.genome-choices input')
                    candidates.first.check()
                    self.assertTrue(page.evaluate("""() => {
                        try { optionsFor(files[0]); } catch (e) { return e.message.includes('at least two'); }
                        return false;
                    }"""))
                    candidates.nth(1).check()
                    mixed = page.evaluate('optionsFor(files[0])')
                    self.assertEqual(mixed['mixed_references'], ['synthetic', 'dna_only'])
                    self.assertEqual(mixed['mapper'], 'auto')
                    self.assertTrue(assay_field.locator('option[value="rnaseq"]').is_disabled())
                    self.assertTrue(assay_field.locator('option[value="scrna"]').is_disabled())
                    self.assertTrue(page.get_by_label('Include custom BED regions').is_disabled())
                    ref_field.select_option('dna_only')
                    self.assertNotIn('mixed_references', page.evaluate('optionsFor(files[0])'))
                    self.assertTrue(page.get_by_label('Include custom BED regions').is_enabled())
                    self.assertTrue(page.get_by_label('Library assayRequired', exact=True).locator('option[value="rnaseq"]').is_disabled())
                    self.assertTrue(assay_field.locator('option[value="scrna"]').is_disabled())
                    self.assertFalse(page.evaluate("assayAvailable({rna_ready:true}, 'scrna')"))
                    self.assertEqual(errors, [])
                    genes={f'g{i}':i for i in range(1,31)}
                    jobs=[]
                    for i, sample in enumerate(('SyntheticA','SyntheticB','OtherAnnotation'),1):
                        jid=f'{i:032x}'; token=f'{i:064x}'
                        counts={gene:count*i for gene,count in genes.items()}
                        summaries[f'/reports/{jid}/data/rna/{sample}/summary.json']={
                            'schema_version':1,'sample':sample,'assay':'rnaseq','assembly':'synthetic',
                            'annotation':{'sha256':('a' if i<3 else 'b')*64},
                            'scopes':{'total':{'gene_assigned_units':sum(counts.values()),'gene_counts':counts}}}
                        jobs.append({'id':jid,'token':token,'job':{'id':jid,'sample':sample,'assay':'rnaseq','reference':'synthetic',
                            'status':'succeeded','expires':4102444800,'mail_status':'disabled','filename':sample+'.fastq'}})
                    page.evaluate('(jobs) => { tasks=jobs; renderTasks(); }', jobs)
                    self.assertEqual(page.locator('#rna-consistency').count(), 0)
                    self.assertEqual(page.evaluate('typeof window.RnaConsistency'), 'undefined')
                    self.assertEqual(authorizations, [])
                    self.assertEqual(errors, [])
                finally:
                    browser.close()


if __name__=='__main__':
    unittest.main(verbosity=2)
