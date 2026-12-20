import gzip
import hashlib
import io
import random
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'workflow' / 'scripts'))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import sc_barcode_sets
import sc_barcodes
import sc_layouts
import scatac_qc
from library_sequences import NEX_R1, NEX_R2, P5, P7, rc
from library_structure import normalize_structure
from report_provenance import capture_analysis
from sc_fixtures import library_metrics
from scatac_report import render

rng = random.Random(31)
SPACER = 'CGCGTCTG'


def dna(n):
    return ''.join(rng.choice('ACGT') for _ in range(n))


CELLS = [dna(16) for _ in range(40)]


def molecule(cell, spacer='', insert=None, i7='AAACGGCG'):
    return P5 + cell + spacer + NEX_R1 + (insert or dna(180)) + rc(NEX_R2) + i7 + rc(P7)


class BarcodeLists:
    """Stand-in for the checksum-pinned lists: Multiome holds CELLS, plain ATAC holds other barcodes."""

    def __enter__(self):
        self.directory = tempfile.TemporaryDirectory()
        root = Path(self.directory.name)
        for name, values in (('atac_737K-arc-v1.txt.gz', CELLS), ('737K-cratac-v1.txt.gz', [dna(16) for _ in range(40)])):
            with gzip.open(root / name, 'wt') as handle:
                handle.write('\n'.join(values) + '\n')
        self.patch = mock.patch.object(sc_barcode_sets, 'verified', lambda directory, name: Path(directory) / name)
        self.patch.start()
        return root

    def __exit__(self, *error):
        self.patch.stop()
        self.directory.cleanup()


class TestBarcodeResources(unittest.TestCase):
    def test_only_verified_downloads_replace_resources(self):
        data = b'barcode list'
        entry = dict(url='https://example.invalid/list', sha256=hashlib.sha256(data).hexdigest())
        with tempfile.TemporaryDirectory() as folder, mock.patch.dict(sc_barcode_sets.MANIFEST, {'list': entry}):
            target = Path(folder) / 'list'
            target.write_bytes(b'older')
            with mock.patch('scrna_resources.urlopen', side_effect=[io.BytesIO(b'bad'), io.BytesIO(data)]) as fetch:
                with self.assertRaisesRegex(ValueError, 'checksum'):
                    sc_barcode_sets.prepare(folder, ['list'])
                self.assertEqual(target.read_bytes(), b'older')
                self.assertEqual(list(Path(folder).iterdir()), [target])
                sc_barcode_sets.prepare(folder, ['list'])
                sc_barcode_sets.prepare(folder, ['list'])
                self.assertEqual(target.read_bytes(), data)
                self.assertEqual(fetch.call_count, 2)


class TestLayout(unittest.TestCase):
    def test_probe_reads_the_barcode_position_on_either_strand(self):
        with tempfile.TemporaryDirectory() as t:
            fastq = Path(t) / 'reads.fastq'
            with fastq.open('w') as out:
                for i, cell in enumerate(CELLS):
                    seq = molecule(cell, SPACER)
                    seq = rc(seq) if i % 2 else seq
                    out.write(f'@r{i}\n{seq}\n+\n{"I" * len(seq)}\n')
            reads, gaps = scatac_qc.probe(fastq)
            self.assertEqual(reads, len(CELLS))
            self.assertEqual([gap for _, gap in gaps], [cell + SPACER for cell in CELLS])

    def test_layout_call_follows_the_spacer_the_list_and_the_orientation(self):
        with BarcodeLists() as lists:
            gaps = [(f'r{i}', cell + SPACER) for i, cell in enumerate(CELLS)]
            call = scatac_qc.detect_layout(gaps, lists)
            self.assertEqual((call['status'], call['kit']), ('identified', '10x-multiome-atac'))
            self.assertEqual(call['evidence']['10x-multiome-atac']['listed_orientation'], 'as_read_from_p5')
            self.assertEqual(call['evidence']['10x-atac']['layout_units'], 0)
            self.assertEqual(call['position_lengths'], {24: len(CELLS)})
            flipped = scatac_qc.detect_layout([(read, rc(gap[:16]) + SPACER) for read, gap in gaps], lists)
            self.assertEqual(flipped['evidence']['10x-multiome-atac']['listed_orientation'], 'reverse_complement')
            self.assertEqual(flipped['kit'], '10x-multiome-atac')
            # The same barcodes without the spacer fit the other layout but are not on its list.
            bare = scatac_qc.detect_layout([(read, gap[:16]) for read, gap in gaps], lists)
            self.assertEqual((bare['status'], bare['kit']), ('unresolved', None))
            self.assertEqual(bare['evidence']['10x-atac']['layout_units'], len(CELLS))
            # An ordinary 8-base sample index is no cell barcode.
            ordinary = scatac_qc.detect_layout([(f'r{i}', 'ACGTACGT') for i in range(40)], lists)
            self.assertEqual(ordinary['status'], 'unresolved')
            self.assertEqual(scatac_qc.detect_layout(gaps[:5], lists)['status'], 'insufficient_evidence')

    def test_library_structure_keeps_the_barcode_out_of_the_sample_index(self):
        plain, multiome = (scatac_qc.library_structure(kit) for kit in sc_layouts.ATAC_KITS)
        self.assertEqual(normalize_structure(plain)['umis'], [{'position': 'before_i5', 'length': 16}])
        self.assertNotIn('adapter_i5_sequence', plain)
        self.assertEqual(normalize_structure(multiome)['adapter_i5_sequence'], SPACER + NEX_R1)
        self.assertEqual(multiome['i5_length'], 0)

    def test_decode_corrects_one_base_only_when_unambiguous(self):
        with BarcodeLists() as lists:
            path = lists / 'atac_737K-arc-v1.txt.gz'
            cell = CELLS[0]
            one_off = ('A' if cell[0] != 'A' else 'C') + cell[1:]
            two_off = one_off[:-1] + ('A' if cell[-1] != 'A' else 'C')
            table = scatac_qc.decode([cell, one_off, two_off, 'N' * 16, ''], path, False)
            self.assertEqual((table[cell], table[one_off]), ((cell, 0), (cell, 1)))
            self.assertNotIn(two_off, table)
            self.assertEqual(scatac_qc.decode([rc(cell)], path, True), {cell: (cell, 0)})


class TestFragments(unittest.TestCase):
    def test_barcode_reuse_requires_evidence_across_all_indexes(self):
        units = {i: dict(scope=scope, barcode='ACGT') for i, scope in enumerate('AB')}
        self.assertEqual(len(scatac_qc.barcode_counts(units)[1]), 2)
        self.assertEqual(scatac_qc.barcode_counts(units, True)[1], {'ACGT': 2})
        units = {i: dict(scope=scope, barcode='ACGT') for i, scope in enumerate('AB' * 200)}
        self.assertTrue(scatac_qc.barcode_counts(units)[3])
        units[400] = dict(scope='C', barcode='ACGT')
        _, pooled, share, merged = scatac_qc.barcode_counts(units)
        self.assertFalse(merged)
        self.assertEqual(share['call'], 'unresolved')
        self.assertEqual(len(pooled), 3)

    def test_median_and_overflow(self):
        from scatac_report import size_figure
        sizes = scatac_qc.size_summary([100, 101, 102, 2000])
        self.assertEqual(sizes['median'], 101.5)
        self.assertEqual(sizes['histogram_10bp'][-1], 1)
        self.assertIn('≥1,000', size_figure(sizes).decode())

    def test_no_central_cuts_with_adequate_background_scores_zero(self):
        import numpy as np
        sites = {'chr1': (np.array([5000]), np.array([1]))}
        result = scatac_qc.tss_summary([('chr1', 3001, 3040)] * 30, sites)
        self.assertEqual(result['score'], 0)
        self.assertIsNone(result['relative_error'])

    def test_size_classes_split_at_one_and_two_nucleosomes(self):
        sizes = scatac_qc.size_summary([40, 146, 147, 293, 294, 600, 1500])
        self.assertEqual(sizes['classes'], {'nucleosome_free': 2, 'mononucleosome': 2, 'longer': 3})
        self.assertEqual((sizes['nucleosome_signal'], sizes['median'], sum(sizes['histogram_10bp'])), (1.0, 293, 7))
        self.assertIsNone(scatac_qc.size_summary([200])['nucleosome_signal'])

    def test_repeats_need_the_same_barcode_and_both_ends(self):
        fragments = [('a', 100, 300), ('a', 101, 302), ('a', 100, 320), ('b', 100, 300), ('a', 5000, 5200)]
        self.assertEqual(scatac_qc.repeat_pairs(fragments), 1)
        self.assertEqual(scatac_qc.repeat_pairs([('a', 100, 300)] * 3), 3)

    def test_tss_sites_take_the_most_upstream_start_of_each_gene(self):
        with tempfile.TemporaryDirectory() as t:
            gtf = Path(t) / 'genes.gtf'
            gtf.write_text(
                'chr1\tx\ttranscript\t1001\t2000\t.\t+\t.\tgene_id "A"; transcript_id "A1";\n'
                'chr1\tx\ttranscript\t1201\t2000\t.\t+\t.\tgene_id "A"; transcript_id "A2";\n'
                'chr1\tx\texon\t5000\t6000\t.\t-\t.\tgene_id "B"; transcript_id "B1";\n'
                'chr1\tx\texon\t7000\t7500\t.\t-\t.\tgene_id "B"; transcript_id "B1";\n'
                'chrUn\tx\ttranscript\t1\t500\t.\t+\t.\tgene_id "C"; transcript_id "C1";\n')
            sites = scatac_qc.tss_sites(gtf, {'chr1'})
            self.assertEqual(list(sites), ['chr1'])
            self.assertEqual([list(map(int, values)) for values in sites['chr1']], [[1000, 7499], [1, -1]])

    def test_tss_enrichment_scores_a_pile_up_and_stays_near_one_without_it(self):
        import numpy as np
        positions = np.arange(10000, 4000000, 20000)
        sites = {'chr1': (positions, np.ones(len(positions), dtype=int))}
        flat = [('chr1', start, start + 150) for start in (rng.randrange(0, 4000000) for _ in range(40000))]
        background = scatac_qc.tss_summary(flat, sites)
        self.assertTrue(.8 < background['score'] < 1.25, background['score'])
        self.assertEqual(len(background['profile']), 201)
        piled = flat + [('chr1', tss - 60 + rng.randrange(-15, 15), tss + 60 + rng.randrange(-15, 15))
                        for tss in positions for _ in range(40)]
        enriched = scatac_qc.tss_summary(piled, sites)
        self.assertGreater(enriched['score'], 5)
        self.assertGreater(enriched['fragments_within_1kb'], background['fragments_within_1kb'])
        sparse = scatac_qc.tss_summary(flat[:20], sites)
        self.assertEqual((sparse['score'], sparse['profile']), (None, None))


class TestReport(unittest.TestCase):
    def summary(self, kit):
        cells = Counter({cell: 1 + i % 7 for i, cell in enumerate(CELLS)})
        scopes = {scope: Counter({cell: 2 + (i + shift) % 5 for i, cell in enumerate(CELLS)}) for shift, scope in enumerate(('lib01', 'lib02'))}
        funnel = {'units': 500, 'barcode_read': 470, 'barcode_exact': 400, 'barcode_corrected': 30, 'adapter_dimer': 10,
                  'non_dimer': 490, 'aligned': 480, 'usable': 450, 'primary': 440, 'mitochondrial': 10, 'usable_with_barcode': 400}
        part = {'sizes': scatac_qc.size_summary([90] * 250 + [200] * 150 + [400] * 40),
                'complexity': sc_barcodes.distinct_molecules(400, 0),
                'tss': {'fragments': 440, 'fragments_within_1kb': 180, 'sites': 1000, 'window_cuts': 900, 'flank_cuts': 60,
                        'center_cuts': 120, 'score': 4.2, 'relative_error': .16, 'profile': [1.0] * 100 + [4.2] + [1.0] * 100}}
        metrics = dict(part, funnel=funnel, barcodes=sc_barcodes.summarize(cells), sample_index_sharing=sc_barcodes.sharing(scopes, 50),
                       pooled_as_one_capture=True, species_composition={'status': 'not_configured'},
                       scopes={scope: dict(part, funnel=funnel, barcodes={k: v for k, v in sc_barcodes.summarize(counts).items() if k != 'ranks'})
                               for scope, counts in scopes.items()})
        pairs = [{'scope_id': scope, 'name': scope, 'i5': '', 'i7': i7, 'support_units': 250, 'informative_support': 240,
                  'support_fraction': .5, 'adapter_family_counts': {'custom_nextera': 250}}
                 for scope, i7 in (('lib01', 'AAACGGCG'), ('lib02', 'CCTACCAT'))]
        evidence = {k.key: {'layout_units': 0, 'exact_barcode_units': 0, 'parents': 0, 'distinct_barcodes': 0,
                            'control_exact': 0, 'listed_orientation': 'as_read_from_p5'} for k in sc_layouts.ATAC_KITS}
        if kit:
            evidence[kit].update(layout_units=450, exact_barcode_units=400, parents=400, distinct_barcodes=40)
        return {'sample': 'ATAC <A&B>', 'assembly': 'dm6', 'raw_reads': 510, 'mapq': 20, 'modality': 'scatac',
                'library_metrics': library_metrics(),
                'analysis_provenance': capture_analysis(), 'metrics': metrics,
                'layout': {'status': 'identified' if kit else 'unresolved', 'kit': kit, 'probed_units': 500, 'parents': 500,
                           'evidence': evidence, 'position_lengths': {24: 450, 23: 50}},
                'physical_library': {'library_units': 500, 'adapter_dimer_units': 10,
                                     'sub_libraries': [{'scope_id': p['scope_id'], 'library_units': 250} for p in pairs],
                                     'index_pairing': {'mode': 'multiplexed_library', 'top_pair_fraction': .5,
                                                       'informative_units': 480, 'unassigned_units': 0, 'ambiguous_units': 0,
                                                       'pairs': pairs}}}

    def test_report_names_the_layout_and_pools_one_capture(self):
        page = render(self.summary('10x-multiome-atac'))
        for text in ('ATAC &lt;A&amp;B&gt;', '10x Chromium Multiome ATAC', 'TSS enrichment', 'Effective barcodes',
                     'The sample indexes carry the same cell barcodes', 'id="barcodes"', 'Nucleosome-free'):
            self.assertIn(text, page)

    def test_layout_recovery_and_rank_cutoffs(self):
        page = render(self.summary('10x-multiome-atac'))
        self.assertIn('430 of 500 library units', page)
        self.assertIn('86.0%', page)
        self.assertIn('No match<br><strong>40</strong>8.0%', page)
        self.assertIn('Unreadable<br><strong>30</strong>6.0%', page)
        self.assertIn('Linker <small>8 bp', page)
        self.assertIn('Top 10</span>', page)
        self.assertNotIn('Top 100</span>', page)
        self.assertIn('Central cuts (±50 bp)', page)
        self.assertNotIn('Linker <small>', render(self.summary('10x-atac')))

    def test_report_opens_like_the_standard_sample_report(self):
        page = render(self.summary('10x-multiome-atac'))
        # Hero, navigation, status cards, composition, sequencing and library quality, in the standard order.
        order = ["<h1 class='sample-name'>ATAC &lt;A&amp;B&gt;</h1>", '<span>scATAC-seq · Beta</span>',
                 '<span>510 raw molecules</span>', "<nav class='report-nav'", "<div class='traffic-grid",
                 '<h2>Sublibrary composition</h2>', "id='sequencing'><h2>ONT sequencing</h2>",
                 "id='library-shape'><h2>Library quality</h2>", '<h3>Library identity</h3>', '<strong>scATAC-seq</strong>',
                 "<span class='library-mode'>10x Chromium Multiome ATAC</span>", "id='library-key-metrics'",
                 'id="barcode-layout"', 'id="report-export-script"']
        positions = [page.index(text) for text in order]
        self.assertEqual(positions, sorted(positions))
        self.assertEqual(page.count("<section class='scope-card'>"), 3)  # total library and two sample indexes
        self.assertIn("<a href='#sequencing'>Sequencing</a><a href='#library-shape'>Library quality</a>"
                      "<a href='#barcode-layout'>Barcode layout</a>", page)
        self.assertNotIn('sc-overview', page.split('</style>')[-1])
        # Without a called layout the standard structure panel is kept as it is.
        plain = render(self.summary(None))
        self.assertIn("class='metric-group library-structure-report'", plain)
        self.assertNotIn('Cell barcode</strong>', plain)
        low = self.summary(None)
        low['library_metrics'] = library_metrics(raw_reads=120)
        self.assertIn('Too few reads to interpret', render(low))

    def test_report_without_a_layout_keeps_the_fragment_metrics(self):
        page = render(self.summary(None))
        self.assertIn('No supported cell-barcode layout was found', page)
        self.assertIn('id="fragments"', page)
        self.assertNotIn('id="barcodes"', page)


if __name__ == '__main__':
    unittest.main()
