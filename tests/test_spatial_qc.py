import argparse
import gzip
import random
import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'workflow' / 'scripts'))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import sc_layouts
import spatial_qc
from library_sequences import rc
from scrna_chemistry import Unit
from sc_fixtures import library_metrics
from scrna_qc import molecule_summary
from spatial_report import chemistry, map_sections, render

rng = random.Random(41)
UMI = 'ACGTATCCAGGT'
CDNA = 'CGCACCTCAAGGACTCCGATGCGACTACTAGCACGAGGACTGC'


def dna(n):
    return ''.join(rng.choice('ACGT') for _ in range(n))


def hex_table(columns=24, rows=20):
    """A small array numbered like Visium: neighbours in a row differ by 2, adjacent rows are offset by 1."""
    return {dna(16): (float(x), float(y)) for y in range(1, rows + 1) for x in range(1 + (y - 1) % 2, columns + 1, 2)}


TABLE = hex_table()
OTHER = hex_table()
KIT = sc_layouts.Kit('array-a', 'Test array A', 'test', 'B16 U12 T', grid='hex')
KITS = {'array-a': (KIT, sc_layouts.parse_layout(KIT.layout), TABLE),
        'array-b': (sc_layouts.Kit('array-b', 'Test array B', 'test', 'B16 U12 T', grid='hex'),
                    sc_layouts.parse_layout('B16 U12 T'), OTHER)}
BARCODES = sorted(TABLE)


def unit(i, barcode=None, scope='lib01'):
    seq = (barcode or BARCODES[i % len(BARCODES)]) + UMI + 'T' * 12 + CDNA
    return Unit(f'u{i}', f'read{i}', scope, seq, 'I' * len(seq))


class TestLayoutCall(unittest.TestCase):
    def test_array_is_called_from_barcodes_at_the_read_1_start(self):
        with tempfile.TemporaryDirectory() as t:
            cdna = Path(t) / 'cdna.fq.gz'
            group = [unit(i) for i in range(40)]
            scopes, tagged = spatial_qc.make_queries(group, KITS, cdna)
            call = scopes['lib01']
            self.assertEqual((call['status'], call['kit']), ('identified', 'array-a'))
            self.assertEqual(call['evidence']['array-a']['supported_units'], 40)
            self.assertEqual(call['evidence']['array-b']['exact_barcode_units'], 0)
            self.assertEqual(call['funnel']['cdna'], 40)
            self.assertEqual({t['barcode'] for t in tagged.values()}, set(BARCODES[:40]))
            with gzip.open(cdna, 'rt') as handle:
                self.assertEqual(handle.read().split('\n')[1], CDNA)

    def test_barcodes_at_the_wrong_end_or_from_no_array_are_not_called(self):
        with tempfile.TemporaryDirectory() as t:
            cdna = Path(t) / 'cdna.fq.gz'
            flipped = [Unit(u.name, u.parent, u.scope, rc(u.seq), u.qual) for u in (unit(i) for i in range(40))]
            scopes, tagged = spatial_qc.make_queries(flipped, KITS, cdna)
            self.assertEqual((scopes['lib01']['status'], len(tagged)), ('unresolved', 0))
            self.assertEqual(scopes['lib01']['evidence']['array-a']['control_exact'], 40)
            random_units = [unit(i, dna(16)) for i in range(40)]
            self.assertIsNone(spatial_qc.make_queries(random_units, KITS, cdna)[0]['lib01']['kit'])
            self.assertEqual(spatial_qc.make_queries([unit(i) for i in range(5)], KITS, cdna)[0]['lib01']['status'],
                             'insufficient_evidence')

    def test_one_low_quality_barcode_error_is_corrected_and_unassigned_reads_are_not_counted(self):
        with tempfile.TemporaryDirectory() as t:
            cdna = Path(t) / 'cdna.fq.gz'
            group = [unit(i) for i in range(40)]
            damaged = unit(100)
            first = 'A' if damaged.seq[0] != 'A' else 'C'
            group.append(Unit('damaged', 'read100', 'lib01', first + damaged.seq[1:], '#' + damaged.qual[1:]))
            group += [unit(200 + i, scope='unassigned') for i in range(20)]
            scopes, tagged = spatial_qc.make_queries(group, KITS, cdna)
            self.assertEqual(scopes['lib01']['funnel']['barcode_corrected'], 1)
            self.assertEqual(tagged['damaged']['barcode'], BARCODES[100 % len(BARCODES)])
            self.assertFalse(any(v['countable'] for v in tagged.values() if v['scope_id'] == 'unassigned'))
            with self.assertRaises(ValueError):
                spatial_qc.make_queries(group + [unit(900, scope='lib02')], KITS, cdna, single_capture=True)

    def test_invalid_position_and_unusable_layout(self):
        with tempfile.TemporaryDirectory() as t:
            path = Path(t) / 'positions.tsv'
            for text, layout in [('ACGT nan 2', 'B4 U8 T'), ('ACGT 0 1', 'B5 U8 T'), ('ACGT 0 1', 'B4 T')]:
                path.write_text(text)
                with self.assertRaises(ValueError):
                    spatial_qc.load_kits(argparse.Namespace(layout=layout, barcode_positions=path, kit_name=None, barcodes=None))

    def test_custom_layout_needs_its_positions(self):
        with self.assertRaises(ValueError):
            spatial_qc.load_kits(argparse.Namespace(layout='B14 U9 T', barcode_positions=None, kit_name=None, barcodes=None))
        with tempfile.TemporaryDirectory() as t:
            path = Path(t) / 'beads.tsv'
            path.write_text('barcode\tx\ty\n' + ''.join(f'{dna(14)}\t{rng.random() * 3000:.1f}\t{rng.random() * 3000:.1f}\n' for _ in range(500)))
            kits = spatial_qc.load_kits(argparse.Namespace(layout='B8 L:TCTTCAGCGTTCCCGAGA B6 U9 T', barcode_positions=path,
                                                           kit_name='Bead array', barcodes=None))
            kit, tokens, table = kits['custom']
            self.assertEqual((kit.label, sc_layouts.barcode_length(tokens), len(table)), ('Bead array', 14, 500))
            self.assertEqual(list(kits), ['custom'])
            # With a barcode directory, the built-in arrays are tested beside the custom one.
            for built_in in sc_layouts.SPATIAL_KITS:
                (Path(t) / built_in.resource).write_text(''.join(f'{dna(16)}\t{i}\t{i}\n' for i in range(30)))
            from unittest import mock
            import sc_barcode_sets
            with mock.patch.object(sc_barcode_sets, 'verified', lambda directory, name: Path(directory) / name):
                both = spatial_qc.load_kits(argparse.Namespace(layout='B14 U9 T', barcode_positions=path, kit_name=None,
                                                               barcodes=Path(t)))
            self.assertEqual(list(both), [k.key for k in sc_layouts.SPATIAL_KITS] + ['custom'])
        with self.assertRaises(ValueError):
            spatial_qc.load_kits(argparse.Namespace(layout=None, barcode_positions=None, kit_name=None, barcodes=None))


class TestSpatialPattern(unittest.TestCase):
    def test_hexagonal_neighbours_and_square_bins(self):
        layout = spatial_qc.layout_points(KIT, TABLE)
        self.assertEqual((layout['level'], len(layout['points'])), ('spot', len(TABLE)))
        degree = Counter()
        for a, b in layout['edges']:
            degree[a] += 1
            degree[b] += 1
        self.assertEqual(max(degree.values()), 6)
        self.assertGreater(Counter(degree.values())[6], len(TABLE) // 2)
        beads = {dna(14): (rng.random() * 1000, rng.random() * 800) for _ in range(6000)}
        binned = spatial_qc.layout_points(sc_layouts.Kit('custom', 'Beads', 'custom', 'B14 U9 T'), beads)
        self.assertEqual(binned['level'], 'bin')
        self.assertEqual(sum(len(members) for members in binned['members']), 6000)
        self.assertTrue(1500 < len(binned['members']) <= 2800)

    def test_a_tissue_shaped_signal_is_told_from_scattered_reads(self):
        centre = (12.0, 10.0)
        inside = [b for b, (x, y) in TABLE.items() if (x - centre[0]) ** 2 / 4 + (y - centre[1]) ** 2 < 30]
        tissue = Counter({b: rng.randrange(3, 12) for b in inside})
        summary = spatial_qc.spatial_summary(KIT, TABLE, tissue, tissue)
        self.assertEqual(summary['positions_with_reads'], len(inside))
        self.assertGreater(summary['autocorrelation']['z'], 5)
        self.assertGreater(summary['autocorrelation']['i'], .5)
        self.assertTrue(.5 * len(inside) < summary['effective_positions']['estimate'] < 1.2 * len(inside))
        self.assertLess(summary['positions_holding_half_the_reads'], len(inside))
        scattered = Counter()
        for n in tissue.values():
            scattered[rng.choice(BARCODES)] += n
        shuffled = spatial_qc.spatial_summary(KIT, TABLE, scattered, scattered)
        self.assertLess(abs(shuffled['autocorrelation']['z']), 3)
        self.assertIsNone(spatial_qc.spatial_summary(KIT, TABLE, Counter(), Counter())['autocorrelation'])

    def test_report_sections_describe_the_layout_and_the_map(self):
        with tempfile.TemporaryDirectory() as t:
            group = [unit(i) for i in range(120)]
            scopes, tagged = spatial_qc.make_queries(group, KITS, Path(t) / 'cdna.fq.gz')
        metrics, _ = molecule_summary([], tagged, scopes)
        reads = Counter(v['barcode'] for v in tagged.values())
        metrics['spatial'] = {'lib01': spatial_qc.spatial_summary(KIT, TABLE, reads, Counter())}
        data = {'sample': 'Slide <A&B>', 'assembly': 'mm39', 'raw_reads': 130, 'reconstructed_parents': 120,
                'non_dimer_units': 120, 'scopes': scopes, 'analysis_provenance': {'pipeline_version': 'dev', 'pipeline_build': 'test'},
                'metrics': metrics, 'mapq': 20, 'annotation': None, 'single_capture': False, 'parse_well_map_sha256': None,
                'assay_label': 'Spatial transcriptomics',
                'library_metrics': library_metrics('rnaseq', 'truseq', (('lib01', 'AGTGTTACCT', 'GTAACATGCG'),), 130),
                'kits': {key: {'label': kit.label, 'layout': kit.layout, 'positions': len(table), 'source': ''}
                         for key, (kit, _, table) in KITS.items()}}
        page = render(data)
        from spatial_report import capture_map
        d = metrics['spatial']['lib01']
        self.assertIsNone(spatial_qc.morans_i([3] * 15, [(i, i + 1) for i in range(14)]))
        auto = dict(d['autocorrelation'], z=-4.)
        self.assertIn('more dissimilar', capture_map(data, dict(d, autocorrelation=auto)))
        self.assertIn('Inconclusive', capture_map(data, dict(d, autocorrelation=dict(auto, z=0))))
        for text in ('Slide &lt;A&amp;B&gt;', '<span>Spatial transcriptomics · Beta</span>',
                     'Test array A', 'id="spatial"', 'Qualified cDNA per spot', 'Spatial barcode'):
            self.assertIn(text, page)
        # The page opens like the standard sample report; the scRNA-style header and library panels are not drawn.
        order = ["<h1 class='sample-name'>", "<nav class='report-nav'", "<div class='traffic-grid",
                 "id='sequencing'><h2>ONT sequencing</h2>", "id='library-shape'><h2>Library quality</h2>",
                 '<strong>Spatial transcriptomics</strong>', 'id="chemistry"', 'id="spatial"']
        positions = [page.index(text) for text in order]
        self.assertEqual(positions, sorted(positions))
        self.assertIn("<a href='#library-shape'>Library quality</a><a href='#chemistry'>Barcode layout</a>"
                      "<a href='#spatial'>Spatial map</a>", page)
        self.assertNotIn('id="library-quality"', page)
        self.assertNotIn('<dl class="sc-overview">', page)
        self.assertNotIn('Chemistry detection', page)
        self.assertNotIn('Cell recovery', page)
        self.assertIn('120 of 120 non-dimer units match this layout', chemistry(data, lambda headers, rows: ''))
        self.assertEqual(len(list(map_sections(data))), 1)
        # Two sample indexes are two sections: each gets its own map.
        two = dict(data, metrics=dict(metrics, spatial={'lib01': metrics['spatial']['lib01'], 'lib02': metrics['spatial']['lib01']}))
        (_, content, _), = map_sections(two)
        self.assertEqual(content.count('Qualified cDNA per spot</h3>'), 2)
        self.assertIn('<details open><summary>lib01</summary>', content)
        unresolved = dict(data, scopes={'lib01': dict(scopes['lib01'], kit=None, status='unresolved')}, metrics=dict(metrics, spatial={}))
        self.assertIn('No supported spatial barcode layout was found', render(unresolved))


if __name__ == '__main__':
    unittest.main()
