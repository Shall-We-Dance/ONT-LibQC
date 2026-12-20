import random
import sys
import unittest
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'workflow' / 'scripts'))
import sc_barcodes
import sc_layouts

rng = random.Random(23)


def dna(n):
    return ''.join(rng.choice('ACGT') for _ in range(n))


class TestLayouts(unittest.TestCase):
    def test_grammar_accepts_known_kits_and_rejects_malformed_layouts(self):
        for kit in sc_layouts.ATAC_KITS + sc_layouts.SPATIAL_KITS:
            self.assertEqual(sc_layouts.barcode_length(sc_layouts.parse_layout(kit.layout)), 16)
        tokens = sc_layouts.parse_layout('B8 L:TCTTCAGCGTTCCCGAGA B6 U9 T')
        self.assertEqual((sc_layouts.barcode_length(tokens), sc_layouts.umi_length(tokens), sc_layouts.fixed_length(tokens)),
                         (14, 9, 41))
        for bad in ('U12 T', 'B16 T U12', 'B16 U8 U4', 'B16 X', 'B16 L:AC', 'B0'):
            with self.assertRaises(ValueError):
                sc_layouts.parse_layout(bad)

    def test_walk_cuts_parts_and_tolerates_one_linker_indel(self):
        tokens = sc_layouts.parse_layout('B8 L:TCTTCAGCGTTCCCGAGA B6 U9 T')
        first, second, umi, cdna = dna(8), dna(6), 'ACGTACGTA', 'GATTACAGATTACA'
        linker = 'TCTTCAGCGTTCCCGAGA'
        seq = first + linker + second + umi + 'T' * 12 + cdna
        barcode, _, found_umi, _, cut = sc_layouts.walk(tokens, seq)
        self.assertEqual((barcode, found_umi, seq[cut:]), (first + second, umi, cdna))
        shorter = first + linker[:7] + linker[8:] + second + umi + 'T' * 12 + cdna
        self.assertEqual(sc_layouts.walk(tokens, shorter)[0], first + second)
        self.assertIsNone(sc_layouts.walk(tokens, first + dna(18) + second + umi + 'T' * 12))
        self.assertIsNone(sc_layouts.walk(tokens, first + linker + second + umi + 'ACGTTTTT'))

    def test_match_uses_the_list_and_rescues_one_low_quality_base(self):
        tokens = sc_layouts.parse_layout('B16 U12 T')
        barcode, umi = 'ACGTTGCAACGTTGCA', 'AACCGGTTACGT'
        onlist = {barcode}
        seq = barcode + umi + 'T' * 10 + 'GGGCCC'
        tag = sc_layouts.match(tokens, seq, 'I' * len(seq), onlist)
        self.assertEqual((tag.barcode, tag.umi, tag.cut, tag.edits), (barcode, umi, 38, 0))
        wrong = 'T' + seq[1:]
        self.assertIsNone(sc_layouts.match(tokens, wrong, 'I' * len(seq), onlist))
        self.assertIsNone(sc_layouts.match(tokens, wrong, 'I' * len(seq), onlist, rescue=True))  # high-quality base
        rescued = sc_layouts.match(tokens, wrong, '#' + 'I' * (len(seq) - 1), onlist, rescue=True)
        self.assertEqual((rescued.barcode, rescued.edits), (barcode, 1))
        # Two listed neighbours make the correction ambiguous.
        self.assertIsNone(sc_layouts.nearest('TCGTTGCAACGTTGCA', {barcode, 'CCGTTGCAACGTTGCA'}))
        self.assertEqual(sc_layouts.match(tokens, seq, None, None).barcode, barcode)


class TestBarcodeStatistics(unittest.TestCase):
    def test_effective_barcodes_recovers_a_known_population_at_shallow_depth(self):
        for population, depth in ((500, 4000), (20000, 6000)):
            counts = Counter(rng.randrange(population) for _ in range(depth))
            result = sc_barcodes.effective_barcodes(counts.values())
            self.assertTrue(result['low'] < population < result['high'], (population, result))
        # Unequal use lowers it: one barcode with half of the units dominates.
        skewed = Counter(rng.randrange(500) for _ in range(2000))
        skewed['dominant'] = 2000
        self.assertLess(sc_barcodes.effective_barcodes(skewed.values())['estimate'], 5)

    def test_no_repeat_gives_only_a_lower_bound(self):
        result = sc_barcodes.effective_barcodes([1] * 1000)
        self.assertIsNone(result['estimate'])
        self.assertAlmostEqual(result['low'], 1000 * 999 / 2 / sc_barcodes.poisson_upper(0))
        self.assertAlmostEqual(sc_barcodes.poisson_upper(0), 2.97, places=2)
        self.assertEqual(sc_barcodes.effective_barcodes([1])['low'], None)

    def test_sample_indexes_of_one_capture_share_barcodes_and_separate_captures_do_not(self):
        cells = [dna(16) for _ in range(300)]
        other = [dna(16) for _ in range(300)]
        one = {scope: Counter(rng.choice(cells) for _ in range(1500)) for scope in ('lib01', 'lib02', 'lib03')}
        result = sc_barcodes.sharing(one)
        self.assertEqual(result['call'], 'one_capture')
        self.assertTrue(all(.7 < row['ratio'] < 1.3 for row in result['pairs']))
        two = {'lib01': Counter(rng.choice(cells) for _ in range(1500)), 'lib02': Counter(rng.choice(other) for _ in range(1500))}
        self.assertEqual(sc_barcodes.sharing(two)['call'], 'separate_captures')
        self.assertEqual(sc_barcodes.sharing({'lib01': Counter(cells[:50])})['call'], 'not_assessed')
        # Too shallow to tell: far fewer than 10 shared pairs would be expected even for one capture.
        thin = {scope: Counter(dna(16) for _ in range(250)) for scope in ('lib01', 'lib02')}
        self.assertEqual(sc_barcodes.sharing(thin)['call'], 'unresolved')

    def test_library_size_from_repeats(self):
        molecules = 200000
        draws = Counter(rng.randrange(molecules) for _ in range(8000))
        pairs = sum(n * (n - 1) // 2 for n in draws.values())
        result = sc_barcodes.distinct_molecules(8000, pairs)
        self.assertTrue(.6 * molecules < result['estimate'] < 1.6 * molecules)
        self.assertLess(result['low'], molecules)
        none = sc_barcodes.distinct_molecules(8000, 0)
        self.assertIsNone(none['estimate'])
        self.assertAlmostEqual(none['low'], 8000 * 7999 / 2 / sc_barcodes.poisson_upper(0))

    def test_summary_counts(self):
        summary = sc_barcodes.summarize(Counter({'a': 5, 'b': 1, 'c': 1}))
        self.assertEqual((summary['units'], summary['barcodes'], summary['singleton_barcodes'], summary['ranks']),
                         (7, 3, 2, [5, 1, 1]))
        per_scope, pooled = sc_barcodes.count_by([('lib01', 'a'), ('lib02', 'a'), ('lib01', 'b')])
        self.assertEqual((per_scope['lib01']['a'], pooled['a'], len(per_scope)), (1, 2, 2))


if __name__ == '__main__':
    unittest.main()
