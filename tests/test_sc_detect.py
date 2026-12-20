import copy
import random
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'workflow' / 'scripts'))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import sc_calls
import sc_detect
import sc_detect_report
import sc_layouts
from scrna_chemistry import LABELS, Unit
from test_scrna_qc import REF, X, detect, fixture

rng = random.Random(53)


def dna(n):
    return ''.join(rng.choice('ACGT') for _ in range(n))


def units(n, barcodes=12, first=0):
    """found-style evidence: n units of n reads, spread over a few barcodes."""
    return {f'u{i}': (f'r{i}', f'bc{i % barcodes}') for i in range(first, first + n)}


class TestCallRule(unittest.TestCase):
    def call(self, found, parents=100, **more):
        supported, evidence = sc_calls.settle(found, parents, **more)
        return sc_calls.status(supported, parents), {kit: e['verdict'] for kit, e in evidence.items()}

    def test_one_kit_needs_reads_barcodes_share_and_a_clean_control(self):
        self.assertEqual(self.call({'a': units(40)}), (('identified', 'a'), {'a': 'supported'}))
        self.assertEqual(self.call({'a': units(4)})[1], {'a': 'few_reads'})
        self.assertEqual(self.call({'a': units(40, barcodes=2)})[1], {'a': 'few_reads'})
        self.assertEqual(self.call({'a': units(40)}, parents=1000)[1], {'a': 'few_reads'})
        self.assertEqual(self.call({'a': units(40)}, controls={'a': 20})[1], {'a': 'control'})
        self.assertEqual(self.call({'a': {}}, parents=5), (('insufficient_evidence', None), {'a': 'absent'}))
        # The layout is there, with not one barcode on the list.
        self.assertEqual(self.call({'a': {}}, layout_units={'a': 60})[1], {'a': 'unlisted'})
        self.assertEqual(self.call({'a': {}}, layout_units={'a': 3})[1], {'a': 'absent'})
        # Two reads of one ONT read are one piece of evidence.
        same_read = {f'u{i}': ('r0', f'bc{i}') for i in range(40)}
        self.assertEqual(self.call({'a': same_read})[1], {'a': 'few_reads'})

    def test_a_list_that_shares_barcodes_by_chance_does_not_win_or_confuse(self):
        whole = units(100)
        chance = dict(list(whole.items())[:12])  # a tenth of the same units, as 3′ v2 barcodes on the 3′ v3 list
        status, verdicts = self.call({'big-list': chance, 'true-kit': whole})
        self.assertEqual(status, ('identified', 'true-kit'))
        self.assertEqual(verdicts, {'big-list': 'explained', 'true-kit': 'supported'})
        # With no competing kit installed, the layout count still shows the list explains too little.
        status, verdicts = self.call({'big-list': chance}, layout_units={'big-list': 100})
        self.assertEqual((status, verdicts), (('unresolved', None), {'big-list': 'unlisted'}))
        self.assertEqual(self.call({'kit': units(40)}, layout_units={'kit': 100})[0], ('identified', 'kit'))

    def test_two_kits_that_explain_the_same_reads_stay_ambiguous_and_a_mixture_is_seen(self):
        status, verdicts = self.call({'a': units(40), 'b': units(40)})
        self.assertEqual((status, verdicts), (('mixed_or_ambiguous', None), {'a': 'supported', 'b': 'rival'}))
        status, verdicts = self.call({'a': units(40), 'b': units(30, first=40)})
        self.assertEqual((status, verdicts), (('mixed_or_ambiguous', None), {'a': 'supported', 'b': 'supported'}))

    def test_evidence_keeps_what_each_kit_explains_alone(self):
        whole = units(100)
        _, evidence = sc_calls.settle({'a': whole, 'b': {**dict(list(whole.items())[:12]), **units(30, first=100)}}, 200)
        self.assertEqual((evidence['b']['parents'], evidence['b']['own_parents'], evidence['b']['verdict']),
                         (42, 30, 'supported'))


class TestListOverlapInScrna(unittest.TestCase):
    def test_3p_v2_library_with_barcodes_also_on_the_v3_list_is_v2(self):
        refs = copy.deepcopy(REF)
        refs['tenx']['3p-v3'].update(X['v2'][:2])  # two of five v2 barcodes are v3 barcodes too
        group = [fixture('10x-3p-v2', i) for i in range(30)]
        call, _ = detect(group, refs)
        self.assertEqual((call['status'], call['kit']), ('identified', '10x-3p-v2'))
        self.assertEqual(call['evidence']['10x-3p-v3']['verdict'], 'explained')
        self.assertEqual(call['evidence']['10x-3p-v3']['supported_units'], 12)

    def test_multiome_gex_is_its_own_kit_and_not_3p_v4(self):
        refs = copy.deepcopy(REF)
        refs['tenx']['3p-v4'].add(X['arc-gex'][0])  # a fifth of the Multiome barcodes are on the 3′ v4 list
        group = [fixture('10x-multiome-gex', i) for i in range(30)]
        call, _ = detect(group, refs)
        self.assertEqual((call['status'], call['kit']), ('identified', '10x-multiome-gex'))
        self.assertIn('Multiome GEX', LABELS['10x-multiome-gex'])
        # A barcode directory made before the Multiome list existed: no false 3′ v4 call.
        del refs['tenx']['arc-gex']
        call, _ = detect(group, refs)
        self.assertEqual((call['status'], call['kit']), ('unresolved', None))
        self.assertEqual(call['evidence']['10x-3p-v4']['verdict'], 'unlisted')
        self.assertEqual(call['evidence']['10x-multiome-gex']['verdict'], 'no_list')


class TestLibraryType(unittest.TestCase):
    KITS = {'rna-kit': {'type': 'scrna'}, 'atac-kit': {'type': 'scatac'}, 'array': {'type': 'spatial'}}

    def decide(self, found, parents=200):
        supported, evidence = sc_calls.settle(found, parents)
        return sc_detect.decide(supported, evidence, self.KITS)

    def test_concatemer_counts_once_per_type(self):
        kits = {'one': {'type': 'scrna'}, 'two': {'type': 'scrna'}}
        found = {'one': {'u1': ('parent', 'AA')}, 'two': {'u2': ('parent', 'TT')}}
        call = sc_detect.decide(list(kits), {key: {'own_parents': 1} for key in kits}, kits, found)
        self.assertEqual(call['supporting_reads'], 1)
        self.assertEqual(sc_detect.anchor_start('A' * 8 + 'T' * 12, 'poly(T)'), 8)

    def test_one_type_a_mixture_or_none(self):
        empty = {key: {} for key in self.KITS}
        call = self.decide({**empty, 'array': units(80)})
        self.assertEqual((call['status'], call['type'], call['kits'], call['also']), ('identified', 'spatial', ['array'], []))
        call = self.decide({**empty, 'rna-kit': units(40), 'atac-kit': units(90, first=40)})
        self.assertEqual((call['status'], call['type'], call['kits']), ('mixed', 'scatac', ['atac-kit']))
        self.assertEqual(call['also'], [{'type': 'scrna', 'kits': ['rna-kit'], 'reads': 40}])
        call = self.decide(empty)
        self.assertEqual((call['status'], call['type'], call['kits']), ('unrecognised', None, []))

    def test_shared_visium_barcodes_are_not_an_independent_rna_library(self):
        for n, shared, barcodes in [(12, 6, 1), (24, 12, 6)]:
            found = {'array': units(n), 'rna-kit': units(shared, barcodes)}
            supported, evidence = sc_calls.settle(found, n, layout_units=dict.fromkeys(found, n))
            call = sc_detect.decide(supported, evidence, self.KITS, found)
            self.assertEqual((call['status'], call['type'], call['also']), ('identified', 'spatial', []))
        tied = {'array': units(24), 'rna-kit': units(24)}
        self.assertEqual(self.decide(tied)['status'], 'unrecognised')
        call = self.decide({**tied, 'atac-kit': units(24, first=24)})
        self.assertEqual((call['status'], call['type']), ('identified', 'scatac'))

    def test_mixed_support_excludes_units_already_explained(self):
        found = {'array': units(50), 'rna-kit': units(20, first=40)}
        supported, evidence = sc_calls.settle(found, 60)
        call = sc_detect.decide(supported, evidence, self.KITS, found)
        self.assertEqual(call['also'], [{'type': 'scrna', 'kits': ['rna-kit'], 'reads': 10}])

    def test_frame_for_an_unrecognised_library(self):
        nothing = {'anchor': None, 'barcode_bases': None}
        seen = {'read1': nothing, 'read2': nothing, 'i5': {'barcode_bases': None}}
        self.assertEqual(sc_detect.fallback(seen, {'truseq': 900}), 'spatial')
        self.assertEqual(sc_detect.fallback(seen, {'nextera': 900, 'truseq': 20}), 'scatac')
        anchored = dict(seen, read1={'anchor': {'kind': 'poly(T)'}, 'barcode_bases': 16})
        self.assertEqual(sc_detect.fallback(anchored, {'nextera': 900}), 'spatial')

    def test_catalogue_names_type_platform_kit_and_barcoding_of_every_layout(self):
        array = sc_layouts.Kit('visium-v1', '10x Visium · barcode set v1/v2 (4,992 spots)', 'visium', 'B16 U12 T')
        kits = sc_detect.catalogue({'visium-v1': (array, sc_layouts.parse_layout(array.layout), {'A' * 16: (0, 0)})})
        self.assertEqual(set(kits), set(LABELS) | {k.key for k in sc_layouts.ATAC_KITS} | {'visium-v1'})
        self.assertEqual({entry['type'] for entry in kits.values()}, set(sc_detect.TYPES))
        self.assertEqual(kits['10x-3p-v3']['barcoding'],
                         '16-base barcode, 12-base UMI and poly(T) at the start of Read 1 (list 3M-february-2018)')
        self.assertEqual(kits['10x-5p-v1-v2']['barcoding'],
                         '16-base barcode, 10-base UMI and the template-switch sequence at the start of Read 1 '
                         '(list 737K-august-2016)')
        self.assertEqual(kits['10x-multiome-atac']['kit'], 'Multiome ATAC')
        self.assertEqual(kits['10x-multiome-atac']['barcoding'],
                         '16-base barcode, 8-base linker between P5 and Read 1, the i5 position (list atac_737K-arc-v1)')
        self.assertEqual((kits['visium-v1']['platform'], kits['visium-v1']['type']), ('10x Genomics Visium', 'spatial'))
        self.assertEqual(kits['visium-v1']['barcoding'],
                         '16-base barcode, 12-base UMI, poly(T) at the start of Read 1 (1 listed positions)')
        self.assertEqual(kits['visium-v1']['kit'], 'Barcode set v1/v2 (4,992 spots)')
        self.assertTrue(all(entry['platform'] and entry['kit'] and entry['barcoding'] for entry in kits.values()))


class TestWithoutAList(unittest.TestCase):
    """What reads show when no barcode list is consulted."""

    def ends(self, layout, cells=60, reads=1200):
        barcodes = [[dna(size) for _ in range(cells)] for kind, size in layout if kind == 'B']
        out = []
        for _ in range(reads):
            cell, seq, which = rng.randrange(cells), '', 0
            for kind, size in layout:
                if kind == 'B':
                    seq += barcodes[which][cell]
                    which += 1
                elif kind == 'U':
                    seq += dna(size)
                elif kind == 'L':
                    seq += size
                else:
                    seq += 'T' * 28
            out.append(seq + dna(120))
        return out

    def test_barcode_umi_and_anchor_are_read_off_the_reads(self):
        seen = sc_detect.observe_end(self.ends([('B', 12), ('U', 8), ('T', None)]))
        self.assertEqual((seen['barcode_bases'], seen['umi_bases'], seen['layout']), (12, 8, 'B12 U8 T'))
        self.assertEqual((seen['anchor']['kind'], seen['anchor']['position']), ('poly(T)', 20))
        self.assertTrue(40 <= seen['effective_barcodes'] <= 80)
        seen = sc_detect.observe_end(self.ends([('B', 16), ('U', 12), ('T', None)], cells=400, reads=2500))
        self.assertEqual(seen['layout'], 'B16 U12 T')
        split = [('B', 8), ('L', 'ACTGGCCTGCGA'), ('B', 8), ('U', 10), ('T', None)]
        seen = sc_detect.observe_end(self.ends(split))
        self.assertEqual((seen['barcode_bases'], seen['layout']), (16, 'B8 L:ACTGGCCTGCGA B8 U10 T'))
        sc_layouts.parse_layout(seen['layout'])  # the description is a layout the workflows accept

    def test_template_switch_anchor(self):
        from scrna_chemistry import TENX_TSO
        seen = sc_detect.observe_end(self.ends([('B', 16), ('U', 10), ('L', TENX_TSO)]))
        self.assertEqual((seen['anchor']['kind'], seen['layout']), ('template-switch sequence', 'B16 U10'))

    def test_what_is_not_a_barcode(self):
        # A UMI first: nothing repeats at the start.
        seen = sc_detect.observe_end(self.ends([('U', 10), ('B', 8), ('T', None)]))
        self.assertEqual((seen['barcode_bases'], seen['layout'], seen['anchor']['position']), (None, None, 18))
        # Plain inserts.
        seen = sc_detect.observe_end([dna(200) for _ in range(800)])
        self.assertEqual((seen['anchor'], seen['barcode_bases']), (None, None))
        # A primer handle in two thirds of the reads, misread now and then: one sequence, not a barcode set.
        handle = 'AAGCAGTGGTATCAACGCAGAGTACATGGGAC'
        reads = []
        for i in range(900):
            start = handle if i % 3 else dna(32)
            if i % 7 == 0:
                start = start[:9] + 'T' + start[10:]
            reads.append(start + dna(150))
        self.assertIsNone(sc_detect.observe_end(reads)['barcode_bases'])
        # Fragments of a few abundant RNAs: the reads agree far beyond any barcode.
        abundant = [dna(200) for _ in range(25)]
        self.assertIsNone(sc_detect.observe_end([rng.choice(abundant) for _ in range(900)])['barcode_bases'])
        # A barcode with no anchor after it is still seen, because the bases after it differ.
        cells = [dna(16) for _ in range(60)]
        seen = sc_detect.observe_end([rng.choice(cells) + dna(200) for _ in range(1200)])
        self.assertEqual((seen['anchor'], seen['barcode_bases'], seen['layout']), (None, 16, None))
        # Copies of a few molecules among unrelated reads.
        copies = [dna(200) for _ in range(10)] * 3
        self.assertIsNone(sc_detect.observe_end(copies + [dna(200) for _ in range(900)])['barcode_bases'])

    def test_barcode_position_between_p5_and_read_1(self):
        cells = [dna(16) for _ in range(50)]
        molecule = Unit('u', 'r', 'lib01', dna(100), 'I' * 100)
        gaps = [(f'r{i}', rng.choice(cells) + 'CGCGTCTG') for i in range(900)] + [(f's{i}', dna(23)) for i in range(60)]
        i5 = sc_detect.observe([molecule], gaps)['i5']
        self.assertEqual((i5['bases'], i5['barcode_bases'], i5['layout']), (24, 16, 'B16 L:CGCGTCTG'))
        self.assertTrue(40 <= i5['effective_barcodes'] <= 60)
        # A sample index is one sequence in nearly every read.
        index = [(f'r{i}', 'ACGTTGCAAC' if i % 9 else 'ACGTTGCTAC') for i in range(900)]
        i5 = sc_detect.observe([molecule], index)['i5']
        self.assertEqual((i5['bases'], i5['barcode_bases'], i5['layout']), (10, None, None))
        self.assertEqual(sc_detect.observe([molecule], [])['i5']['bases'], None)


def recognition(**changes):
    kits = sc_detect.catalogue({})
    candidates = [{'key': key, **entry, 'supported_units': 0, 'parents': 0, 'own_parents': 0, 'layout_units': None,
                   'verdict': 'absent'} for key, entry in kits.items()]
    nothing = {'units': 900, 'anchor': None, 'barcode_bases': None, 'umi_bases': None, 'layout': None}
    call = {'status': 'unrecognised', 'type': None, 'kits': [], 'also': [], 'probed_reads': 1000, 'reads_with_units': 900,
            'requested': 'auto', 'analysed_as': 'spatial', 'frame': 'spatial', 'frame_reason': 'reads',
            'candidates': candidates,
            'observed': {'read1': dict(nothing), 'read2': dict(nothing),
                         'i5': {'units': 0, 'bases': None, 'share': None, 'barcode_bases': None, 'layout': None}}}
    call.update(changes)
    return call


class TestReportBlock(unittest.TestCase):
    def test_recognised_library_names_type_platform_kit_and_barcoding(self):
        call = recognition(status='identified', type='scatac', kits=['10x-multiome-atac'], analysed_as='scatac')
        row = next(c for c in call['candidates'] if c['key'] == '10x-multiome-atac')
        row.update(supported_units=700, parents=700, own_parents=700, layout_units=800, verdict='supported')
        page = sc_detect_report.block({'recognition': call})
        self.assertEqual({(c['platform'], c['kit']) for c in call['candidates'] if c['key'] in ('parse-wt-58', 'mgi-c4-linked')},
                         {('Parse Biosciences', 'Evercode WT'), ('MGI DNBelab', 'C4, linked barcode pair')})
        for text in ('<dd>scATAC-seq</dd>', '<dd>10x Genomics Chromium</dd>', '<dd>Multiome ATAC</dd>',
                     '16-base barcode, 8-base linker between P5 and Read 1', '700 of the 900 reads with a library unit (77.8%)',
                     'How the library type was recognised', '<tr class="sc-called"><th scope="row">10x Genomics Chromium · Multiome ATAC'):
            self.assertIn(text, page)
        self.assertEqual(page.count('<tr'), 2)  # the header and the one layout with evidence
        self.assertIn(f'Nothing was found for the other {len(call["candidates"]) - 1} layouts: ', page)
        self.assertFalse(sc_detect_report.unrecognised({'recognition': call}))
        self.assertEqual(sc_detect_report.hero({'recognition': call}, 'scATAC-seq · Beta'), 'scATAC-seq · Beta')

    def test_unrecognised_library_says_what_the_reads_show(self):
        call = recognition()
        call['observed']['read1'].update(anchor={'kind': 'poly(T)', 'position': 20, 'share': .62}, barcode_bases=12,
                                         umi_bases=8, layout='B12 U8 T', effective_barcodes=1700)
        summary = {'recognition': call}
        page = sc_detect_report.block(summary)
        for text in ('<dd>Not recognised</dd>', 'The first 12 bases of Read 1 repeat between reads like a barcode',
                     'the next 8 do not, like a UMI', 'poly(T) follows in 62% of units', '<code>B12 U8 T</code>',
                     'It is shown with the RNA sections.'):
            self.assertIn(text, page)
        self.assertNotIn('Platform', page.split('<details>')[0])
        self.assertTrue(sc_detect_report.unrecognised(summary))
        self.assertEqual(sc_detect_report.hero(summary, 'Spatial transcriptomics · Beta'), sc_detect_report.NOT_RECOGNISED)
        plain = sc_detect_report.block({'recognition': recognition()})
        self.assertIn('No repeated barcode starts Read 1', plain)
        self.assertIn('Nothing was found for any layout: ', plain)
        self.assertNotIn('<table', plain)
        chromatin = sc_detect_report.block({'recognition': recognition(frame='scatac', frame_reason='references')})
        self.assertIn('It is shown with the chromatin sections, because only Bowtie 2 reference files were given.', chromatin)

    def test_mixture_and_a_type_set_by_hand_are_said(self):
        call = recognition(status='mixed', type='scatac', kits=['10x-multiome-atac'], analysed_as='scatac',
                           also=[{'type': 'scrna', 'kits': ['10x-multiome-gex'], 'reads': 300}])
        page = sc_detect_report.block({'recognition': call})
        self.assertIn('This file also holds scRNA-seq reads', page)
        self.assertIn('<code>--type scrna</code>', page)
        call.update(requested='scrna', analysed_as='scrna')
        for compact in (True, False):
            page = sc_detect_report.block({'recognition': call}, compact=compact)
            self.assertIn('analyses the scRNA-seq part', page)
            self.assertIn('<code>--type scatac</code>', page)
            self.assertNotIn('<code>--type scrna</code>', page)
            self.assertNotIn('analyses the scATAC-seq part', page)
        forced = recognition(requested='scatac', analysed_as='scatac')
        self.assertIn('The library type was set to scATAC-seq', sc_detect_report.block({'recognition': forced}))
        self.assertFalse(sc_detect_report.unrecognised({'recognition': forced}))
        self.assertEqual(sc_detect_report.block({}), '')


if __name__ == '__main__':
    unittest.main()
