"""Synthetic small RNA controls. No reference or external mapper required."""
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'workflow' / 'scripts'))
import small_rna as sr
from small_rna_report import render

MIR = 'TCAGTCTTTTTCTCTCTCCTAT'
TE = 'AAGTCTGATTACGGTCCTTGACATGAGATCGGGTCA'
PANEL = dict(schema=1, assembly='dm6', sha256={}, mature={'dme-test': MIR},
             structural={'tRNA': [MIR, TE[1:19]]}, te={'family': TE})


class TestSmallRNA(unittest.TestCase):
    def test_activation(self):
        rows = [{'analysis_length': 24, 'scope_id': 'lib01'}] * 50
        long = [{'analysis_length': 240, 'scope_id': 'lib02'}] * 500
        self.assertTrue(sr.should_screen(rows + long, 'auto'))
        self.assertFalse(sr.should_screen(rows[:-1] + long, 'auto'))
        self.assertFalse(sr.should_screen(rows, 'off'))
        self.assertTrue(sr.should_screen([], 'on'))

    def test_mature_and_related(self):
        index = sr.mature_index({'one': MIR, 'two': MIR})
        self.assertEqual(sr.mature_match(MIR, index)[:2], ('miRNA', 'one;two'))
        self.assertEqual(sr.mature_match(MIR + 'AA', index)[2], '3prime_+2')
        self.assertEqual(sr.mature_match(MIR[:-1], index)[2], '3prime_-1')
        self.assertEqual(sr.mature_match(MIR[:-1] + 'C', index)[2], '1mm')
        for seq in (MIR + 'AA', MIR[:-1], MIR[:-1] + 'C'):
            self.assertEqual(sr.mature_match(seq, index)[0], 'miRNA-like')
        for seq in ('A' + MIR[1:], MIR + 'AAA', MIR[:-2] + 'CC'):
            self.assertIsNone(sr.mature_match(seq, index))

    def test_hierarchy_and_ends(self):
        anti = sr.reverse_complement(TE[2:28])
        queries = {MIR, TE[1:19], anti, TE[:21], TE[:22], TE[:23], TE[:29], TE[:30]}
        out = sr.classify(queries, PANEL)
        self.assertEqual(out[MIR][0], 'miRNA')
        self.assertEqual(out[TE[1:19]][0], 'tRNA')
        self.assertEqual(out[anti], ('piRNA candidate', 'family', 'exact', 'antisense', 27))
        self.assertEqual([out[TE[:i]][0] for i in (21, 22, 23, 29, 30)],
                         ['siRNA-like', 'other TE', 'piRNA candidate', 'piRNA candidate', 'other TE'])

    def test_best_site_ties(self):
        q = TE[:24]
        refs = [('test', 'sense', 'C' + q[1:]), ('two', 'sense', q), ('one', 'sense', q)]
        self.assertEqual(dict(sr.panel_hits({q}, refs))[q], ('one;two', 'exact', 'sense', None))
        self.assertEqual(dict(sr.panel_hits({q}, refs[:1]))[q], ('test', '1mm', 'sense', 0))

    def test_overlaps(self):
        def site(pos, strand):
            return dict(genome='single_best', chrom='2L', five_prime_0based=pos, strand=strand)
        rows = [site(5, '+'), site(5, '+'), site(14, '-'), site(29, '-')]
        self.assertEqual(sr.overlap_profile(rows)[9], 1)
        self.assertEqual(sum(sr.overlap_profile(rows)), 1)
        rows[2]['genome'] = 'multiple_or_capped'
        self.assertEqual(sum(sr.overlap_profile(rows)), 0)

    def test_accounting_orientation_and_no_cross_library_pairs(self):
        import json
        import tempfile
        reads = [TE[:24], TE[:24], MIR, 'N' * 23, 'A' * 16, TE[:24]]
        rows = [dict(unit_id=str(i), scope_id='lib01' if i == 0 else 'lib02' if i < 5 else '',
                     orientation='p7_to_p5' if i == 1 else 'p5_to_p7', analysis_length=len(s))
                for i, s in enumerate(reads)]
        coords = {reads[0]: ('single_best', 'chrX', 0, '+'),
                  sr.reverse_complement(reads[1]): ('single_best', 'chrX', 9, '-')}
        with tempfile.TemporaryDirectory() as d, patch.object(sr, 'genome_hits', return_value=coords):
            path = Path(d) / 'panel.json'
            path.write_text(json.dumps(PANEL))
            data, evidence = sr.screen(rows, [(str(i), s, '') for i, s in enumerate(reads)], path, '', '')
        counts = list(sr.count_rows(evidence))
        total_rows = [r for r in counts if r['scope_id'] == 'total']
        self.assertEqual(sum(r['units'] for r in total_rows), 4)
        self.assertEqual(sum(r['per_million_screened'] for r in total_rows), 1e6)
        self.assertEqual(evidence[1]['te_strand'], 'antisense')
        self.assertEqual(sr.overlap_profile(evidence[:2])[9], 1)
        total = data['scopes']['total']
        self.assertEqual(total['overlaps'][9], 0)
        self.assertEqual(total['counts'], {'miRNA': 1, 'piRNA candidate': 3, 'outside window': 1, 'unresolved input': 1})
        self.assertEqual(data['scopes']['unassigned']['units'], 1)
        page = render(json.loads(json.dumps(data)), {'lib01': '<fake>'}, 'data')
        self.assertIn('&lt;fake&gt;', page)
        self.assertNotIn('<fake>', page)
        self.assertIn('small_rna.tsv.gz', page)
        self.assertIn('small_rna_counts.tsv', page)
        self.assertIn('Ping-pong', page)
