"""Detected index groups survive sample-level dominance and low-depth calls."""
import contextlib
import csv
import gzip
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'workflow/scripts'))
import ont_qc as qc
from library_scopes import detected_index_pairs
from report_render import identity_panel_html


def molecule(i5, i7, insert='GATCACCGTTGACGATTCGG' * 5):
    return qc.P5 + i5 + qc.TRU_R1 + insert + qc.rc(qc.TRU_R2) + i7 + qc.rc(qc.P7)


class MinorSublibraryTests(unittest.TestCase):
    def analyze(self, root, counts, assay='chromatin', dimer=False, mapped=False):
        major = molecule('ACGTACGT', 'TGCATGCA')
        minor = molecule('TTTTGGGG', 'AAAACCCC', '' if dimer else 'TACG' * 25)
        sequences = [major] * counts[0] + [minor] * counts[1]
        raw = root / 'input.fq'
        raw.write_text(''.join(f'@r{i}\n{s}\n+\n{"I" * len(s)}\n' for i, s in enumerate(sequences)))
        command = ['prepare', '--sample', 'demo', '--assay', assay, '--fastq', str(raw),
                   '--minimum-index-cluster-units', '1']
        paths = {}
        for key in ('inserts', 'legs', 'leg1', 'leg2', 'read-table', 'index-assignments',
                    'summary', 'raw-lengths', 'insert-lengths'):
            paths[key] = root / (key + ('.json' if key == 'summary' else '.gz'))
            command += ['--' + key, str(paths[key])]
        with contextlib.redirect_stdout(io.StringIO()):
            qc.cmd_prepare(qc.parser().parse_args(command))
        summary = json.loads(paths['summary'].read_text())
        with gzip.open(paths['read-table'], 'rt') as stream:
            rows = list(csv.DictReader(stream, delimiter='\t'))
        # Configured indexes with no observed units are not detected libraries.
        summary['index_pairing']['pairs'].append(dict(scope_id='lib03', name='Absent',
            i5='CCCCAAAA', i7='GGGGTTTT', support_units=0, informative_support=0))
        paths['summary'].write_text(json.dumps(summary))
        screen = root / 'screen.json'
        screen.write_text(json.dumps({'status': 'NOT_CONFIGURED'}))
        sizes = root / 'sizes.tsv'
        sizes.write_text('chr1\t100000\nchrM\t1000\n')
        command = ['metrics', '--sample', 'demo', '--assay', assay, '--bam', 'unused.bam',
                   '--adapter-summary', str(paths['summary']), '--read-table', str(paths['read-table']),
                   '--index-assignments', str(paths['index-assignments']), '--chrom-sizes', str(sizes),
                   '--mycoplasma', str(screen), '--spike-in', str(screen),
                   '--minimum-raw', '20', '--minimum-units', '20',
                   '--metrics', str(root / 'metrics.json'), '--fragments', str(root / 'fragments.gz'),
                   '--pairs', str(root / 'pairs.gz')]
        records = {}
        if mapped:
            for row in (rows[0], rows[-1]):
                uid = row['unit_id']
                records[uid] = dict(qname=uid, chrom='chr1', start=100, end=200, mapq=60, strand='+')
        with patch('qc_analysis.sam_primary_records', return_value=records), contextlib.redirect_stdout(io.StringIO()):
            qc.cmd_metrics(qc.parser().parse_args(command))
        return json.loads((root / 'metrics.json').read_text()), summary, rows

    def test_dominant_pair_keeps_minor_qc_for_each_assay(self):
        for assay in ('chromatin', 'microc', 'rnaseq', 'clip'):
            with self.subTest(assay=assay), tempfile.TemporaryDirectory() as tmp:
                metric, summary, rows = self.analyze(Path(tmp), (50, 3), assay)
                self.assertEqual(metric['index_pairing']['mode'], 'single_library')
                major, minor = metric['sub_libraries']
                self.assertEqual([s['scope_id'] for s in metric['sub_libraries']], ['lib01', 'lib02'])
                self.assertEqual([major['library_units'], minor['library_units']], [50, 3])
                self.assertEqual(major['sequencing_yield_call'], 'pass')
                self.assertEqual(minor['sequencing_yield_call'], 'inconclusive_low_yield')
                self.assertEqual(minor['mappable_library_units'], 3)
                self.assertEqual(minor['primary_mapping_rate'], 0)
                self.assertIn('<em>Low depth</em>', qc.traffic_html(minor, assay=assay))
                pairs = detected_index_pairs(metric['index_pairing'])
                identity = identity_panel_html(metric, metric['index_pairing'], pairs, rows)
                self.assertIn('Dominant library', identity)
                self.assertIn('lib02', identity)
                self.assertNotIn('Absent', identity)
                self.assertIn('lib02', qc.library_structure_html(metric, summary, rows))

    def test_low_index_information_keeps_detected_groups(self):
        with tempfile.TemporaryDirectory() as tmp:
            metric, _, _ = self.analyze(Path(tmp), (1, 1))
            self.assertEqual(metric['index_pairing']['mode'], 'inconclusive_low_index_information')
            self.assertEqual(len(metric['sub_libraries']), 2)
            self.assertTrue(all(s['sequencing_yield_call'] == 'inconclusive_low_yield' for s in metric['sub_libraries']))

    def test_single_detected_group_still_has_independent_qc(self):
        with tempfile.TemporaryDirectory() as tmp:
            metric, _, _ = self.analyze(Path(tmp), (1, 0))
            self.assertEqual([s['scope_id'] for s in metric['sub_libraries']], ['lib01'])

    def test_dimer_only_minor_group_has_qc_without_invented_mapping_rates(self):
        with tempfile.TemporaryDirectory() as tmp:
            metric, _, _ = self.analyze(Path(tmp), (50, 3), dimer=True)
            minor = metric['sub_libraries'][1]
            self.assertEqual(minor['adapter_dimer_units'], 3)
            self.assertEqual(minor['library_units'], 3)
            self.assertEqual(minor['mappable_library_units'], 0)
            self.assertIsNone(minor['primary_mapping_rate'])
            self.assertEqual(minor['usable_fragments'], 0)

    def test_alignment_metrics_are_partitioned_by_index_assignment(self):
        with tempfile.TemporaryDirectory() as tmp:
            metric, _, _ = self.analyze(Path(tmp), (50, 3), mapped=True)
            self.assertEqual(metric['mapped_primary'], 2)
            self.assertEqual([s['mapped_primary'] for s in metric['sub_libraries']], [1, 1])
            self.assertAlmostEqual(metric['sub_libraries'][1]['primary_mapping_rate'], 1 / 3)


if __name__ == '__main__':
    unittest.main()
