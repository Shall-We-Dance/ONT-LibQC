"""Check the denominators and layout labels shared by single-cell RNA and spatial reports."""
import sys
import unittest
from pathlib import Path
from xml.etree import ElementTree

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'workflow/scripts'))
import sc_visuals


class SingleCellVisuals(unittest.TestCase):
    def test_barcode_recovery_includes_units_without_an_identified_layout(self):
        scopes = {'lib01': dict(units=80, funnel=dict(barcode_exact=60, barcode_corrected=5)),
                  'unassigned': dict(units=20, funnel={})}
        page = sc_visuals.recovery(scopes, [('Slide <A>', [('Barcode', 'barcode', 16)])])
        text = ''.join(ElementTree.fromstring('<main>' + page + '</main>').itertext())
        self.assertIn('Slide <A>', text)
        self.assertIn('16 bp', text)
        self.assertIn('65 of 100 non-dimer units', text)
        self.assertIn('Not decoded3535.0%', text)

    def test_flow_uses_the_same_denominator_for_every_stage(self):
        page = sc_visuals.flow([('Decoded', 80), ('Used for UMI counting', 40)], 100)
        self.assertIn('80.0%', page)
        self.assertIn('40.0%', page)
        self.assertNotIn('50.0%', page)
        self.assertEqual(sc_visuals.flow([], 0), '')
        self.assertEqual(sc_visuals.composition('Empty', [('None', 0, '#fff')]), '')
