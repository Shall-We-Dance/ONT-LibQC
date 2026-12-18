import gzip
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'portal/scripts'))
from prepare_small_rna import build, convert, SOURCES
from small_rna import MIRBASE_SPECIES, Repeats


class SmallRNAResources(unittest.TestCase):
    def test_species_coverage(self):
        self.assertEqual(set(SOURCES) - MIRBASE_SPECIES.keys(), {'sacCer3'})

    def test_formats_preserve_boundaries_names_and_strand(self):
        with tempfile.TemporaryDirectory() as tmp:
            src, dest = Path(tmp) / 'raw.gz', Path(tmp) / 'host.out.gz'
            for fmt, row in [
                ('rmsk', '585 234 10 0 0 NC_1 10 20 -80 - Foo LTR Gypsy 0 0 0 1'),
                ('out', '234 1 0 0 NC_1 11 20 (80) C Foo LTR/Gypsy 0 0 0 1'),
            ]:
                with gzip.open(src, 'wt') as stream:
                    if fmt == 'out':
                        stream.write('234 1 0 0 NC_1 11 10 (90) C Foo LTR/Gypsy 0 0 0 1\n')
                    stream.write(row + '\n')
                self.assertEqual(convert(src, fmt, dest, {'chr1': 100}, {'NC_1': 'chr1'}), 1)
                loci = [('chr1', x, x+1, '+') for x in (9, 10, 19, 20)]
                hits = Repeats(dest, loci).hits
                self.assertEqual(dict(hits), {k: [('LTR', 'Foo', '-')] for k in loci[1:3]})
                with self.assertRaises(ValueError):
                    convert(src, fmt, dest, {'chr1': 19}, {'NC_1': 'chr1'})

    def test_invalid_mature_does_not_publish(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / 'bad').write_text('error')
            with self.assertRaisesRegex(ValueError, 'checksum'):
                build({'references': {'dm6': {}}}, root, root / 'bad', root / 'output')
            self.assertFalse((root / 'output').exists())
