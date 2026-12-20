"""Synthetic small RNA controls. The integration test needs Bowtie 2; the rest need no external tool."""
import gzip
import json
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'workflow' / 'scripts'))
import small_rna as sr
from small_rna_report import GROUPS, group_counts, nice_ticks, render, scope_details

MIR = 'TCAGTCTTTTTCTCTCTCCTAT'
REPEATS = sr.Repeats


class FakeAnnotation:
    """Annotation.query stand-in: genes are (chrom, start, end, strand, family, name, exons)."""

    def __init__(self, genes):
        self.genes = [SimpleNamespace(chrom=c, start=a, end=b, strand=s, family=f, name=n, exons=e or [(a, b)])
                      for c, a, b, s, f, n, e in genes]
        self.metadata = {'sha256': 'fake'}

    def query(self, chrom, blocks):
        return [g for g in self.genes for a, b in blocks if g.chrom == chrom and g.start < b and g.end > a]


def repeats(hits):
    store = REPEATS(None, set())
    store.hits.update(hits)
    return store


class TestSmallRNA(unittest.TestCase):
    def test_activation(self):
        rows = [{'analysis_length': 24, 'scope_id': 'lib01'}] * 50
        long = [{'analysis_length': 240, 'scope_id': 'lib02'}] * 500
        self.assertTrue(sr.should_screen(rows + long, 'auto'))
        self.assertFalse(sr.should_screen(rows[:-1] + long, 'auto'))
        self.assertFalse(sr.should_screen(rows, 'off'))
        self.assertTrue(sr.should_screen([], 'on'))

    def test_mature_and_variants(self):
        index = sr.mature_index({'one': MIR, 'two': MIR})
        self.assertEqual(sr.mature_match(MIR, index)[:2], ('miRNA', 'one;two'))
        self.assertEqual(sr.mature_match(MIR + 'AA', index)[2], '3prime_+2')
        self.assertEqual(sr.mature_match(MIR[:-1], index)[2], '3prime_-1')
        self.assertEqual(sr.mature_match(MIR[:-1] + 'C', index)[2], '1mm')
        for seq in ('A' + MIR[1:], MIR + 'AAA', MIR[:-2] + 'CC'):
            self.assertIsNone(sr.mature_match(seq, index))

    def test_mirbase_reads_only_the_requested_organism(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'mature.fa.gz'
            with gzip.open(path, 'wt') as out:
                out.write('>dme-miR-1 MIMAT1 Drosophila\nUGGAAUGUAAAG\nAAGUAUGUAU\n>hsa-miR-1 MIMAT2 Homo\nUGGAAUGUAAAGAAGUAUGUAU\n')
            self.assertEqual(sr.read_mature(path, 'dme'), {'dme-miR-1': 'TGGAATGTAAAGAAGTATGTAT'})
            self.assertEqual(sr.read_mature(path, None), {})
        self.assertEqual(sr.MIRBASE_SPECIES['WBcel235'], 'cel')

    def test_locus_priority_is_generic(self):
        genes = FakeAnnotation([
            ('c1', 0, 100, '+', 'tRNA', 'tRNA:Gly', None),
            ('c1', 0, 100, '+', 'protein_coding', 'Gene1', [(0, 40)]),
            ('c2', 0, 100, '-', 'miRNA', 'mir-1', None),
            ('c3', 0, 100, '+', 'protein_coding', 'Gene2', [(60, 90)]),
            ('c4', 0, 100, '+', 'piRNA', '21ur-1', None),
        ])
        te = repeats({('c3', 10, 36, '-'): [('LTR', 'roo', '+')], ('c3', 10, 31, '+'): [('LINE', 'L1', '+')],
                      ('c3', 10, 30, '+'): [('Simple_repeat', '(TG)n', '+')], ('c5', 0, 21, '+'): [('tRNA', 'tRNA-Ala', '+')]})
        self.assertEqual(sr.locus_class(('c1', 10, 30, '+'), genes, te, 20)[0], 'tRNA')
        self.assertEqual(sr.locus_class(('c1', 10, 30, '-'), genes, te, 20)[0], 'protein-coding exon')
        self.assertEqual(sr.locus_class(('c2', 10, 32, '-'), genes, te, 22), ('miRNA locus', 'mir-1', ''))
        self.assertEqual(sr.locus_class(('c3', 10, 36, '-'), genes, te, 26), ('piRNA candidate', 'roo', 'antisense'))
        self.assertEqual(sr.locus_class(('c3', 10, 31, '+'), genes, te, 21), ('siRNA-like', 'L1', 'sense'))
        self.assertEqual(sr.locus_class(('c3', 10, 30, '+'), genes, te, 20)[0], 'other repeat')
        self.assertEqual(sr.locus_class(('c3', 0, 20, '+'), genes, te, 20)[0], 'protein-coding intron')
        self.assertEqual(sr.locus_class(('c4', 0, 21, '+'), genes, te, 21)[0], 'piRNA locus')
        self.assertEqual(sr.locus_class(('c5', 0, 21, '+'), genes, te, 21), ('tRNA', 'tRNA-Ala', ''))
        self.assertEqual(sr.locus_class(('c9', 0, 21, '+'), genes, te, 21), ('intergenic', '', ''))
        self.assertEqual(sr.combine([('piRNA candidate', 'roo', 'antisense'), ('tRNA', 'x', ''), ('intergenic', '', '')])[0], 'tRNA')
        self.assertEqual(sr.combine([('piRNA candidate', 'roo', 'antisense'), ('piRNA candidate', 'gypsy', 'sense')]),
                         ('piRNA candidate', 'multiple', 'ambiguous'))
        for kind in sr.PRIORITY:
            self.assertIn(kind, sr.FAMILY)

    def test_mitochondrial_mrna_and_organisms_without_pirna(self):
        genes = FakeAnnotation([('chrM', 0, 500, '+', 'mt-mRNA', 'COX1', None)])
        te = repeats({('c3', 10, 34, '-'): [('LTR', 'roo', '+')], ('chrM', 10, 34, '+'): [('Low_complexity', 'A-rich', '+')]})
        self.assertEqual(sr.locus_class(('chrM', 10, 34, '+'), genes, te, 24), ('mt-mRNA', 'COX1', ''))
        self.assertEqual(sr.FAMILY['mt-mRNA'], 'mt-mRNA')
        self.assertEqual(sr.locus_class(('c3', 10, 34, '-'), genes, te, 24)[0], 'piRNA candidate')
        # Plants: 24 nt repeat-derived units are siRNAs, not piRNAs.
        self.assertEqual(sr.locus_class(('c3', 10, 34, '-'), genes, te, 24, pirna=False)[0], 'siRNA-like')
        self.assertEqual(sr.locus_class(('c3', 10, 34, '-'), genes, te, 28, pirna=False)[0], 'other repeat')

    def test_repeatmasker_table_parsing(self):
        table = ('   SW  perc perc perc  query      position in query           matching       repeat              position in  repeat\n'
                 'score  div. del. ins.  sequence    begin     end    (left)    repeat         class/family         begin  end (left)   ID\n\n'
                 '  778  16.7  0.7  2.0  chr2L         101     200 (23513558) +  ROO_I         LTR/Pao                  1  100  (203)      1\n'
                 '  296  17.4 20.7  4.2  chr2L         301     400 (23513304) C  Transib1      DNA?/CMC-Transib     (0)  100    1      2\n'
                 '  500   1.0  0.0  0.0  chr3R         501     620 (100)      +  5S_DM         RNA                      1  120    (0)    3\n')
        loci = {('chr2L', 120, 144, '+'), ('chr2L', 350, 374, '-'), ('chr3R', 510, 530, '+'), ('chr4', 0, 24, '+')}
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'genome.fa.out.gz'
            with gzip.open(path, 'wt') as out:
                out.write(table)
            store = REPEATS(path, loci)
        self.assertEqual(store.hits[('chr2L', 120, 144, '+')], [('LTR', 'ROO_I', '+')])
        self.assertEqual(store.hits[('chr2L', 350, 374, '-')], [('DNA', 'Transib1', '-')])
        self.assertEqual(store.contigs, {'chr2L', 'chr3R'})
        self.assertNotIn(('chr4', 0, 24, '+'), store.hits)
        cls = sr.locus_class(('chr3R', 510, 530, '+'), None, store, 20)
        self.assertEqual(cls, ('rRNA', '5S_DM', ''))
        self.assertEqual(sr.locus_class(('chr2L', 350, 374, '-'), None, store, 24), ('piRNA candidate', 'Transib1', 'sense'))

    def test_capped_search_is_repeated_at_the_best_edit_level(self):
        query = 'ACGTTGCAAGGCTTACGATCGATG'
        exact = [(0, 'chr1', 0, 24, '+')]
        diverged = [(2, f'chr{i}', 0, 24, '+') for i in range(2, 102)]
        calls = []

        def fake(queries, bowtie2, genome, threads, max_edits):
            calls.append(max_edits)
            return {query: exact + (diverged if max_edits == sr.MAX_EDITS else [])}
        policy = sr.Policy(1.4e8)
        with patch.object(sr, 'align', fake):
            self.assertEqual(sr.place([query], 'bowtie2', 'g', policy), {query: ('unique', [('chr1', 0, 24, '+')])})
        self.assertEqual(calls, [sr.MAX_EDITS, 0])
        many = [(0, f'chr{i}', 0, 24, '+') for i in range(sr.MAX_LOCI + 1)]
        with patch.object(sr, 'align', lambda *a: {query: many}):
            status, loci = sr.place([query], 'bowtie2', 'g', policy)[query]
        self.assertEqual((status, len(loci)), ('too_many_loci', sr.MAX_LOCI))

    def test_cca_tailed_trna_fragments_are_placed_without_the_tail(self):
        body, other = 'GGCTCAGTGGTAGAGCATTCGAC', 'ACGGTACGATTACAGGCATTGCA'
        reads = [body + 'CCA', other + 'CCA', body]
        rows = [dict(unit_id=str(i), scope_id='lib01', orientation='p5_to_p7', analysis_length=len(s))
                for i, s in enumerate(reads)]
        trna, gene = ('chr1', 100, 123, '+'), ('chr2', 500, 523, '+')
        calls = []

        def fake_place(queries, bowtie2, genome, policy, threads=4):
            calls.append(list(queries))
            found = {body: ('unique', [trna]), other: ('unique', [gene])}
            return {q: found.get(q, ('no_match', [])) for q in queries}
        genes = FakeAnnotation([('chr1', 50, 130, '+', 'tRNA', 'tRNA:Gly', None),
                                ('chr2', 400, 600, '+', 'protein_coding', 'Gene2', None)])
        with patch.object(sr, 'place', fake_place):
            data, evidence = sr.screen(rows, [(str(i), s, '') for i, s in enumerate(reads)], genome='g', annotation=genes,
                                       assembly='dm6', genome_size=1.4e8)
        by_id = {r['unit_id']: r for r in evidence}
        # Only units that failed full-length placement are retried, and only a tRNA locus is accepted.
        self.assertEqual(calls[1], sorted([body, other]))
        self.assertEqual((by_id['0']['category'], by_id['0']['target'], by_id['0']['match'], by_id['0']['placement']),
                         ('tRNA', 'tRNA:Gly', '3prime_CCA', 'unique'))
        self.assertEqual((by_id['1']['category'], by_id['1']['placement']), ('unplaced', 'no_match'))
        self.assertEqual(by_id['2']['category'], 'tRNA')

    def test_pirna_pathway_and_axis_ticks(self):
        self.assertTrue(sr.has_pirna_pathway('dm6', 'dme'))
        for assembly, species in (('TAIR10', 'ath'), ('Araport11', None), ('IRGSP1', None), ('custom_rice', 'osa'),
                                  ('sacCer3', None)):
            self.assertFalse(sr.has_pirna_pathway(assembly, species), assembly)
        self.assertEqual(nice_ticks(812), [0, 500, 1000])
        self.assertEqual(nice_ticks(10), [0, 5, 10])
        self.assertEqual(nice_ticks(0), [0, 1])

    def test_mature_mirna_stacks_include_variants_but_not_locus_only(self):
        groups = group_counts({'miRNA': 3, 'miRNA-like': 2, 'miRNA locus': 4})
        counts = dict(zip((label for label, _, _ in GROUPS), groups))
        self.assertEqual(counts['Mature miRNA'], 5)
        self.assertEqual(counts['miRNA locus only'], 4)
        self.assertEqual(sum(groups), 9)

    def test_accounting_orientation_reasons_and_report(self):
        te = 'AAGTCTGATTACGGTCCTTGACATGAGATCGGGTCA'
        reads = [te[:24], te[:24], MIR, 'N' * 23, 'A' * 16, te[:24], te[1:26], te[2:27]]
        rows = [dict(unit_id=str(i), scope_id=['lib01', 'lib02', 'lib02', 'lib02', 'lib02', '', 'lib01', 'lib01'][i],
                     orientation='p7_to_p5' if i == 1 else 'p5_to_p7', analysis_length=len(s))
                for i, s in enumerate(reads)]
        plus, minus = ('chrX', 0, 24, '+'), ('chrX', 9 - 23, 10, '-')
        placements = {reads[0]: ('unique', [plus]), sr.reverse_complement(reads[1]): ('unique', [minus]),
                      MIR: ('multiple', [('chr2', 0, 22, '+'), ('chr3', 0, 22, '+')]),
                      te[1:26]: ('no_match', []), te[2:27]: ('too_many_loci', [('chrY', 0, 25, '+')])}
        rep = {plus: [('LTR', 'roo', '+')], minus: [('LTR', 'roo', '+')], ('chrY', 0, 25, '+'): [('LINE', 'L1', '-')]}
        with patch.object(sr, 'place', return_value=placements), patch.object(sr, 'Repeats', lambda path, loci: repeats(rep)), \
                tempfile.TemporaryDirectory() as tmp:
            mature = Path(tmp) / 'mature.fa'
            mature.write_text(f'>dme-test\n{MIR}\n')
            data, evidence = sr.screen(rows, [(str(i), s, '') for i, s in enumerate(reads)], genome='g',
                                       annotation=FakeAnnotation([]), assembly='dm6', mirbase=mature, genome_size=1.4e8)
        by_id = {r['unit_id']: r for r in evidence}
        self.assertEqual(by_id['1']['repeat_orientation'], 'antisense')
        self.assertEqual(by_id['0']['repeat_orientation'], 'sense')
        self.assertEqual(by_id['2']['category'], 'miRNA')
        self.assertEqual(by_id['2']['placement'], 'multiple')
        self.assertEqual(by_id['6']['category'], 'unplaced')
        self.assertEqual(by_id['6']['placement'], 'no_match')
        self.assertEqual(by_id['7']['placement'], 'too_many_loci')
        self.assertEqual((by_id['7']['category'], by_id['7']['family']), ('piRNA candidate', 'piRNA'))
        for i in ('3', '4'):
            self.assertEqual(by_id[i]['placement'], 'not_screened')
        total = data['scopes']['total']
        self.assertEqual(total['counts'], {'piRNA candidate': 4, 'miRNA': 1, 'unplaced': 1})
        self.assertEqual(total['unexplained'], {'no_match': 1})
        self.assertEqual(total['families'], {'piRNA': 4, 'miRNA': 1, 'unknown': 1})
        self.assertEqual(data['missing_resources'], ['RepeatMasker'])
        self.assertEqual(data['placement_policy']['min_length'], 18)
        counts = [r for r in sr.count_rows(evidence) if r['scope_id'] == 'total']
        self.assertEqual(sum(r['units'] for r in counts), 6)
        self.assertAlmostEqual(sum(r['per_million_screened'] for r in counts), 1e6, delta=0.01)
        page = render(json.loads(json.dumps(data)), {'lib01': '<fake>'}, 'data')
        self.assertIn('&lt;fake&gt;', page)
        self.assertNotIn('<fake>', page)
        for text in ('small_rna.tsv.gz', 'small_rna_counts.tsv', 'No full-length match in the genome',
                     'Missing resources', '<summary>Small RNA composition<small>6 of 8 recovered units'):
            self.assertIn(text, page)
        # No RepeatMasker resource means no ping-pong panel.
        for text in ('Ping-pong', 'Z10', '· dm6</', '10 nt pairs'):
            self.assertNotIn(text, page)
        self.assertNotIn('overlaps', total)
        # One bar per library on a shared axis shows how the libraries differ; the total comes last.
        bars = page[page.index('<div class="sr-bars">'):page.index('</article>', page.index('<div class="sr-bars">'))]
        names = [row.split('</span>')[0].split('</i>')[-1] for row in bars.split('<span class="sr-bar-name">')[1:]]
        self.assertEqual(names, ['&lt;fake&gt;', 'lib02', 'Unassigned', 'Total'])
        self.assertIn('title="&lt;fake&gt; · piRNA candidate: 2 (66.7%)"', bars)
        self.assertIn('title="lib02 · Mature miRNA: 1 (50.0%)"', bars)
        self.assertIn("><b>66.7%</b></span>", bars)
        # Open the overview by default, keeping the details folded.
        self.assertIn('id="small-rna" open>', page)
        self.assertNotIn('sr-lengths', page)
        charts = page.split('<article class="sr-length">')[1].split('</article>')[0]
        self.assertIn('<option>Total</option><option>&lt;fake&gt;</option><option>lib02</option>', charts)
        self.assertEqual(charts.count('Small RNA length distribution</title>'), 3)
        self.assertEqual(charts.count('class="sr-length-plot" hidden'), 2)
        self.assertIn('<details class="sr-more">', page)
        self.assertIn('id="small-rna">', render(json.loads(json.dumps(data)), {}, 'data', expanded=False))
        self.assertEqual(page.count('<details class="sr-detail">'), 5)
        self.assertNotIn('Insert length by library', page)
        self.assertNotIn('<details class="sr-detail" open', page)
        # Each library's own detail goes into that library's card.
        detail = scope_details(data, 'lib01', 'First')
        self.assertIn('Small RNA classes · First<small>3 screened units', detail)
        self.assertIn('Genome placement', detail)
        self.assertEqual(scope_details(data, 'missing'), '')

    def test_size_presets_and_validation(self):
        sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'portal'))
        from ont_portal.schema import RNA_LENGTHS
        for key, (pi, si) in RNA_LENGTHS.items():
            species = sr.MIRBASE_SPECIES.get(key)
            actual = sr.length_sets(key, species, sr.has_pirna_pathway(key, species))
            self.assertEqual(actual, (sr.parse_lengths(pi), sr.parse_lengths(si)), key)
        self.assertEqual(sr.length_sets('ce11', 'cel', True), ({21}, {22, 26}))
        self.assertEqual(sr.length_sets('dm6', 'dme', True, '24-25', '20,22'), ({24, 25}, {20, 22}))
        for bad in ('29-23', '17', '36', '22-30', '23;rm', '20,21'):
            with self.assertRaises(ValueError):
                sr.length_sets('hg38', 'hsa', True, bad)
        with self.assertRaises(ValueError):
            sr.length_sets('TAIR10', 'ath', False, '25-29')

    def test_te_overlap_is_per_copy_per_library_and_deduplicated(self):
        plus, minus = 'T' + 'C'*23, 'A'*24
        seqs = [plus, plus, minus, plus, minus]
        rows = [dict(unit_id=str(i), scope_id=scope, orientation='p5_to_p7', analysis_length=24)
                for i, scope in enumerate(('lib01', 'lib01', 'lib01', 'lib02', ''))]
        records = [(str(i), seq, '') for i, seq in enumerate(seqs)]
        places = {plus: ('multiple', [('chr1', x, x+24, '+') for x in (40, 140)]),
                  minus: ('multiple', [('chr1', x-14, x+10, '-') for x in (40, 140)])}
        with tempfile.TemporaryDirectory() as tmp, patch.object(sr, 'place', return_value=places):
            path = Path(tmp) / 'repeats.out'
            path.write_text('123 0 0 0 chr1 1 100 (100) + roo LTR\n123 0 0 0 chr1 101 200 (0) C roo LTR\n')
            def run():
                return sr.screen(rows, records, genome='g', annotation=None, assembly='dm6',
                                 repeatmasker=path, genome_size=1.4e8)[0]
            self.assertFalse(run()['scopes']['total']['pairs_10nt'])
            path.write_text(path.read_text().replace(' C roo', ' + roo'))
            data = run()
            total = data['scopes']['total']
            self.assertEqual((total['first_u'], total['pirna']), (3, 5))
            self.assertEqual(total['pairs_10nt'], 1)
            self.assertEqual(total['te_strands']['sense'], dict(units=3, first_u=3, tenth_a=0))
            self.assertEqual(total['te_strands']['antisense'], dict(units=1, first_u=0, tenth_a=1))
            self.assertEqual(data['scopes']['lib02']['pairs_10nt'], 0)
            self.assertNotIn('te_strands', data['scopes']['unassigned'])
            page = render(data, {}, 'data')
            self.assertIn('10 nt pairs', page)
            self.assertNotIn('Z10', page)
            self.assertNotIn('Ping-pong signature', page)
            path.write_text('123 0 0 0 chr1 1 45 (0) + roo LTR\n123 0 0 0 chr1 46 100 (0) + roo LTR\n')
            self.assertFalse(run()['scopes']['total']['pairs_10nt'])

    def test_unavailable_screen_is_explicit(self):
        self.assertIn('no Bowtie 2 index', render({'status': 'unavailable', 'reason': 'The reference has no Bowtie 2 index.'}, {}, ''))
        # Summaries from the dm6-only prototype have no placement policy and are not re-rendered.
        self.assertEqual(render({'scopes': {'total': {'units': 1}}, 'te_overlaps': [0] * 23}, {}, ''), '')

    @unittest.skipUnless(shutil.which('STARlong'), 'STARlong required')
    def test_starlong_short_end_to_end_placement(self):
        rng = random.Random(217)
        genome = ''.join(rng.choices('ACGT', k=10000))
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            ref = root / 'toy.fa'
            ref.write_text('>chr1\n' + genome + genome[550:650] + (genome[:30] + 'T') * 120 + '\n')
            subprocess.run(['STARlong', '--runMode', 'genomeGenerate', '--genomeDir', tmp,
                            '--genomeFastaFiles', str(ref), '--genomeSAindexNbases', '5',
                            '--genomeChrBinNbits', '10', '--outFileNamePrefix', str(root / 'gen.')],
                           check=True, stdout=subprocess.DEVNULL)
            queries = [genome[700:718], genome[560:584], genome[:29], sr.reverse_complement(genome[900:928])]
            found = sr.place(queries, 'STARlong', root, sr.Policy(15000, .01, sr.HIGH), 1, mapper='starlong')
            self.assertEqual(found[queries[0]], ('unique', [('chr1', 700, 718, '+')]))
            self.assertEqual(found[queries[1]][0], 'multiple')
            self.assertEqual(found[queries[2]], ('too_many_loci', []))
            self.assertEqual(found[queries[3]], ('unique', [('chr1', 900, 928, '-')]))

    @unittest.skipUnless(shutil.which('bowtie2-build') and shutil.which('bowtie2'), 'Bowtie 2 required')
    def test_placement_with_bowtie2(self):
        rng = random.Random(5)
        genome = ''.join(rng.choices('ACGT', k=4000))
        repeat = ''.join(rng.choices('ACGT', k=60))
        with tempfile.TemporaryDirectory() as tmp:
            ref = Path(tmp) / 'g.fa'
            ref.write_text(f'>c1\n{genome}{repeat}{genome[:500]}{repeat}\n')
            subprocess.run(['bowtie2-build', '--quiet', ref, Path(tmp) / 'g'], check=True)
            policy = sr.Policy(len(genome) + 620, 0.01, sr.HIGH)
            unique, repeated = genome[1000:1024], repeat[5:30]
            flip = lambda base: 'A' if base != 'A' else 'C'
            divergent = genome[1300:1310] + flip(genome[1310]) + genome[1311:1316] + flip(genome[1316]) + genome[1317:1320] \
                + flip(genome[1320]) + genome[1321:1326]
            found = sr.place([unique, repeated, divergent, 'ACGTAC', ''.join(rng.choices('ACGT', k=25))],
                             'bowtie2', Path(tmp) / 'g', policy, 1)
        self.assertEqual(found[unique], ('unique', [('c1', 1000, 1024, '+')]))
        self.assertEqual(found[repeated][0], 'multiple')
        self.assertEqual(len(found[repeated][1]), 2)
        self.assertEqual(found['ACGTAC'][0], 'too_short')
        self.assertIn(found[divergent][0], ('no_match', 'too_divergent'))


if __name__ == '__main__':
    unittest.main()
