# Species screen

Every workflow uses one competitive screen, `workflow/scripts/species_screen.py`:

| Workflow | Queries | Called by |
|---|---|---|
| Chromatin (CUT&RUN, ChIP, ATAC, CUT&Tag) | Adapter-bounded inserts | `species_composition.py` |
| Micro-C | Both ends of each insert, called separately and combined | `species_composition.py` |
| RNA-seq / CLIP | Prepared RNA inserts after technical trimming | `species_composition.py --prepared` |
| scRNA | Barcode- and UMI-qualified cDNA | `scrna_species.py` |

Each query is aligned with Bowtie 2 to every panel genome. The best genome must beat the runner-up by at least six alignment score points. That is one edit or one unexplained base for a short insert, and about one mismatch or three soft-clipped bases for a longer insert in local mode. A tie between genomes is called ambiguous. The sample's own reference gets no advantage in scoring.

## Length-aware acceptance

**Inserts longer than 50 nt** keep the local rule: at least 30 aligned bases, at least 70% of the insert aligned and at most 15% divergence.

**Inserts of 50 nt or less** are accepted only if a random sequence of the same aligned length would match some panel genome, on either strand, with that many edits less than 1% of the time:

E(a, e) = 2 · G · Σ<sub>i≤e</sub> C(a, i) · 3<sup>i</sup> / 4<sup>a</sup> ≤ 0.01

Here G is the total panel size in bases, not counting N. It is read from the size of each index's 2-bit sequence file (`.4.bt2`, four bases per byte), so no extra tool is needed. a is the aligned length and e the number of edits. The larger the panel, the longer an insert has to be. For the default nine-genome panel (G = 10.3 Gb):

| Edits allowed | Minimum length |
|---|---|
| 0 | 21 nt |
| 1 | 24 nt |
| 2 | 27 nt |
| 3 | 29 nt |

Short inserts are first aligned end to end. An insert with no acceptable hit is tried again in local mode. There, clipped bases count like edits and at least 75% of the insert must align. The expected number of random matches is also multiplied by the number of possible offsets (L − a + 1), because a clipped match could start at any of them.

Set `species_composition.random_match_rate` to change the 1% rate. Small RNA QC uses the same value when it places inserts in the host genome. For scRNA, put `random_match_rate` in the species panel JSON. The rule and its thresholds are written to the species JSON and shown under the chart.

## Why the minimum length varies

For the nine-genome panel above, the model predicts 0.019 random exact matches per 20 nt query and 0.0048 per 21 nt query. Only the latter meets the default threshold of 0.01. A different panel size or threshold can change the minimum length.

## Reasons for no confident match

Every insert without a call gets one reason. The report draws the reasons as grey segments after *Ambiguous species*; expand the details to see counts by library. The JSON stores counts per scope, and `<sample>.units.tsv.gz` records each unit’s ID, scope, call, species and reason.

| Reason | Meaning |
|---|---|
| Only part of the insert matches | The best alignment leaves too much of the insert unaligned |
| Too many differences for its length | Full-length match with more edits than the length allows |
| Low-complexity sequence | Short insert (≤ 50 nt) with a whole-read DUST score above 2.5, such as poly-A, and no acceptable hit. Longer inserts are not scored, because the whole-read score grows with length |
| No alignment in any panel genome | Nothing aligned at all |
| Contains unknown bases | Short insert with N; not aligned |
| Too short to place | Below the shortest length the panel allows (21 nt by default); not aligned |

For Micro-C the two ends are combined. When both ends lack a call, the reason nearer a call (the higher row in the table) is reported.

Ambiguous calls have a reason too: an equally good match in several genomes, low-complexity sequence, or Micro-C ends that disagree. An insert that matches several places equally well within one genome is still called for that genome, and is counted separately as multi-locus.

## Limitations

- Bowtie 2 seeds limit sensitivity for two or more edits in short inserts, and indels are scored like substitutions.
- The model assumes uniform base composition. Repeat-rich and low-complexity sequence matches more often than it predicts, which is why low-complexity inserts are flagged.
- Hits in conserved sequence (rRNA, tRNA, highly conserved miRNAs) are often ambiguous between related genomes. That is expected and does not point to contamination.
- A few matches to another genome can occur by chance. Look at what fraction of inserts is involved, and compare across sublibraries.
