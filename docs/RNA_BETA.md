# RNA-seq and CLIP-seq QC · beta

These modes analyze ONT reads of **completed NGS libraries**. The workflow reconstructs adapter-bounded library inserts before splice-aware alignment. An ONT molecule can contain several library units; observed units, genomic alignments and inferred original RNA molecules are different counting units. This release does not implement direct-RNA basecalling or full-length transcript discovery.

Select **RNA-seq · beta** or **CLIP-seq · beta**, provide FASTQ and a prepared reference, and use automatic library-structure detection unless an optional override is needed. Chemistry, selection method, target protein and strandedness are not required inputs. Results describe the evidence available in the reads; a low rRNA fraction, terminal A runs or a 3′-biased profile cannot uniquely identify the original preparation protocol.

## What the report measures

- RNA composition: rRNA, mitochondrial rRNA/mRNA, tRNA, snRNA, snoRNA, protein-coding and other annotated RNA families. Ambiguous family assignments and unassigned reads remain visible. Reference completeness limits these estimates.
- Transcript regions: exon, intron, intergenic, CDS, 5′UTR and 3′UTR coverage. Counts use aligned blocks; skipped introns and deletion gaps do not contribute covered bases or inflate insert length.
- Physical strand: sense, antisense, missing orientation and conflicting annotation, using the recovered P5-to-P7 library direction. Informative denominators and a confidence interval accompany the estimate.
- Splicing: spliced inserts, junction observations and agreement with annotated junctions. Annotation is available to the aligner, so annotated junction support is not independent experimental validation.
- Coverage: exon-concatenated gene-body profiles, a continuous 5′UTR–CDS–3′UTR metaplot, and supported 5′/3′ coverage imbalance. Insufficient coverage is reported explicitly.
- Composition concentration: observed gene counts, dominant genes and depth-dependent detection curves. These are library-unit summaries, not quantitative transcript abundance or deduplicated molecule counts.
- UMI evidence from supported automatic structure detection or a custom configuration: recovery status, exact coordinate/UMI groups and observed collisions. No UMI error correction, deduplication or complexity extrapolation is performed.

The same analysis is available for resolved index-defined sublibraries. Reports retain uncertain or low-depth outcomes instead of assigning a pass/fail result to every metric.

## RNA source reference evidence

A bundled public panel supplies an additional rRNA check even when reads map poorly to the selected host genome. It contains 66 representative mature rRNA sequences from human, mouse, *Escherichia coli*, *Bacillus subtilis*, *Pseudomonas aeruginosa* and *Staphylococcus aureus*. Human and mouse transcripts come from NCBI RefSeq; bacterial sequences are rRNA features extracted using NCBI assembly annotations. The [panel manifest](../workflow/resources/rna_sources/panel.json) records accessions, source URLs, coordinates, sequence hashes and the complete FASTA hash.

Each prepared insert competes across the panel using minimap2. An assignment requires at least 80% query coverage, 85% alignment identity and 30 matching bases. Reference organisms scoring within 95% of the best alignment are retained as ambiguous candidates. Reports preserve the full analysis-input denominator, thresholds and unassigned fraction for each sublibrary. A candidate organism is a reference-sequence match, not a definitive species or contamination diagnosis. This deliberately small panel cannot detect every RNA source, and panel percentages overlap host-genome annotation percentages; they must not be added together. Missing panel data or mapper produce an explicit unavailable result.

## Automatic internal-tag evidence

Within each resolved index-defined sublibrary, the preparer tests the published GRIP/eCLIP X1 structure in physical P5-to-P7 direction: a five-base random tag, fixed `CCTATAT` or `TGCTATT` barcode, RNA-derived insert, and ten-base P7 random tag. Detection requires enough units, repeated exact barcode support and diverse tags at both ends. Only a supported sublibrary is eligible for automatic trimming; individual uncertain units retain their sequence. Successful units record the P5 random tag and fixed barcode separately, recover the P7 N10 UMI with its quality, and remove the supported technical bases before alignment. Barcode evidence in one index does not activate trimming in another. The measured sequence structure is stronger evidence than a protocol name and does not establish the original chemistry by itself.

The physical structure is documented in [Sun et al., Nature Chemistry (2022)](https://doi.org/10.1038/s41557-022-01038-4) and its supplementary oligo table; P7 random-mer UMI handling follows the [ENCODE eCLIP protocol](https://www.encodeproject.org/documents/842f7424-5396-424a-a1a3-3f18707c3222/@@download/attachment/eCLIP_SOP_v1.P_110915.pdf). No random bases are inferred merely from low alignment or end composition.

## CLIP sequence preferences

CLIP motif discovery uses **HOMER 5.1** (`homer2 denovo`) on technically trimmed, unambiguously gene-assigned inserts oriented to the annotated RNA strand. rRNA and terminal soft-clipped query bases are excluded; hard-clipped records are omitted from motif discovery. Identical oriented sequences are collapsed for motif analysis only; the remaining QC counts are unchanged. At least 100 distinct sequences are required. Discovery searches widths 5, 6 and 8 on the forward RNA strand with eight dinucleotide-preserving shuffles per sequence, one CPU, a maximum of 2,000 sequences / 2 million bases, and a 90-second limit per width. An unavailable or failed engine is reported explicitly.

The report shows the leading motif logos, observed sequence support, shuffled-background support and enrichment. Exact consensus matches of at least six bases to a standard adapter (either strand) are flagged as adapter sequence matches, not interpreted as RBP specificity. Native HOMER log10 P values are retained as discovery scores in supporting details and `motifs.tsv`; they are not independent validation or motif-level FDR. Temporary target/background FASTA files are removed after discovery and never enter the downloadable report. FIMO scans supplied motifs and is not used as a de novo discovery replacement. The background does not reproduce IP/input biology or transcript abundance; peak calling, replicate IDR and single-base crosslink calling remain outside this release.

RNA/CLIP reports include an always-visible **Contamination screening** section for Mycoplasma and foreign-sequence screening, including total and sublibrary denominators. Previously disabled screens remain explicitly not run. Species-level foreign-sequence evidence remains in the candidate-screen section.

## STARlong and memory use

The runner builds **STARlong 2.7.11b** explicitly. The regular STAR executable has a different compiled read-length limit; replacing STARlong with ordinary STAR is not equivalent. Variable-length FASTQ sequences and qualities are retained. The RNA wrapper uses local spliced alignment, reduced indel penalties, bounded seeding/multimapping, and explicit minimum aligned support. Its full command and alignment counts are included in the report.

References are prepared with suffix-array sparsity 4, a preindex of at most 12 bases, an adaptive chromosome bin size, and embedded annotation with `sjdbOverhang=100`. These options exchange some speed for reduced memory. The genome-format version recorded by this STAR release is **2.7.4a**, distinct from the executable version.

Online mapping does not retain shared-memory indexes, perform two-pass junction insertion, or rebuild references. The workflow caps STAR at four threads. BAM sorting runs after alignment with a separate 256 MiB sorting buffer. The worker reserves the greater of its configured base memory, operator reservation and index-array sizes plus 3 GiB, rounded upward. Existing total-memory and concurrency limits still apply.

For the validated human reference, the three loaded index arrays occupy about **9.64 GiB**, and the worker reserves **13 GiB**. A synthetic human test with variable 50–10,000 bp queries ran within a 13 GiB container and used about 9.81 GiB peak mapper/sorter RSS. Actual requirements depend on the assembly, annotation, thread count and input; reservation is computed from each prepared index rather than assuming every human reference has the same size.

Source definitions: [STAR indexing parameters](https://github.com/alexdobin/STAR/blob/2.7.11b/source/parametersDefault), [compiled long-read limits](https://github.com/alexdobin/STAR/blob/2.7.11b/source/IncludeDefine.h), and [STAR build targets](https://github.com/alexdobin/STAR/blob/2.7.11b/source/Makefile).

## Prepare references as an operator

Use a catalog whose FASTA, GTF and chromosome sizes describe the same assembly. The script builds indexes locally, checks source hashes and chromosome sizes, writes a preparation manifest, and creates a separate administrator catalog. It does not download references or modify its input catalog.

```bash
python portal/scripts/prepare_star_references.py \
  --catalog /srv/ont-qc/references/catalog.admin.json \
  --output /srv/ont-qc/references/star-2.7.11b-sparse4 \
  --star /path/to/STARlong \
  --threads 8 --build-memory-gib 48
```

Use `--only hg38 mm39` to select references. Build memory is a one-time preparation limit, separate from online mapping memory. Build on a machine with enough available RAM and disk space. Completed indexes are reused only when their input hashes and preparation parameters agree; unfinished indexes remain in a staging directory and are not advertised as ready. Readiness requires the expected executable/index-format versions, sparsity, manifest and complete index files.

After reviewing the generated catalog, merge its `star_index` and `star_alignment_memory_bytes` fields into the deployment catalog and regenerate the public reference catalog. Keep source sequences and indexes outside the web image and mount them read-only for analysis jobs. Rebuild the runner from [Dockerfile.runner](../portal/deploy/Dockerfile.runner) when upgrading a deployment without STARlong.

## Standalone configuration

Add these fields to an existing valid configuration; retain the usual matching FASTA, annotation, chromosome sizes and library-structure settings:

```yaml
references:
  hg38:
    star_index: /path/to/prepared/star/hg38
    star_alignment_memory_bytes: 13958643712  # example; use preparation output
alignment:
  rna_mapper: starlong
samples:
  rna_library:
    type: rnaseq
    reference: hg38
    fastq: [/path/to/rna_library.fastq.gz]
  clip_library:
    type: clip
    reference: hg38
    fastq: [/path/to/clip_library.fastq.gz]
tools:
  starlong: /path/to/STARlong
```

When technical bases inside the extracted insert are known, optional per-sample `rna_trim_p5_bp` and `rna_trim_p7_bp` values remove fixed lengths at the **physical** P5/P7 ends before RNA alignment. Defaults are zero; the trim sides are exchanged for reverse-oriented units and the report records the operation. Nonzero manual trimming or custom `library_structure.umis` extraction disables automatic internal-tag trimming to prevent removing the same bases twice. Do not infer arbitrary linker or UMI lengths from a biological end bias. Custom UMI definitions remain optional.

Detailed evidence is supplied as JSON and downloadable tables for units, gene counts, junctions, profiles, rarefaction, and motifs. Use these denominators and evidence-status fields when comparing shallow libraries.

Cohort similarity is an inactive research prototype. Report generation does not run or display it.

## Small RNA

RNA-seq reports classify short inserts for any prepared reference. The classifier uses only generic resources: the host Bowtie 2 index, the GTF that RNA QC already reads, an optional RepeatMasker table and optional miRBase mature sequences. There are no organism-specific panels or rules. It reuses adapter reconstruction, sample index assignments and any configured RNA end trimming, and reads the prepared inserts directly, including units with multiple or no STAR hits. Orientations assume that the RNA sequence runs from P5 to P7.

The default `samples.<id>.small_rna: auto` runs the classifier if at least 50 units and at least half of the non-dimer units in the sample or any assigned sublibrary are 18–35 nt after preparation. This is a routing heuristic. Set the value to `"on"` for a smaller library or `"off"` to skip it. CLIP and single-cell workflows are unchanged.

### Prepare resources for a portal

Run the following from the repository root with Python 3.11 or later. Use a new output directory accessible to the worker. The script reads the operator catalog and writes a separate candidate. It leaves the active catalog untouched.

```sh
python3 portal/scripts/prepare_small_rna.py --download \
  --catalog catalog.admin.json --inputs cache/repeats --mature cache/mature.fa \
  --output references/small-rna-v1 --candidate catalog.next.json
```

The [source list](../portal/scripts/small_rna_sources.json) pins UCSC repeat tables, chromosome sizes and aliases by SHA-256. The script also checks the miRBase FASTA checksum. Omit `--download` to reuse the cache offline. Each reference needs its catalog ID, chromosome sizes and primary chromosomes. The script checks chromosome lengths, maps aliases and retains repeat names, classes and strands. Empty intervals and contigs outside the target assembly are skipped.

| Portal reference | RepeatMasker | miRBase code |
| --- | --- | --- |
| hg38 | hg38 | hsa |
| mm39 | mm39 | mmu |
| dm6 | dm6 | dme |
| ce11 | WBcel235 | cel |
| GRCz12ab | GRCz12ab | dre |
| ARS_UCD2 | ARS-UCD2.0 | bta |
| TAIR10 | TAIR10.1 | ath |
| sacCer3 | R64 | No mature entries in this snapshot |

Review the counts and hashes in `manifest.json` and the catalog changes. Back up the active catalog, replace it with the candidate while the worker is idle and restart the worker. New RNA-seq jobs use `small_rna_repeatmasker` for the normalized table. The separate single-cell `repeatmasker` setting stays intact. Existing RNA-seq catalogs can still use `repeatmasker` for .out files.

### Resources

```yaml
references:
  dm6:
    bowtie2_index: /path/to/bowtie2/dm6/index_prefix  # required, already used by the species screen
    repeatmasker: /path/to/dm6.fa.out.gz              # optional RepeatMasker .out, plain or gzip
    mirbase_mature: /path/to/mature.fa                # optional; overrides small_rna.mirbase_mature
    # small_rna_mirbase_species: dme                  # only for assemblies missing from the built-in map
    # small_rna_pirna: false                          # default: off for plants and fungi, on otherwise
small_rna:
  mirbase_mature: /path/to/mature.fa                  # shared by every reference
```

- UCSC distributes RepeatMasker tables as `<assembly>.fa.out.gz`. Contig names must match the Bowtie 2 index and GTF. If most placed loci lie on contigs the table never names, the report warns about a naming mismatch.
- The miRBase [mature.fa](https://www.mirbase.org/download/) contains sequences from multiple organisms. The workflow selects entries by organism code: `dme` for dm6, `hsa` for hg38, `mmu` for mm39, and so on. `small_rna.MIRBASE_SPECIES` holds the map; `small_rna_mirbase_species` overrides it.
- A missing optional resource removes the classes that depend on it, and the report names it. Without a Bowtie 2 index the panel reports that it is unavailable.
- Portal jobs mount `repeatmasker` and `mirbase_mature` read-only for RNA-seq. A catalog can share miRBase under the top-level `small_rna.mirbase_mature`.

### Classification

Each 18–35 nt unit with known bases and orientation enters exactly one class:

1. **Mature miRNA.** An exact match to an organism mature sequence comes first. miRNA-like matches keep the first eight bases and allow either one substitution or a 1–2 nt difference at the 3′ end. Variants may be sequencing errors as well as isomiRs. Equally good names share a count.
2. **Host placement.** Bowtie 2 aligns the full unit end to end on both strands with up to 101 reports. The allowed number of edits follows the random-match model of the species screen applied to the host genome alone (see [species screen](SPECIES_SCREEN.md)), capped at two; `species_composition.random_match_rate` sets the rate for both. All loci in the best edit stratum are kept. When the search reaches its cap, it is repeated with only the best edit level allowed, so a unit counts as placed in more than 100 loci only if its best loci exceed 100.
3. **Locus annotation.** Every best locus is annotated, and the highest class across loci wins: sense-strand structural RNA genes (rRNA, mt-rRNA, tRNA, snRNA, snoRNA) and RepeatMasker structural RNAs (including rRNA names filed under the generic class `RNA`, such as dm6 5S_DM), then GTF miRNA and piRNA genes, then mitochondrial mRNA exons, then transposable elements and other repeats, then protein-coding exons, lncRNAs, protein-coding introns, other genes and intergenic sequence.
4. **Repeat-derived units by length.** Units on a transposable element are piRNA candidates at 23–32 nt, siRNA-like at 20–22 nt and *other repeat* otherwise. These are sequence-evidence classes, not proof of biogenesis. Plants, green algae and fungi have no piRNA pathway: for references recognised by miRBase organism code or assembly name (`small_rna.has_pirna_pathway`), or with `small_rna_pirna: false` on the reference, repeat-derived units of 20–24 nt are siRNA-like and there are no piRNA classes.

Every class belongs to one RNA family, so screened units join the **RNA family distribution** with the classifier's family (miRNA, piRNA candidate, siRNA-like and repeat appear only when present). Two exceptions keep the earlier family: a unit assigned to rRNA by the independent rRNA source panel stays rRNA, and an unplaced unit keeps the STAR family when STAR assigned one, for example a spliced unit. `units.tsv.gz` keeps the STAR family in `genome_family`, and `small_rna_class` / `small_rna_placement` record the classifier result.

**Layout.** The RNA section starts with the family and region distributions. When the report includes *Small RNA composition*, it opens by default.

- Stacked bars show class proportions, screened counts and peak insert lengths for each library.
- *Insert length by class* starts with the whole sample. Use the selector to view a sublibrary. The adjacent line plot compares length distributions across libraries with screened inserts.
- Expand *Small RNA details* for the comparison table, top miRNAs and repeat families, genome placement, class counts and downloads.

Each library has one card. It shows the library's families and regions, then a folded *Small RNA classes* block with its own length distribution, top hits and placement, then the gene-level panels. With more than six libraries the comparison tables put one library on each row and the cards fold into one group.

The classifier computes no ping-pong profile: it applied to one kind of library in a subset of organisms.

A unit that fails placement and ends in CCA is tried again without those three bases, because mature tRNAs carry a non-templated CCA. It is kept only if the rest falls on a tRNA (`match` = `3prime_CCA`).

For a small RNA library (most units 18–35 nt), its card omits strand orientation, 5′/3′ coverage, the transcript metaplot and splice evidence, and the side-by-side transcript metaplots leave it out. A library with fewer covered genes than the minimum (20) shows one line instead of a metaplot. These panels need unique spliced alignments of longer inserts. The counts stay under *Counts, UMI and methods*.

### Placement outcomes

Units without a confident class are not lumped together. The placement table explains each one:

| Status | Meaning |
|---|---|
| One best locus / 2–100 loci | Placed; annotated as above |
| More than 100 loci | Placed in highly repeated sequence; the first 100 loci are annotated |
| Too divergent | The best full-length match has more edits than its length allows |
| No full-length match | No end-to-end alignment within two edits, often adapter remnants, junctions or foreign RNA |
| Too short | Below the shortest length that can be placed in this genome by chance less than 1% of the time |
| Not screened | Outside 18–35 nt, unknown bases or unknown orientation |

### Reading the results

- 1U and 10A fractions use piRNA candidates plus units in annotated piRNA genes. The antisense fraction uses piRNA candidates on repeats and refers to the RepeatMasker strand.
- `data/rna/<sample>/small_rna.tsv.gz` gives one row per non-dimer unit with class, family, target, placement, number of loci and, for a single locus, the zero-based 5′ coordinate. `small_rna_counts.tsv` contains counts and units per million screened (RPM) by library, class, family, target, match type and repeat orientation. The total is a separate scope. QC counts have no PCR deduplication.
- `summary.json` records the resources and their SHA-256 hashes, the placement policy and per-library statistics.
- Limitations: piRNA clusters are not annotated, so piRNAs outside repeats count as genic or intergenic unless the GTF has piRNA genes. Placement is ungapped, so indels count as edits.

### Species evidence in the RNA QC bars

When a species panel is configured, the RNA family and region bars of every library are coloured by the species screen call of each unit, the same calls as in *Species composition*: target genome, E. coli, other genome or ambiguous species. A unit without a species call still counts as target genome when it has a unique alignment there, or takes the rRNA source panel's organism; only when nothing else is known does it show the reason there is no confident match. Bars without species evidence (strand, splicing) use a separate colour. Without a panel they fall back to the rRNA source panel and unique alignments to the selected genome, and the rest is *Uncertain / unassigned*. `units.tsv.gz` records the call in `species_call`, `species_name` and `species_reason`.

### Species composition for small RNA

The species screen accepts short inserts with a length-aware rule shared by every workflow. See [species screen](SPECIES_SCREEN.md) for the rule, an example threshold calculation and the reasons shown for inserts without a confident match.
