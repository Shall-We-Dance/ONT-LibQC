# RNA QC · beta

RNA QC analyzes ONT reads of **finished NGS libraries**. The workflow first rebuilds each library insert from its adapters, then aligns it with a splice-aware aligner. One ONT read can contain several library units. The report counts reconstructed inserts and their alignments. Several inserts can come from the same original RNA molecule.

Select **RNA** for RNA-seq, CLIP-seq or small RNA-seq. Provide a FASTQ and a prepared reference, and leave library structure on automatic detection unless you need to override it. You don't have to enter the chemistry, selection method, target protein or strandedness. The report describes what is in the reads and does not name the protocol, because a low rRNA fraction, poly(A) ends or 3′ bias each fit more than one.

## What the report measures

- RNA composition: rRNA, mitochondrial rRNA and mRNA, tRNA, snRNA, snoRNA, protein-coding and other annotated RNA families. Reads with an ambiguous family or no family are shown as their own groups. A family that is missing from the annotation cannot be counted.
- Transcript regions: coverage of exons, introns, intergenic sequence, CDS, 5′UTR and 3′UTR. Only aligned bases are counted, so skipped introns and deletions add neither coverage nor insert length.
- Strand: sense, antisense, unknown orientation and conflicting annotation, based on the P5-to-P7 direction of each recovered unit. The estimate comes with the number of informative units and a confidence interval.
- Splicing: spliced inserts, the junctions seen and how many match annotated junctions. The aligner is given the annotation, so a match shows agreement with it, not independent confirmation of a junction.
- Coverage: gene-body profiles over concatenated exons, a continuous 5′UTR–CDS–3′UTR metaplot, and 5′/3′ coverage imbalance where there is enough data. When coverage is too low for a panel, the report says so.
- Gene concentration: genes detected, the dominant genes and how detection grows with depth. These count library units; they are not transcript abundances or deduplicated molecule counts.
- UMIs, when automatic detection finds a supported layout or you configure one: how many were recovered, groups that share coordinates and UMI, and collisions seen. UMIs are reported as read, with no error correction, deduplication or complexity estimate.

Each sublibrary resolved by its indexes gets the same analysis. Where the data are too shallow or unclear for a call, the report says so instead of forcing a pass or fail.

## RNA source reference evidence

A small public panel bundled with the workflow gives a second rRNA check, which still works when reads map poorly to the selected genome. It holds 66 representative mature rRNA sequences from human, mouse, *Escherichia coli*, *Bacillus subtilis*, *Pseudomonas aeruginosa* and *Staphylococcus aureus*. The human and mouse sequences come from NCBI RefSeq; the bacterial ones are rRNA features taken from NCBI assembly annotations. The [panel manifest](../workflow/resources/rna_sources/panel.json) lists accessions, source URLs, coordinates, sequence hashes and the hash of the whole FASTA.

Every prepared insert is aligned to the whole panel with minimap2. To be assigned, an insert needs at least 80% of its length aligned, 85% identity and 30 matching bases. Organisms that score within 95% of the best alignment are kept as ambiguous candidates. For each sublibrary the report gives the number of inserts analyzed, the thresholds and the unassigned fraction.

Two things to keep in mind. The panel is small on purpose: it names the closest of six organisms and cannot see other RNA sources, so read an organism as a candidate. And its percentages count some of the same reads as the genome annotation percentages, so do not add the two together. If the panel files or minimap2 are missing, the panel is shown as unavailable.

## Automatic internal-tag evidence

In each sublibrary, the workflow looks for the published GRIP/eCLIP X1 layout, read from P5 to P7: a five-base random tag, a fixed `CCTATAT` or `TGCTATT` barcode, the RNA insert, and a ten-base random tag at the P7 end. The layout is accepted only when there are enough units, the exact barcode recurs, and the random tags at both ends are diverse.

Trimming is decided per sublibrary: finding the barcode under one index does not switch on trimming under another. In a sublibrary that qualifies, units with the full layout have their technical bases removed before alignment. The P5 random tag and the fixed barcode are recorded separately, and the ten-base P7 tag is kept as the UMI with its base qualities. Units where the layout is unclear keep their full sequence. The call describes the sequences found in the reads; it is not a guess at which kit was used.

The layout is described in [Sun et al., Nature Chemistry (2022)](https://doi.org/10.1038/s41557-022-01038-4) and its supplementary oligo table, and the P7 random tag is handled as a UMI as in the [ENCODE eCLIP protocol](https://www.encodeproject.org/documents/842f7424-5396-424a-a1a3-3f18707c3222/@@download/attachment/eCLIP_SOP_v1.P_110915.pdf). Random tags are trimmed only when this layout is found. Poor alignment or unusual base composition at the ends is not enough.

## Sequence motif analysis

In **RNA → Advanced settings**, choose **Sequence motif analysis**. Standalone samples use `type: rnaseq` and `motif_analysis: auto`. Use `rnaseq` for all CLIP libraries. The former `clip` type and its aliases are no longer accepted.

- **Auto** runs the search only for sublibraries with GRIP/eCLIP X1 structure evidence. The whole-sample motif panel pools those same sublibraries. Unassigned inserts are included only when their group independently passes the structure check.
- **On** requests the search for every library. Use this for other CLIP layouts or when manual trimming or a custom UMI bypasses automatic detection.
- **Off** skips motif discovery. Both settings and the selected groups are recorded in `summary.json`.

Small RNA screening runs independently. For short CLIP fragments, choose **Small RNA screening → Off** to keep the original STAR family assignments.

Motifs are found with **HOMER 5.1** (`homer2 denovo`). The input is the set of inserts that have had their technical bases trimmed, are assigned to exactly one gene and are turned to the annotated RNA strand. rRNA, soft-clipped bases at the ends and hard-clipped records are left out. Identical sequences are collapsed for the motif search only; all other QC counts are unchanged. The search needs at least 100 distinct sequences. It looks for motifs 5, 6 and 8 bases wide on the forward RNA strand, against eight shuffles of each sequence that preserve its dinucleotide content, with one CPU, at most 2,000 sequences or 2 million bases, and 90 seconds per width. If HOMER is missing or fails, the report says so.

The report shows the top motif logos with their support in the inserts, their support in the shuffled background and the enrichment. A motif whose consensus matches a standard adapter exactly over six or more bases, on either strand, is flagged as adapter sequence so that it is not mistaken for protein binding. HOMER's own log10 P values are given as discovery scores in the supporting details and in `motifs.tsv`. They rank motifs within one search and are not a false discovery rate. The temporary target and background FASTA files are deleted after the search and are not part of the downloadable report.

Keep the limits of this panel in mind. The background is shuffled sequence, so it does not account for transcript abundance or for what an input control would show. Peak calling, replicate IDR and single-base crosslink sites are not part of this release. FIMO scans for motifs you already have and is not used here as a replacement for de novo discovery.

RNA reports always show a **Contamination screening** section for the Mycoplasma and foreign-sequence screens, with the number of inserts screened in the total library and in each sublibrary. A screen that was switched off is shown as not run. Per-species results stay in the candidate-screen section.

## STARlong and memory use

The runner image builds **STARlong 2.7.11b**. Use STARlong, not the regular STAR executable, which is compiled with a different read-length limit. Reads keep their full, variable length and their qualities. The RNA wrapper runs local spliced alignment with lower indel penalties, limits on seeding and multimapping, and a minimum aligned length. The full command and the alignment counts are in the report.

References are prepared with suffix-array sparsity 4, a preindex of at most 12 bases, an adaptive chromosome bin size, and embedded annotation with `sjdbOverhang=100`. These options trade some speed for lower memory. The index records genome format version **2.7.4a**. That is what this STAR release writes; it is not the executable version.

Online mapping keeps no index in shared memory, runs a single pass without inserting new junctions, and never rebuilds a reference. STAR uses at most four threads. BAM sorting runs after alignment with its own 256 MiB buffer. For each job the worker reserves the largest of three values, rounded up: its configured base memory, the operator's reservation, and the size of the index arrays plus 3 GiB. The server's total-memory and concurrency limits still apply.

For the validated human reference, the three index arrays take about **9.64 GiB** once loaded, and the worker reserves **13 GiB**. A synthetic human test with reads of 50–10,000 bp ran inside a 13 GiB container and peaked at about 9.81 GiB for the mapper and sorter. Your numbers depend on the assembly, annotation, thread count and input, which is why the reservation is calculated from each prepared index.

Source definitions: [STAR indexing parameters](https://github.com/alexdobin/STAR/blob/2.7.11b/source/parametersDefault), [compiled long-read limits](https://github.com/alexdobin/STAR/blob/2.7.11b/source/IncludeDefine.h), and [STAR build targets](https://github.com/alexdobin/STAR/blob/2.7.11b/source/Makefile).

## Prepare references as an operator

Start from a catalog whose FASTA, GTF and chromosome sizes all describe the same assembly. The script builds the indexes locally, checks source hashes and chromosome sizes, writes a preparation manifest and creates a new administrator catalog. It downloads nothing and leaves the input catalog as it is.

```bash
python portal/scripts/prepare_star_references.py \
  --catalog /srv/ont-qc/references/catalog.admin.json \
  --output /srv/ont-qc/references/star-2.7.11b-sparse4 \
  --star /path/to/STARlong \
  --threads 8 --build-memory-gib 48
```

Use `--only hg38 mm39` to build a subset. `--build-memory-gib` limits memory for this one-time build; it is separate from the memory used for mapping later. Build on a machine with enough free RAM and disk space. A finished index is reused only if its input hashes and build parameters still match. An unfinished index stays in a staging directory and is not offered to users. An index counts as ready when it has the expected STAR and index-format versions, the expected sparsity, a manifest and all its files.

Review the generated catalog, then copy its `star_index` and `star_alignment_memory_bytes` fields into the deployment catalog and regenerate the public reference catalog. Keep source sequences and indexes outside the web image and mount them read-only for analysis jobs. If your deployment predates STARlong, rebuild the runner from [Dockerfile.runner](../portal/deploy/Dockerfile.runner).

## Standalone configuration

Add these fields to a working configuration. The usual FASTA, annotation, chromosome sizes and library-structure settings stay as they are:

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
    type: rnaseq
    motif_analysis: "on"
    small_rna: "off"
    reference: hg38
    fastq: [/path/to/clip_library.fastq.gz]
tools:
  starlong: /path/to/STARlong
```

If you know that the extracted insert starts or ends with technical bases, set the per-sample `rna_trim_p5_bp` and `rna_trim_p7_bp` to remove a fixed number of bases from the **physical** P5 and P7 ends before alignment. Both default to zero. For a unit in the reverse orientation the two sides are swapped, and the report records the trimming. Setting either value, or configuring `library_structure.umis`, turns off automatic internal-tag trimming so that the same bases are not removed twice. Use these settings only for bases you know are technical; a base bias at the ends of the inserts is not a reason to trim. Custom UMI definitions are optional.

The numbers behind the report are available as JSON and as downloadable tables for units, gene counts, junctions, profiles, rarefaction and motifs. When you compare shallow libraries, look at the counts each percentage is based on and the status recorded for each metric.

Cohort similarity is a research prototype that is switched off. Reports neither compute nor show it.

## Small RNA

RNA-seq reports classify short inserts for any prepared reference. The classifier uses only generic resources: the selected host index, the GTF that RNA QC already reads, an optional RepeatMasker table and optional miRBase mature sequences. There are no organism-specific panels or rules. It reuses adapter reconstruction, sample index assignments and any configured RNA end trimming, and reads the prepared inserts directly, including units with multiple or no STAR hits. Orientations assume that the RNA sequence runs from P5 to P7.

The default `samples.<id>.small_rna: auto` runs the classifier if at least 50 units and at least half of the non-dimer units in the sample or any assigned sublibrary are 18–35 nt after preparation. This is a routing heuristic. Set the value to `"on"` for a smaller library or `"off"` to skip it. In the portal, use **RNA → Advanced settings → Small RNA screening**.

**Small RNA aligner** controls only the 18–35 nt screen. Set `samples.<id>.small_rna_mapper` to `bowtie2` (default) or `starlong`. The latter uses the host STAR index for a separate end-to-end alignment with splicing disabled. The main RNA alignment continues to use STARlong with splicing enabled.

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
    bowtie2_index: /path/to/bowtie2/dm6/index_prefix  # default short-insert screen and species screen
    star_index: /path/to/STAR/dm6                     # main RNA alignment and optional STARlong screen
    repeatmasker: /path/to/dm6.fa.out.gz              # optional RepeatMasker .out, plain or gzip
    mirbase_mature: /path/to/mature.fa                # optional; overrides small_rna.mirbase_mature
    # small_rna_mirbase_species: dme                  # only for assemblies missing from the built-in map
    # small_rna_pirna: false                          # default: off for plants and fungi, on otherwise
small_rna:
  mirbase_mature: /path/to/mature.fa                  # shared by every reference
```

- UCSC distributes RepeatMasker tables as `<assembly>.fa.out.gz`. Contig names must match the selected index and GTF. If most placed loci lie on contigs the table never names, the report warns about a naming mismatch.
- The miRBase [mature.fa](https://www.mirbase.org/download/) contains sequences from multiple organisms. The workflow selects entries by organism code: `dme` for dm6, `hsa` for hg38, `mmu` for mm39, and so on. `small_rna.MIRBASE_SPECIES` holds the map; `small_rna_mirbase_species` overrides it.
- A missing optional resource removes the classes that depend on it, and the report names it. Without the selected index the panel reports that it is unavailable.
- Portal jobs mount `repeatmasker` and `mirbase_mature` read-only for RNA-seq. A catalog can share miRBase under the top-level `small_rna.mirbase_mature`.

### Classification

Each 18–35 nt unit with known bases and orientation enters exactly one class:

1. **Mature miRNA.** An exact match to an organism mature sequence comes first. miRNA-like matches keep the first eight bases and allow either one substitution or a 1–2 nt difference at the 3′ end. Variants may be sequencing errors as well as isomiRs. Equally good names share a count.
2. **Host placement.** Both aligners search both strands end to end. The allowed number of edits follows the random-match model of the species screen applied to the host genome alone (see [species screen](SPECIES_SCREEN.md)), capped at two; `species_composition.random_match_rate` sets the rate for both. The classifier keeps the reported loci with the fewest edits. Bowtie 2 repeats searches that reach 101 hits at the best edit level. STARlong reports only top-scoring alignments and suppresses coordinates above 100 hits. Repetitive inserts may therefore receive different annotations.
3. **Locus annotation.** Every best locus is annotated, and the highest class across loci wins: sense-strand structural RNA genes (rRNA, mt-rRNA, tRNA, snRNA, snoRNA) and RepeatMasker structural RNAs (including rRNA names filed under the generic class `RNA`, such as dm6 5S_DM), then GTF miRNA and piRNA genes, then mitochondrial mRNA exons, then transposable elements and other repeats, then protein-coding exons, lncRNAs, protein-coding introns, other genes and intergenic sequence.
4. **Repeat-derived units by length.** A transposable element (TE) match becomes a piRNA candidate or siRNA-like unit according to the selected sizes. Other lengths stay in *other repeat*. The piRNA size filter also applies to annotated piRNA loci. These labels describe sequence evidence.

### Small RNA length settings

In RNA, open **Advanced settings → Small RNA lengths**. Leave a field blank to follow the reference. Standalone samples accept `pirna_lengths: "23-29"` and `sirna_lengths: "21"`. Values are inclusive and support comma-separated sizes and ranges between 18 and 35 nt. The sets must be disjoint.

| Reference | piRNA (nt) | siRNA-like (nt) | Basis |
| --- | --- | --- | --- |
| dm6 | 23–29 | 21 | [Fly transposon small RNAs](https://pmc.ncbi.nlm.nih.gov/articles/PMC3136478/) |
| hg38, mm39 | 24–32 | 20–22 | [Mammalian small RNA size classes](https://pmc.ncbi.nlm.nih.gov/articles/PMC8698561/) |
| ARS_UCD2 | 24–32 | 20–22 | [Bovine testis](https://pubmed.ncbi.nlm.nih.gov/26911426/) and [oocytes](https://pubmed.ncbi.nlm.nih.gov/27965401/) |
| GRCz12ab | 25–30 | 20–22 | [Zebrafish piRNAs](https://pmc.ncbi.nlm.nih.gov/articles/PMC3334700/) |
| ce11 | 21 | 22, 26 | [21U, 22G and 26G RNAs](https://pmc.ncbi.nlm.nih.gov/articles/PMC5328689/) |
| TAIR10 | Off | 21, 22, 24 | [Arabidopsis Pol IV products](https://pmc.ncbi.nlm.nih.gov/articles/PMC7061992/) |
| sacCer3 | Off | Off | [Loss of RNAi in budding yeast](https://pubmed.ncbi.nlm.nih.gov/21921191/) |

These are screening presets. The vertebrate 20–22 nt window allows one nucleotide either side of a typical 21 nt siRNA. Tissue and preparation can shift size profiles. Size alone cannot establish a pathway or distinguish 22G and 26G biogenesis. The screen does not select for a leading U before measuring 1U.

Every class belongs to one RNA family, so screened units join the **RNA family distribution** with the classifier's family (miRNA, piRNA candidate, siRNA-like and repeat appear only when present). Two exceptions keep the earlier family: a unit assigned to rRNA by the independent rRNA source panel stays rRNA, and an unplaced unit keeps the STAR family when STAR assigned one, for example a spliced unit. `units.tsv.gz` keeps the STAR family in `genome_family`, and `small_rna_class` / `small_rna_placement` record the classifier result.

**Layout.** The RNA section starts with the family and region distributions. When the report includes *Small RNA composition*, it opens by default.

- Stacked bars show class proportions, screened counts and peak insert lengths for each library.
- *Insert length by class* starts with the whole sample. Use the selector to view a sublibrary.
- Expand *Small RNA details* for the comparison table, top miRNAs and repeat families, genome placement, class counts and downloads.

Each library has one card. It shows the library's families and regions, then a folded *Small RNA classes* block with its own length distribution, top hits and placement, then the gene-level panels. The summary tables list one sublibrary per row. With more than six sublibraries, the cards fold into one group.

For repeat-derived piRNA candidates, the strand table reports how many sequence pairs have a 10 nt overlap, a feature of ping-pong amplification.

A unit that fails placement and ends in CCA is tried again without those three bases, because mature tRNAs carry a non-templated CCA. It is kept only if the rest falls on a tRNA (`match` = `3prime_CCA`).

For a small RNA library (most units 18–35 nt), its card omits strand orientation, 5′/3′ coverage, the transcript metaplot and splice evidence, and the side-by-side transcript metaplots leave it out. A library with fewer covered genes than the minimum (20) shows one line instead of a metaplot. These panels need unique spliced alignments of longer inserts. The counts stay under *Counts, UMI and methods*.

### Placement outcomes

Units without a confident class are not put into one group. The placement table gives the reason for each:

| Status | Meaning |
|---|---|
| One best locus / 2–100 loci | Placed; annotated as above |
| More than 100 loci | Bowtie 2 annotates the first 100 loci. STARlong flags highly repeated units without locus annotations. |
| Too divergent | The best full-length match has more edits than its length allows |
| No full-length match | No end-to-end alignment within two edits, often adapter remnants, junctions or foreign RNA |
| Too short | Below the shortest length that can be placed in this genome by chance less than 1% of the time |
| Not screened | Outside 18–35 nt, unknown bases or unknown orientation |

### Reading the results

- 1U and 10A fractions use all size-selected piRNA candidates, including annotated piRNA loci. The total includes unassigned units. A zero denominator displays a dash. The antisense fraction uses piRNA candidates on repeats and refers to the RepeatMasker strand.
- `data/rna/<sample>/small_rna.tsv.gz` gives one row per non-dimer unit with class, family, target, placement, number of loci and, for a single locus, the zero-based 5′ coordinate. `small_rna_counts.tsv` contains counts and units per million screened (RPM) by library, class, family, target, match type and repeat orientation. The total is a separate scope. QC counts have no PCR deduplication.
- **TE-derived piRNA candidates** shows sense and antisense counts relative to the TE strand. Each 1U and 10A percentage uses the corresponding strand count. Ambiguous orientations and unassigned units are excluded. The assigned total pools counts across libraries. The [10 nt pairs](https://pmc.ncbi.nlm.nih.gov/articles/PMC5295597/) column counts distinct sequence pairs with a 10 nt 5′ overlap on opposite strands of the same RepeatMasker interval. Repeated copies count once per library. Units with more than 100 best loci are excluded from pairing. The table is omitted for C. elegans, references without a piRNA pathway and missing repeat tables.
- `summary.json` records the resources and their SHA-256 hashes, the placement policy and per-library statistics.
- Two limits to know about. piRNA clusters are not annotated, so piRNAs outside repeats count as genic or intergenic unless the GTF has piRNA genes. Placement allows no gaps, so an insertion or deletion counts as edits.

### Species evidence in the RNA QC bars

When a species panel is configured, the RNA family and region bars of every library are coloured by the species screen call of each unit, the same calls as in *Species composition*: target genome, E. coli, other genome or ambiguous species. A unit without a species call still counts as target genome when it has a unique alignment there, or takes the rRNA source panel's organism; only when nothing else is known does it show the reason there is no confident match. Bars without species evidence (strand, splicing) use a separate colour. Without a panel they fall back to the rRNA source panel and unique alignments to the selected genome, and the rest is *Uncertain / unassigned*. `units.tsv.gz` records the call in `species_call`, `species_name` and `species_reason`.

### Species composition for small RNA

The species screen accepts short inserts with a length-aware rule shared by every workflow. See [species screen](SPECIES_SCREEN.md) for the rule, an example threshold calculation and the reasons shown for inserts without a confident match.
