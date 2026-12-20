# Shallow single-cell RNA QC (Beta)

The scRNA workflow takes a shallow ONT FASTQ from a finished sequencing library. It identifies supported assay layouts from their barcode positions and adjacent sequences, then measures the yield of gene-assigned molecules. In the portal, add your FASTQ, choose a prepared reference genome and select **Single cell** under **Library assay**. Each FASTQ produces its own report. The expected number of cells and matching short-read data are useful context if you have them, but neither is required.

## Run a sample

Use the project's RNA environment with Python, Matplotlib, STARlong, samtools and minimap2. Download the barcode files once. The downloader checks the SHA-256 of each file, and later analyses read the local copies.

```bash
python workflow/scripts/ont_qc.py prepare-scrna-barcodes --out refs/sc-barcodes

python workflow/scripts/ont_qc.py scrna \
  --fastq sample.fastq.gz --sample sample \
  --assembly danRer11 --gtf refs/danRer11/genes.gtf \
  --star-index refs/danRer11/star --barcodes refs/sc-barcodes \
  --threads 3 --out results/sample
```

Use a STAR index built from the same assembly and GTF. The RNA reference builder records the checksums of both, and the scRNA workflow checks them against the index manifest when there is one. The results record the GTF checksum, the chromosome dictionary checksum, the barcode file hashes, the input checksum and the STAR version. See the [RNA reference setup](RNA_BETA.md) and [UCSC zebrafish reference](https://hgdownload.soe.ucsc.edu/goldenPath/danRer11/bigZips/).

## Reconstruction and assay recognition

The standard adapter reconstruction handles reads in either orientation, splits concatemers, removes adapter dimers and assigns each unit to its physical i5/i7 library. Raw reads it cannot use are then searched for MGI Read 1 and Read 2 primer ends in the expected order. This fallback needs both ends and puts its units in a separate group without indexes. Cell barcodes are looked for relative to the Read 1 end of each unit.

| Candidate | Barcode evidence at its expected end | Independent structural evidence |
| --- | --- | --- |
| 10x Chromium 3′ v2, v3/v3.1, v4 or Multiome Gene Expression | Read 1 starts with a 16-base barcode from the corresponding on-list | A 10- or 12-base UMI followed by poly(T) |
| 10x Chromium 5′ v1/v2 or v3 | Read 1 starts with the corresponding 16-base barcode | A 10- or 12-base UMI followed by a template-switch sequence |
| MGI DNBelab C4 | Two 10-base barcode rounds, each in the C4 on-list | Linked layout with three intervening or flanking motifs, or the contiguous two-barcode layout, followed by a 10-base UMI and poly(T) |
| Parse Evercode WT, 58-base layout | Read 2 carries a 10-base UMI and three 8-base on-list barcodes at offsets 10, 30 and 50 | Two recurrent 12-base linkers between the rounds |

10x 3′ and 5′ chemistries with a shared barcode list are distinguished by the sequence after the UMI. For Parse, the detector learns the two linkers only from units matching all three barcode lists exactly. Each linker must recur in at least 60% of those independent reads. Both random-primed and poly(T)-primed inserts are eligible. The report names a layout only when the reads support it. Adding another kit needs a documented layout, its barcode list, and positive and negative controls. [10x library structures](https://kb.10xgenomics.com/s/article/360000939852-What-is-the-difference-between-Single-Cell-3-and-5-Gene-Expression-libraries) · [MGI C4 barcode definitions](https://github.com/MGI-tech-bioinformatics/DNBelab_C_Series_scRNA-analysis-software/blob/2b5c226c189ae24c1dc3ebab242e8cdd65a112f9/config/DNBelabC4_scRNA_readStructure.json) · [MGI read structures](https://mgi-tech-bioinformatics.github.io/DNBelab_C_Series_HT_scRNA-analysis-software/Document/site/en/doc/parameter/scRNA.html) · [Parse Read 2 layout and on-list](https://caltech-bioinformatics-resource-center.github.io/Tutorials/pages/technologies/parse.html).

Each physical library is judged on its own. A layout is called when at least 10 separate raw reads show the complete barcodes and anchor sequences, with at least 3 different barcode combinations, and the eligible units represent at least 5% of that library's raw reads. Exact barcode matches must also be at least three times as common at the expected end as at the opposite end. The report lists the exact and structure-supported counts for every candidate. If more than one layout qualifies, the call is mixed or ambiguous. If none does, the library is left unassigned. These thresholds decide which assay a library is; they are not cell calling.

## Read and molecule accounting

1. Resolve cell barcodes. For Parse and C4, accept at most one unambiguous, low-quality substitution (base Q ≤20) across all rounds. Parse also permits a one-base indel within each independently supported linker when the best decoding is unique. The 10x branch uses exact on-list barcodes.
2. Accept UMIs with A/C/G/T bases, mean base Q ≥15 and at least two distinct bases. Trim the barcode cassette, anchored poly(T) and supported terminal template-switch handles. An uninterrupted homopolymer at a primer boundary is trimmed as a single run. Retain cDNA of at least 30 bases. Truncated tags with an uncertain boundary are excluded.
3. Align trimmed cDNA to the selected assembly with the shared splice-aware STARlong workflow. Count a gene when there is one primary, uniquely placed MAPQ-pass alignment (default MAPQ 20) and one annotated gene on the expected strand. The report distinguishes multiple-locus, chimeric and unmapped cDNA.
4. Group observations by physical library, barcode combination, annotated gene and exact UMI. Both exonic and intronic evidence contribute to the inclusive count. A key with any exonic evidence also enters the exonic-only count. This gives both views when the cells-versus-nuclei preparation is unknown.
5. Report observed genes, UMIs, barcode ranks, mitochondrial and splice-junction evidence, regional coverage, and rarefaction through the observed sequencing depth. Rarefaction samples the countable gene-assigned units without replacement. Repeated keys measure resampling at the observed depth.

Units without an assigned index still count toward chemistry and alignment QC, but expression counts use assigned physical libraries by default. If you know the FASTQ comes from a single capture, pass `--single-capture` to pool matching barcode–gene–UMI keys across index groups. This mode rejects a FASTQ whose assigned libraries or detected layouts conflict.

For Parse, one well can have different first-round barcodes for poly(T) and random priming. If you have a verified map for your kit, pass it with `--parse-well-map wells.tsv`: a complete table with the columns `round1_barcode` and `well`. Without it, the output keeps the original three-round combinations. A rank plot dominated by barcodes seen once is still fine for library QC. Estimating recovered cells, doublets, cell types or differential expression needs more evidence than shallow data give.

## Outputs

The report opens with the same status cards, composition panels (when available), **ONT sequencing** and **Library quality** tables as the other QC reports. STARlong aligns trimmed cDNA for qualified units and the original insert for other non-dimer units. The opening uses all adapter-reconstructed mappable units. The RNA alignment, gene and UMI sections use only qualified cDNA. Additional native MGI units enter barcode analysis separately.

**Library identity** lists the reference assembly, assay, library mode and physical sample indexes. The top-pair percentage is the share of index-informative units supporting the most frequent pair. **Sublibrary composition** uses all reconstructed library units, including dimers, and shows the share assigned to each library. Ambiguous and unassigned indexes appear separately when present. Native unindexed units appear separately in chemistry detection.

Use **Edit names** beside Sublibrary composition or Physical indexes to label an assigned library. The report shows each name alongside its stable library ID. Online, names are saved with the shared report. In an offline report they are saved in your browser. Expand **Unresolved indexes** to see units with an unassigned or ambiguous index. These units still count toward the whole-library denominator.

**Chemistry detection** reports the fraction of non-dimer units in each sample-index group that match a barcode layout. For Parse, all three cell barcodes must match their lists and both intervening linkers must match at the expected Read 2 positions. An insert can meet those criteria even when its outer sample index is unresolved. The structure diagram uses the same P5-to-P7 orientation and read-start arrows as Chromatin. In the enlarged insert, Read 2 enters from the right and encounters the UMI first. Expand the evidence for the candidate kits and observed Parse linker sequences.

The **Support by library preparation** chart compares Parse Evercode WT, 10x Chromium and MGI DNBelab C4 across all reconstructed non-dimer units. Each unit counts once. Matches to several versions of the same family count toward that family. A unit matching different families goes into **Multiple families**. **No tested layout matched** includes units with incomplete or unrecognized barcode structure. The separate library-level chemistry call also requires support from distinct ONT reads and barcode combinations.

**Parse structure in unmatched units** takes that last group as its denominator. In each index group with a learned Parse linker pair, it checks BC3, linker 1, BC2, linker 2 and BC1 at their expected Read 2 positions, then searches nearby for shifted landmarks. Each unit gets one category. Intact surrounding features can localize a mismatch to a barcode or linker. Two ordered linkers can reveal a shift in position or spacing. Other combinations of landmarks provide partial support when the affected site is unclear. The same search at the opposite physical end provides a comparison.

Expand **Barcode, linker and end evidence** for the per-site counts. A near barcode is one substitution from a unique listed sequence. The nearby linker search allows one substitution, insertion or deletion per linker. Possible truncations include short inserts with surviving landmarks and inserts with barcode-supported landmarks unusually close to the reconstructed Read 2 boundary. A missing cassette prefix, an indel or a shifted reconstruction boundary can produce similar patterns. Where original read coordinates are available, the report also checks how much sequence continues beyond that boundary. These diagnostics do not change barcode decoding or gene and UMI counts.

**Species composition** compares the trimmed, barcode- and UMI-qualified cDNA against a local panel of Bowtie 2 genomes. Supply `--species-panel panel.json` or place `species-panel.json` beside the STAR index directory. Its `indexes` object maps each assembly name to a Bowtie 2 index prefix. Paths are relative to the panel file or absolute. If the host and panel assemblies have different names, map the host name to the corresponding same-species panel assembly in `assembly_aliases`. At least two genomes are required. `--bowtie2` selects the executable. The report includes all qualified cDNA, each physical index scope and a comparison excluding identified rRNA and mt-rRNA. Genomic local alignment can miss fragments spanning splice junctions.

**Transcript regions** uses uniquely aligned cDNA passing the configured MAPQ threshold. The figure divides the bases assigned to 5′ UTR, CDS or 3′ UTR among those three categories. The expanded table includes other exonic, intronic and intergenic bases and gives percentages of all aligned bases. The calculation uses matched CIGAR blocks, transcript strand and explicit or inferred UTRs. When transcripts overlap, each aligned base is counted once.

The **transcript metaplot** follows the spliced representative transcript from 5′ to 3′. The 5′ UTR, CDS and 3′ UTR each have 30 bins. Coverage in each bin is divided by its exonic width and by that gene’s mean coverage across its representative transcript. Genes are then averaged with equal weight. The band shows the standard error across genes. An annotated region with zero coverage contributes zeros. A gene missing the region is omitted from that region’s average. The descriptive curve includes genes supported by a single cDNA fragment.

The RNA family plot compares all barcode- and UMI-qualified cDNA with the multimapped subset. Each fragment contributes once per group, including unclassified fragments. The RNA-seq family classifier checks all reported genomic alignments. A qualifying match to the independent rRNA panel takes precedence. The gene and UMI matrix uses the original unique-alignment criteria.

Use `--rna-family-gtf` for a same-assembly annotation with explicit gene biotypes, and `--rna-source-panel` for an extended RNA-seq panel containing `panel.fa` and its checksum manifest `panel.json`. By default the workflow uses the STAR GTF and the bundled RNA-seq panel. A same-assembly UCSC table supplied with `--repeatmasker rmsk.txt.gz` adds repeat evidence. Each candidate locus is evaluated over its aligned bases. At least 50% coverage by rRNA repeats at every reported locus supports a repeat-based rRNA assignment. The evidence table shows partial and non-rRNA repeat overlaps separately.

| File | Contents |
| --- | --- |
| `report.html` | Self-contained report with aggregate chemistry evidence, stage denominators and figures |
| `summary.json` | Aggregate metrics, rank counts, rarefaction points and reference provenance |
| `rna_families.svg` | RNA family percentages for runs with qualified cDNA |
| `transcript_regions.svg` | Proportions and base counts for 5′ UTR, CDS and 3′ UTR when at least one base is assigned |
| `transcript_metaplot.svg` | Observed relative coverage along the representative transcript when coverage is available |
| `barcode_gene_counts.tsv.gz` | Sparse long-format matrix with physical library, barcode, gene ID, inclusive UMIs and exonic UMIs |

`--keep-work` also keeps the reconstruction tables, the trimmed cDNA FASTQ and the BAM. The report directory appears only after every step has succeeded. Use a new output path for each run.

The 10x barcode lists share entries by chance: about a tenth of the 3′ v2 barcodes are also 3′ v3 barcodes. Each unit therefore counts for one layout only, the one that explains the most reads, and a 10x list must hold the barcode of at least 25% of the units with its layout. Two layouts that explain the same units stay ambiguous. The Multiome Gene Expression list is installed by `prepare-sc-barcodes`; without it the report lists that kit as not installed. To recognise scRNA-seq, scATAC-seq and spatial libraries with one command, see [Recognising single-cell and spatial libraries](SC_RECOGNITION.md).

See [Single cell (Beta)](SC_RECOGNITION.md) for automatic recognition of scRNA-seq, scATAC-seq and spatial transcriptomics.
