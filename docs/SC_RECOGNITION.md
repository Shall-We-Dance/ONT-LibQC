# Recognising single-cell and spatial libraries (Beta)

The `sc` command takes one shallow ONT FASTQ and works out what the library is before analysing it:

- the **library type**: scRNA-seq, scATAC-seq or spatial transcriptomics;
- the **platform and kit**, for example 10x Chromium Single Cell 3′ v3 or Parse Evercode WT;
- the **barcoding**: where the barcode and UMI sit, how long they are, and which barcode list they come from.

It then runs the matching workflow: [scRNA](SCRNA_QC.md), [scATAC](SCATAC_QC.md) or [spatial](SPATIAL_QC.md). You do not name the type.

This command is available in **Single cell (Beta)** on references with the full barcode set and both aligners.

## Run a sample

Prepare the barcode lists once. One directory serves every single-cell command. The downloader verifies the SHA-256 of each file, and later runs read them locally.

```bash
python workflow/scripts/ont_qc.py prepare-sc-barcodes --out refs/sc-barcodes

python workflow/scripts/ont_qc.py sc \
  --fastq sample.fastq.gz --sample sample --assembly mm39 \
  --star-index refs/mm39/star --gtf refs/mm39/genes.gtf \
  --bowtie2-index refs/mm39/bowtie2/mm39 --chrom-sizes refs/mm39/mm39.chrom.sizes \
  --barcodes refs/sc-barcodes --threads 8 --out results/sample
```

Give the references of both kinds when you do not know the type: scRNA-seq and spatial libraries align with STARlong (`--star-index`, `--gtf`), scATAC-seq libraries with Bowtie 2 (`--bowtie2-index`, `--chrom-sizes`). If the recognised type needs a reference you did not give, the command stops and names it. The options of the three workflows apply here too, such as `--species-panel`, `--rna-family-gtf` and `--single-capture`. `--layout` with `--barcode-positions` adds a custom array to the layouts tested.

`--type scrna`, `--type scatac` or `--type spatial` sets the type by hand. The reads are still tested, and the report shows what they support.

## What is recognised

| Library type | Platform and kit | Barcoding | Barcode list |
| --- | --- | --- | --- |
| scRNA-seq | 10x Chromium Single Cell 3′ v2 | 16-base barcode, 10-base UMI, poly(T) at the start of Read 1 | `737K-august-2016` |
| scRNA-seq | 10x Chromium Single Cell 3′ v3 / v3.1 | 16-base barcode, 12-base UMI, poly(T) | `3M-february-2018` |
| scRNA-seq | 10x Chromium Single Cell 3′ v4 (GEM-X) | 16-base barcode, 12-base UMI, poly(T) | `3M-3pgex-may-2023` |
| scRNA-seq | 10x Chromium Multiome Gene Expression | 16-base barcode, 12-base UMI, poly(T) | `737K-arc-v1` (GEX) |
| scRNA-seq | 10x Chromium Single Cell 5′ v1 / v2 | 16-base barcode, 10-base UMI, template-switch sequence | `737K-august-2016` |
| scRNA-seq | 10x Chromium Single Cell 5′ v3 (GEM-X) | 16-base barcode, 12-base UMI, template-switch sequence | `3M-5pgex-jan-2023` |
| scRNA-seq | MGI DNBelab C4 | Two 10-base barcodes, linked or adjacent, 10-base UMI, poly(T) | C4 lists |
| scRNA-seq | Parse Evercode WT | 10-base UMI and three 8-base barcodes with two linkers, read from the Read 2 end | Parse v3 lists |
| scATAC-seq | 10x Chromium Single Cell ATAC | 16-base barcode between P5 and Read 1 (the i5 position) | `737K-cratac-v1` |
| scATAC-seq | 10x Chromium Multiome ATAC | 16-base barcode and the spacer `CGCGTCTG` at the i5 position | `737K-arc-v1` (ATAC) |
| Spatial | 10x Visium, barcode sets v1/v2, v3/v4 and v5 | 16-base barcode, 12-base UMI, poly(T) at the start of Read 1 | Visium position tables |
| Spatial | A custom array (`--layout`, `--barcode-positions`) | As you describe it | Your table |

Multiome Gene Expression is new with this command. Its list is optional for the `scrna` command, so a barcode directory made earlier still works there; the report then lists the kit as not installed.

## How the library is recognised

The first 3,000 reads are tested (`--probe-reads` changes this). Each read is cut into library units twice: as the RNA workflows cut it, between the two read primers, and as the scATAC workflow reads it, with the bases between P5 and Read 1 kept. Every layout in the table is then tested on those units.

A unit supports a kit when it carries the kit's whole layout with a barcode from the kit's list. A kit is recognised when:

- at least 10 reads, 3 different barcodes and 5% of the reads support it;
- listed barcodes are at least three times as common where the barcode belongs as in the control position (the other end of the unit, or the other orientation);
- its list holds the barcode of at least 25% of the units that carry its layout.

Two rules keep kits apart whose lists share barcodes by chance. About a tenth of the 3′ v2 barcodes are also on the 3′ v3 list, and about a tenth of the Multiome GEX barcodes are on the 3′ v4 list.

- **Each unit counts for one kit.** Kits are taken in order of the reads they explain, and a later kit keeps only the units that no earlier kit explains. A 3′ v2 library is therefore v2, and the v3 list is reported as explained by another kit.
- **Two kits that explain the same units stay ambiguous.** A second kit that meets the raw thresholds but lacks independent support remains a competing explanation if it matches at least half the units of the first kit. It does not establish a second library type. If competing types have equal read support, neither decides the type.

The library type is the type of the recognised kit. The same rule is used inside each workflow, where every sample index is tested on all its reads.

The 10x gene-expression kits, Multiome GEX and Visium all read as a 16-base barcode, a UMI and poly(T). Only the barcode list tells them apart, which is why a spatial library is recognised here and not by its layout alone.

### A file with two library types

If kits of two types have independent support, the report names both. It analyses the type with more reads and says how to run the other one with `--type`. This happens when a Multiome gene-expression and ATAC library are pooled on one flow cell. One run produces one report.

### When nothing is recognised

The report says so and describes the reads without any barcode list:

- **Anchor**: where poly(T) or the 10x template-switch sequence starts in Read 1 or at the Read 2 end, when at least 30% of units have it within one base of the same position.
- **Barcode**: how many leading bases repeat between reads. Among reads that agree on the first bases of a barcode, most agree on the next base too. In a UMI only a quarter do. The barcode ends where that changes. Three checks keep other repeats out. At least a tenth of the reads must share their start with another read, so copies of a few molecules do not count. The repeats must come from many sequences, so a primer handle or a sample index does not count. And the bases after the barcode must differ, so fragments of an abundant RNA, which agree for their whole length, do not count.
- **UMI**: the bases between the barcode and the anchor.
- **Fixed stretches** inside the barcode, such as a linker between two barcode parts.
- The same test on the bases between P5 and Read 1 of tagmentation units.

The result is written in the layout grammar of the workflows, for example `B12 U8 T` or `B16 L:CGCGTCTG`. With a position table, a layout like this can be given to the spatial workflow as a custom array. The description finds barcodes that start an end. It does not find a barcode that follows a UMI, and it needs each barcode in several of the tested reads, so a library of tens of thousands of cells may show none.

An unrecognised library is still analysed. It gets the chromatin sections when most of its units carry tagmentation adapters or a barcode at the i5 position and no poly(T) or template-switch anchor, and the RNA sections otherwise. If you gave references of one kind only, those sections are used. The report says which sections it chose and why, and its header reads "Single cell or spatial · not recognised".

## What the report shows

The barcode-layout section of each report opens with the result: **Library type**, **Platform**, **Kit** and **Barcoding**, and how many of the tested reads carry that layout with a listed barcode. Expand **How the library type was recognised** for every layout tested: the units with its layout, the units with a listed barcode, the reads, and the result. The same fold gives the description without a barcode list, which should agree with the kit.

`summary.json` holds the result under `recognition`.

## What was tested

Recognition was run on the first 3,000 reads of seventeen libraries on the test machine. Reads marked simulated have real inserts with simulated adapters or barcodes; see the [scATAC](SCATAC_QC.md#what-was-tested) and [spatial](SPATIAL_QC.md#what-was-tested) pages. The 10x gene-expression libraries were made by giving each spot of the public Visium nanopore reads one barcode of the kit's list.

| Library | Recognised as | Reads with the layout and a listed barcode | Without a list |
| --- | --- | --- | --- |
| Fly testis, 10x Multiome ATAC (simulated adapters) | scATAC-seq · Multiome ATAC | 2,140 of 2,980 | `B16 L:CGCGTCTG` |
| Fly testis, 10x ATAC (simulated adapters) | scATAC-seq · Single Cell ATAC | 2,228 of 2,979 | `B16` |
| Mouse olfactory bulb, Visium (simulated outer adapters) | Spatial · Visium v1/v2 | 1,495 of 2,781 | `B16 U12 T` |
| Zebrafish, Parse Evercode WT (real library) | scRNA-seq · Parse Evercode WT | 1,633 of 2,478 | no barcode at the start of an end |
| 10x 3′ v2 (simulated barcodes) | scRNA-seq · 3′ v2 | 976 of 2,787 | `B16 U10 T` |
| 10x 3′ v3 (simulated barcodes) | scRNA-seq · 3′ v3 / v3.1 | 1,026 of 2,795 | `B16 U12 T` |
| 10x 3′ v4 (simulated barcodes) | scRNA-seq · 3′ v4 | 993 of 2,784 | `B16 U12 T` |
| 10x Multiome GEX (simulated barcodes) | scRNA-seq · Multiome Gene Expression | 944 of 2,782 | `B16 U12 T` |
| Multiome GEX and ATAC mixed | scATAC-seq and scRNA-seq | 842 and 597 of 2,876 | both |
| Made-up 16-base barcodes, 12-base UMI | Not recognised | none | `B16 U12 T` |
| Made-up 12-base barcodes, 8-base UMI | Not recognised | none | `B12 U8 T` |
| Bulk chromatin library (HL240) | Not recognised | none | nothing barcode-like |
| Bulk Micro-C library (HL120) | Not recognised | none | nothing barcode-like |
| Four more bulk libraries: a chromatin pool, an RNA pool, a small RNA library, a 55-read sample | Not recognised | none | nothing barcode-like |

Before the two rules on shared barcodes, the scRNA workflow called the 3′ v2 library mixed or ambiguous and the Multiome GEX library 3′ v4.

In the simulated gene-expression libraries about a third of the reads have a listed barcode. In the source reads, a third of the spot barcodes are more than one base away from any listed spot, and those reads were given a barcode that is on no list.

## Limits

- No real ONT run of a finished 10x gene-expression, 10x ATAC or Visium library has been tested. The 10x 5′ and MGI C4 layouts are covered by unit tests only.
- A kit that is not in the table is described, not analysed by barcode. Visium HD, Stereo-seq, Curio, BD Rhapsody and others have no entry yet. A new kit needs a sourced layout and a checksum-pinned barcode list.
- One run analyses one library type. A file with two types needs a second run with `--type`.
- Recognition adds about a minute, because the first reads are reconstructed twice.
