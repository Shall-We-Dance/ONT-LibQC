<p><img src="portal/static/mark.svg" width="40" height="40" alt=""></p>

# ONT-LibQC

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23481973.svg)](https://doi.org/10.5281/zenodo.23481973)

[Web server](https://ontlibqc.org) · [Example reports](https://ontlibqc.org/example/index.html) · [Run locally](#run-your-data) · [Self-hosting](portal/README.md) · [Citation](#citation)

ONT-LibQC uses shallow Oxford Nanopore sequencing to check finished **NGS libraries** before deep sequencing. It reconstructs library molecules from ONT reads so you can inspect adapter structure, spot adapter dimers and compare fragment sizes. For pooled libraries, it identifies i5/i7 index pairs and shows how much each sublibrary contributes to the pool.

With the relevant reference panels, you can also [check species composition](docs/SPECIES_SCREEN.md), look for unexpected species and screen for Mycoplasma and spike-ins.

## What can I check in my library?

| Library type | What to look for |
| --- | --- |
| **Chromatin** (ATAC-seq, ChIP-seq, CUT&RUN, CUT&Tag) | Compare enrichment across promoters and gene bodies. Inspect coverage around transcription start and end sites or regions from your own BED file. |
| **Micro-C** | Assess digestion from MNase fragment sizes and inspect ligation junctions. Follow pairs through filtering and compare cis and trans contacts. |
| [**RNA**](docs/RNA_BETA.md) (Beta) | Compare RNA family proportions, check ribosomal RNA abundance and inspect coverage across the 5′ UTR, coding sequence and 3′ UTR. |
| [**Small RNA**](docs/RNA_BETA.md#small-rna) (within RNA, Beta) | Compare insert lengths by RNA class and sublibrary. Explore mature miRNAs, piRNA candidates and siRNA-like sequences. |
| [**CLIP-seq**](docs/RNA_BETA.md#sequence-motif-analysis) (within RNA, Beta) | Examine RNA composition, strand bias, insert endpoints and enriched sequence motifs. |
| [**Single cell**](docs/SC_RECOGNITION.md) (Beta) | Detect scRNA-seq, scATAC-seq or spatial transcriptomics. Inspect barcode recovery, gene and UMI counts, ATAC fragments and TSS enrichment, or spatial maps as applicable. |

## Try it online

Upload FASTQ files at **[ontlibqc.org](https://ontlibqc.org)**, then choose a reference and assay for each library. Email is optional: the private task link is all you need to get back to your results, so save it. The server accepts up to 16 files per batch, 50 MB each, and keeps reports for 180 days. Do not upload patient data or other sensitive personal data.

Library structure is detected automatically for single- and dual-index libraries, including TruSeq single-index adapters, where P5 and Read 1 overlap. If no index is found at one end, the report shows it as unknown instead of assuming there is none. Use **Customize** for fixed-length UMIs or custom adapters. [Help](https://ontlibqc.org/help) explains the settings, the input limits and how to read the results.

| Example | Reference | Report contents |
| --- | --- | --- |
| [HL240 - Chromatin](https://ontlibqc.org/example/samples/HL240.html) | hg38 | Library size, gene coverage and custom BED profiles |
| [HL120 - Micro-C](https://ontlibqc.org/example/samples/HL120.html) | dm6 | Pairtools categories, contacts, ligation structure and MNase size evidence |

Use **Load example** on the website to try either FASTQ. The [saved reports](example_report/README.md) also work offline: clone or download this repository and open `example_report/index.html` in a browser.

## Run your data

From the directory containing `Snakefile`:

```bash
conda env create -f environment.yaml
conda activate ont-library-qc
cp config.example.yaml config.yaml
# Edit config.yaml with your FASTQ paths, assays and reference files.
snakemake --cores 8 --rerun-incomplete
```

The default target is `all`. Start with [config.example.yaml](config.example.yaml):

| Setting | What to provide |
| --- | --- |
| `samples.<name>.fastq` | One FASTQ path or a list; plain text or gzip |
| `samples.<name>.type` | `chromatin`, `microc`, or beta `rnaseq` for RNA-seq, CLIP-seq and small RNA-seq |
| `references` | FASTA, chromosome sizes, GTF, mapper indexes and primary chromosome names |
| `samples.<name>.library_structure` | Optional custom adapters and fixed-length UMIs; [structure guide](portal/README.md#library-structure-and-fixed-length-umis) |
| `samples.<name>.custom_regions` | Optional BED, assembly, label and plot mode: `auto`, `reference_point` or `region` |
| `spike_in` / `mycoplasma_screen` | Optional competitive screens with prepared reference indexes |
| `params` / `qc_reference_ranges` | Analysis settings and local cutoffs; [metric definitions](workflow/scripts/metric_definitions.json) |
| `tools` | Optional executable overrides; otherwise tools are found on `PATH` |

**BWA-MEM2 is the default Micro-C aligner.** To use classic BWA-MEM instead, set `mapper: bwa-mem` for the sample and point `bwa_index` at an index built with `bwa index`. The aligner you choose is used throughout: end mapping, full-insert ligation analysis and Pairtools. On a portal, the operator can change the default for a reference with `microc_mapper`.

<details>
<summary>Index reuse and memory settings</summary>

- `minimap2_index` reuses a saved `.mmi` built with `-k 9 -w 5`.
- `bwa_batch_bases` sets the batch size for classic BWA (default 1,000,000 bases).
- `samtools_sort_memory` controls memory per sorting thread. The portal uses `128M`.
- The [deployment guide](portal/README.md#reference-and-index-preparation) covers reference preparation and server resource limits.

</details>

## Read the report

When the workflow finishes, open `report/index.html`. To share a report, send the whole `report/` folder. For an online result, download **Complete report (ZIP)**, extract it and open `report/index.html`.

| Location | Contents |
| --- | --- |
| `report/index.html` | All-sample overview; online jobs open their sample directly |
| `report/samples/` | Sample reports, including resolved sublibraries |
| `report/assets/` | Figures and figure source tables |
| `report/data/` | QC metrics, adapter/index tables, screening results and analysis settings |
| `report/downloads.html` | Links to all report data |

You can add more BED files to a Chromatin report in the browser. Choose a plot mode, confirm that the coordinates match the reference, then select **Draw metaplot**. The plot from the BED you submitted stays on the page for comparison. New plots exist only in your browser and are not added to the report ZIP, so export them before you leave the page.

<details>
<summary>Chromatin alignment</summary>

Bowtie2 runs in local mode. By default an alignment needs MAPQ ≥20, at least 30 aligned bases and ≥80% of the insert aligned. A foldback at the end of an insert is trimmed only if the trimmed insert then aligns end to end at the same locus. Percentages are still calculated over all recovered units.

</details>

### Micro-C interpretation

Pairtools analyzes the two ends of each insert (at most 150 bp each; they can overlap), using fastp and the configured BWA aligner. It adds to the report's own contact and full-insert analyses. Percentages are out of all parsed pairs, including DD, WW and Other; reads removed by fastp are listed separately.

DD counts pairs with the same coordinates at the depth you sequenced. It is not an estimate of PCR duplication or library complexity. Counts, fractions, settings and per-unit pair types are in `report/data/pairtools/`, and the categories are defined in the [Pairtools documentation](https://pairtools.readthedocs.io/en/latest/parsing.html). The promoter / gene body / distal bars appear only in Chromatin reports.

### Working files

Intermediate files go to `output_dir` (default `.work`). Once the report is written and its links have been checked, the workflow deletes this directory, including BAM/SAM, extracted FASTQ, coverage tracks and matrices. If a run fails, the working files are kept so you can resume. Your FASTQ and reference files are never deleted.

Use `report_dir` to put the report somewhere else. Keep it separate from `output_dir`, and keep input and reference files out of both. To rerun a finished analysis you need the original inputs.

## Self-hosting and support

The [portal guide](portal/README.md) covers deployment, reference preparation, resource limits and private report access. The operator sets the limits.

For questions or problems, [open an issue](https://github.com/Shall-We-Dance/ONT-LibQC/issues) or email [hl2522@cornell.edu](mailto:hl2522@cornell.edu).

## Citation

If you use ONT-LibQC, please cite:

Liu, H., & Kim, J. J. (2026). *ONT-LibQC: rapid quality control of chromatin assay libraries using shallow nanopore sequencing*. bioRxiv [Preprint]. [https://doi.org/10.64898/2026.10.19.760194](https://doi.org/10.64898/2026.10.19.760194)

<details>
<summary>BibTeX</summary>

```bibtex
@article{liu_kim_2026_ontlibqc,
  author    = {Liu, Hongjiang and Kim, Jongmin J},
  title     = {{ONT-LibQC}: rapid quality control of chromatin assay libraries using shallow nanopore sequencing},
  journal   = {bioRxiv},
  publisher = {openRxiv},
  date      = {2026-10-24},
  year      = {2026},
  month     = oct,
  note      = {Preprint},
  doi       = {10.64898/2026.10.19.760194},
  url       = {https://doi.org/10.64898/2026.10.19.760194}
}
```

</details>

## License

[MIT License](LICENSE).

## Single cell (Beta)

Select **Single cell** for [scRNA-seq](docs/SCRNA_QC.md), [scATAC-seq](docs/SCATAC_QC.md) or [spatial transcriptomics](docs/SPATIAL_QC.md).
[Automatic recognition](docs/SC_RECOGNITION.md) requires the verified STARlong reference, Bowtie 2 index, chromosome sizes and the full barcode set.
Run `python workflow/scripts/ont_qc.py prepare-sc-barcodes --out BARCODE_DIR` from the project root and refresh the portal catalog with `enable-scrna` using that directory.
References with only the original scRNA resources retain the scRNA-seq workflow.
