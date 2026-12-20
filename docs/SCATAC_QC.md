# Shallow single-cell ATAC QC (Beta)

The scATAC workflow takes a shallow ONT FASTQ from a finished single-cell ATAC library. It finds the cell barcode, aligns the fragments and reports what a shallow run can tell you before deep sequencing: whether the barcodes are the kit's, how the library is spread over them, and whether the fragments look like open chromatin. Each FASTQ produces its own report.

This workflow is available in **Single cell (Beta)** on references with the full barcode set and both aligners.

If you do not know what kind of single-cell library a FASTQ holds, use the [`sc` command](SC_RECOGNITION.md). It recognises scRNA-seq, scATAC-seq and spatial libraries and runs this workflow for a scATAC-seq library.

## Run a sample

Use the project's environment with Python, Matplotlib, Bowtie 2 and samtools. Prepare the barcode lists once. The downloader verifies the SHA-256 of each file, and later runs read them locally.

```bash
python workflow/scripts/ont_qc.py prepare-sc-barcodes --out refs/sc-barcodes

python workflow/scripts/ont_qc.py scatac \
  --fastq sample.fastq.gz --sample sample \
  --assembly dm6 --bowtie2-index refs/dm6/bowtie2/dm6 \
  --chrom-sizes refs/dm6/dm6.chrom.sizes --gtf refs/dm6/genes.gtf \
  --barcodes refs/sc-barcodes --threads 8 --out results/sample
```

`--gtf` is optional and adds TSS enrichment. `--species-panel panel.json` adds the species screen, with the same panel file as the [scRNA workflow](SCRNA_QC.md). Use a fresh output path for each run.

## Finding the cell barcode

Droplet ATAC kits put the cell barcode where an ordinary library has its i5 index, between P5 and the Read 1 adapter. The workflow reads that position on the first 5,000 tagmentation units and tests each known layout:

| Layout | At the i5 position | Barcode list |
| --- | --- | --- |
| 10x Chromium Single Cell ATAC | 16-base barcode | `737K-cratac-v1` |
| 10x Chromium Multiome ATAC | 16-base barcode, then the 8-base spacer `CGCGTCTG` | `737K-arc-v1` (ATAC) |

A layout fits a unit when its parts fill the position exactly. It is called when listed barcodes are found in at least 10 reads, 3 different barcodes and 5% of the tested reads, at least three times as often as in the opposite orientation, and in at least 25% of the units the layout fits. Barcode lists are tested in both orientations, and the report says which one matched. This is the [call rule](SC_RECOGNITION.md#how-the-library-is-recognised) of every single-cell workflow.

Layouts are written as data in `workflow/scripts/sc_layouts.py`. `B16` is a 16-base barcode and `L:CGCGTCTG` a fixed spacer, so 10x Multiome ATAC is `B16 L:CGCGTCTG`. A new kit needs one entry with a sourced layout and a checksum-pinned barcode list. The position can hold up to 26 bases.

Once a layout is called, the standard adapter reconstruction runs with the barcode marked as a fixed-length tag before the i5 index. Sample indexes are then assigned from i7 alone, so one sample is not split into thousands of "libraries". Barcodes are decoded exactly, or by one substitution when exactly one listed barcode is a single base away.

If no layout is called, the report says so and still gives the fragment metrics. This is also what an ordinary bulk ATAC library produces. A FASTQ is treated as one kind of library. The `sc` command says when a file also holds reads of another single-cell library type.

## What the report shows

The report opens like every ONT-LibQC sample report: status cards for the whole library and each i7 sample index, **Sublibrary composition**, **Species composition**, **ONT sequencing** and **Library quality**. These are drawn by the standard report's own code from the standard metrics, so their values and reference ranges mean the same as in a Chromatin report. The **Library structure** panel under Library quality shows where the cell barcode sits.

**Cell barcode layout** names the kit and gives the share of units with a listed barcode. Expand **Layouts tested** for the evidence per layout and the lengths seen at the i5 position.

**Fragments** shows the length of usable fragments on primary chromosomes, measured on the molecule between the two adapters. The table splits them at 147 and 294 bp into nucleosome-free, one-nucleosome and longer fragments.

**Genome alignment** aligns non-dimer units with the chromatin workflow's Bowtie 2 settings. A fragment is usable at MAPQ 20 or higher with at least 30 bp and 80% of the insert aligned. Mitochondrial fragments are counted separately. The portal uses the reference’s configured primary chromosomes for fragment lengths and TSS enrichment. For standalone runs, use `--primary` to specify a comma-separated list. The CLI default includes all non-mitochondrial sequences.

**TSS enrichment** counts both ends of each fragment as cut sites. Cut sites are piled up within 2,000 bp of one transcription start per gene and divided by the mean of the outer 100 bp on each side. The score is the mean of the central 101 bp. The report gives its sampling error and withholds the score when fewer than 50 cut sites fall in the flanks.

**Cell barcodes** describes how the library is spread over barcodes. At shallow depth most barcodes are seen once or never, so the workflow does not call cells. It reports:

- **Effective barcodes**: the number of equally used barcodes that would make two units share a barcode as often as observed (the inverse Simpson index). It is estimated from repeated barcodes, which is unbiased at any depth, and comes with a 95% range. It is lower than the cell count when cells differ in depth, and higher when many barcodes each hold a little of the library.
- **Units in the most frequent barcodes**: the share held by the top 100 and top 1,000 barcodes.
- **Distinct usable fragments in the library**: a lower bound from how rarely the same fragment (same barcode, both ends within 2 bp) is seen twice. With five or more repeats the report gives an estimate. It covers usable fragments only; fragments that are too short or too repetitive to place are duplicated more often and are left out.

10x single-index kits give each sample four i7 indexes, so one capture appears as four sublibraries. The workflow compares barcodes between sample indexes. When they share barcodes as one capture would, the barcode statistics pool them and the report says so. With multiple assigned indexes, automatic pooling requires evidence for every assigned index. Otherwise, identical barcodes from different indexes count separately. Pass `--single-capture` to pool them when the capture is known.

## Outputs

| File | Contents |
| --- | --- |
| `report.html` | Self-contained report |
| `summary.json` | All metrics, layout evidence, barcode ranks and resource checksums |
| `fragments.tsv.gz` | Usable fragments with a listed barcode: chromosome, start, end, barcode, count. Coordinates are alignment ends, not Tn5-shifted |

`--keep-work` also keeps the reconstruction tables, insert FASTQ and alignments.

## What was tested

There is no public ONT run of a finished 10x ATAC library that we know of. The workflow was tested on reads built from a real 10x Multiome fragment file (GSE277132, fly testis): fragment coordinates, duplicate counts and cell barcodes are real; the adapters, the ONT strand and the base errors are simulated with qualities copied from real ONT reads. On 60,000 such reads the workflow estimated 345 effective barcodes (95% range 336–355), and on a 5,000-read subsample 333 (303–369); the full 140-million-fragment dataset has 347. A bulk chromatin library and a 10x ATAC layout without the Multiome spacer were called correctly. Results on a real ONT run may differ where the simulation is kind, such as adapter and barcode error rates.

Peaks are not called, so there is no fraction of reads in peaks. Barcode multiplets and other kits are not handled yet.
