# Shallow spatial transcriptomics QC (Beta)

The spatial workflow takes a shallow ONT FASTQ from a finished spatial transcriptomics library. It finds the spatial barcode, counts genes and UMIs as the [scRNA workflow](SCRNA_QC.md) does, and adds what only a spatial library can show: where on the array the reads fall. Each FASTQ produces its own report.

This workflow is available in **Single cell (Beta)** on references with the full barcode set and both aligners.

A Visium library has the same layout as a 10x gene-expression library and differs only in its barcode list. If you do not know which one a FASTQ holds, use the [`sc` command](SC_RECOGNITION.md). It recognises scRNA-seq, scATAC-seq and spatial libraries and runs this workflow for a spatial library.

## Run a sample

Use the project's RNA environment with Python, Matplotlib, STARlong, samtools and minimap2. Prepare the barcode tables once. The downloader verifies the SHA-256 of each file.

```bash
python workflow/scripts/ont_qc.py prepare-sc-barcodes --out refs/sc-barcodes

python workflow/scripts/ont_qc.py spatial \
  --fastq sample.fastq.gz --sample sample \
  --assembly mm39 --gtf refs/mm39/genes.gtf --star-index refs/mm39/star \
  --barcodes refs/sc-barcodes --threads 8 --out results/sample
```

The RNA options of the scRNA workflow apply here too: `--rna-family-gtf`, `--rna-source-panel`, `--repeatmasker`, `--species-panel` and `--single-capture`.

## Finding the spatial barcode

The standard adapter reconstruction recovers both ONT orientations, splits concatemers, excludes adapter dimers and assigns i5/i7 sample indexes. On each unit, the start of Read 1 is tested against every known array:

| Array | Read 1 | Positions |
| --- | --- | --- |
| 10x Visium, barcode set v1/v2 | 16-base barcode, 12-base UMI, poly(T) | 4,992 spots |
| 10x Visium, barcode set v3/v4 | 16-base barcode, 12-base UMI, poly(T) | 4,992 spots |
| 10x Visium, barcode set v5 | 16-base barcode, 12-base UMI, poly(T) | 14,336 spots |

The tables hold each barcode with its array column and row, as Space Ranger does. An array is called when its barcodes sit at the start of Read 1 in at least 10 reads, 3 different barcodes and 5% of the reads of that library, at least three times as often as at the Read 2 end, and in at least 25% of the units with the layout. This is the [call rule](SC_RECOGNITION.md#how-the-library-is-recognised) of every single-cell workflow. Barcodes are decoded exactly, or by one low-quality substitution (base Q ≤20) when exactly one listed barcode is a single base away.

### Other arrays

An array whose barcode starts Read 1 and whose layout includes a UMI can be analysed with a layout and a position table. With `--barcodes`, the built-in arrays are tested beside it:

```bash
python workflow/scripts/ont_qc.py spatial ... \
  --layout "B8 L:TCTTCAGCGTTCCCGAGA B6 U9 T" \
  --barcode-positions beads.tsv --kit-name "Bead array"
```

A layout lists what is read, in order: `B8` is 8 barcode bases, `L:` a fixed linker, `U9` a 9-base UMI and `T` the poly(T). Several `B` parts are joined into one barcode. The position table gives finite x and y coordinates for each barcode in any planar units. The barcode length must match the combined B segments. Check the layout against your kit's documentation, because the workflow can only test the layout you give it.

## What the report shows

The report opens like every ONT-LibQC sample report: status cards, **Sublibrary composition**, **Species composition**, **ONT sequencing** and **Library quality**, drawn by the standard report's own code from the standard metrics. For these, every non-dimer insert is aligned in the same STARlong run as the barcode-qualified cDNA, so the mapping rate covers the whole library.

Gene and UMI yield, sequencing depth, RNA alignment, RNA families, transcript regions and the transcript metaplot are those of the scRNA report, with spots in place of cell barcodes.

**Barcode layout** names the array, draws the insert structure and gives the share of units that match it. Expand **Layouts tested** for the evidence.

**Spatial distribution** places the reads on the array. Each sample index is a separate capture with its own map; reads without a resolved sample index are left out unless you pass `--single-capture`.

- **Maps** of qualified cDNA and of counted UMIs per spot. Qualified cDNA has a listed barcode, a valid UMI and at least 30 bases; it does not need to align. Counted UMIs are molecules assigned to one gene.
- **Spots with a read**, out of all spots on the array.
- **Effective spots**: the number of equally used spots that would make two reads share a spot as often as observed. It approximates the part of the array that carries the library and comes with a 95% range.
- **Spots holding half of the reads**.
- **Similarity between neighbours** (Moran's I on log counts). It is near 0 when reads are scattered over the array and approaches 1 when neighbouring spots hold similar counts. The report compares it with 199 shuffles of the same counts and says whether the reads follow a spatial pattern.

Visium arrays are analysed spot by spot with their six hexagonal neighbours. Arrays with more than 20,000 positions, and custom arrays, are grouped into about 2,500 square bins for the map and the neighbour comparison.

A tissue section gives a clear pattern: reads concentrate under the tissue and neighbours agree. Reads scattered evenly over the whole array point to a problem that the gene metrics cannot show, such as the wrong barcode table or transcripts that diffused off the tissue. The workflow has no image, so it cannot tell you which spots lie under tissue.

## Outputs

| File | Contents |
| --- | --- |
| `report.html` | Self-contained report |
| `summary.json` | All metrics, layout evidence, per-spot counts with their plot coordinates, and resource checksums |
| `barcode_gene_counts.tsv.gz` | Sparse matrix: library, spatial barcode, gene ID, UMIs and exonic UMIs |
| `rna_families.svg`, `transcript_regions.svg`, `transcript_metaplot.svg` | The RNA figures, when there is data for them |

`--keep-work` also keeps the reconstruction tables, cDNA FASTQ and BAM.

## What was tested

There is no public ONT run of a finished Visium library that we know of. The workflow was tested on public nanopore reads of Visium cDNA (SRR12157795, mouse olfactory bulb, Lebrigand et al. 2023), taken from 500 places spread evenly over the run because the run is sorted by genome position. Each read keeps its own spatial barcode, UMI, poly(T) and cDNA with their real ONT errors. The library was finished in silico: the cDNA was cut at a simulated fragmentation point and the outer Illumina adapters and sample indexes were added with simulated errors.

On 62,653 such reads the report placed 25,058 qualified cDNA on 904 of the 4,992 spots, in the shape of the tissue section, with Moran's I 0.94 and 543 effective spots (95% range 534–553). A 10,000-read subsample gave 798 spots, Moran's I 0.82 and 556 effective spots (531–584). A scRNA library was not called as spatial. The number of detected genes in this test is not meaningful, because reads from 500 places in a sorted run cover few genes.

Probe-based Visium libraries (FFPE, CytAssist) use the same barcode layout but were not tested. Visium HD, Stereo-seq and other arrays whose barcodes are not at the start of Read 1 are not supported.
