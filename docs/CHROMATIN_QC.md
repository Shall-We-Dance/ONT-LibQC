# Chromatin QC

Choose **Chromatin** for ATAC-seq, ChIP-seq, CUT&RUN or CUT&Tag libraries. Select the genome assembly used for your annotations. For a local run, set the sample type to `chromatin` in [config.example.yaml](../config.example.yaml).

[Open the HL240 example report](https://ontlibqc.org/example/samples/HL240.html) · [Run your own data](../README.md#run-your-data)

## How much of the library is usable?

Start with **Library quality** to check adapter dimers and median insert length. Then look at **Chromatin QC** to see how many inserts contribute to the genomic profiles.

In HL240, 2,936 ONT reads yielded 2,589 reconstructed library units. Of the 2,586 mappable units, 2,195 produced usable fragments, giving a **usable fragment rate of 84.9%**. One ONT read can contain several library units.

The mitochondrial fraction uses a different denominator. It counts mitochondrial alignments among alignments that pass the mapping quality filter on mitochondrial and primary nuclear chromosomes.

## Where do the fragments map?

In **Size and genomic profiles**, compare the colored bars with the background ticks. Each bar shows the fraction of qualifying nuclear alignments that overlap a region. Each tick shows the fraction of primary nuclear bases in that region.

![HL240 genomic regions. Promoters account for 21.1% of alignments and 8.4% of the reference, giving 2.51-fold enrichment.](../example_report/assets/HL240.total.regions.svg)

For HL240, 463 of 2,195 alignments overlap promoters. Dividing the sample fraction by the genomic background gives **2.51× promoter enrichment**. The genome annotation supplies the baseline for this comparison.

The report assigns each alignment to the first region it overlaps, in this order.

1. **Promoter** covers the transcription start site (TSS) and 2 kb on either side by default.
2. **Gene body** includes annotated gene intervals outside the promoter category.
3. **Distal** includes the remaining alignments.

Use the TSS–TES metaplot to see where coverage rises or falls across genes. The profile aligns gene starts and ends and scales gene bodies to a common width. When comparing sublibraries, check the y-axis scale on each panel. For a target concentrated away from promoters, inspect coverage over your own target regions.

## Plot coverage over a BED file

1. Open **Custom region metaplot** and choose a BED file with zero-based, half-open intervals.
2. Select a library and confirm the BED assembly. In a mixed-genome report, selecting a sublibrary also selects its reference.
3. Choose a plot mode and click **Draw metaplot**.

**Auto** centers the plot on each site when all retained intervals are 1 bp wide. For longer or mixed-width intervals, it scales each region to a common width. Both modes include 5 kb on each side. The line shows mean coverage in counts per million across regions. Shading shows the standard error of the mean.

The browser keeps the original submitted plot available for comparison. Download new plots and their data before leaving the page. The report ZIP contains the original analysis.

## Alignment and depth

The default Bowtie 2 workflow uses local alignment. The default filters require MAPQ ≥20, at least 30 aligned bases and at least 80% of the insert aligned. A terminal foldback is trimmed only when the trimmed insert aligns end to end at the same locus.

**Collision O/E** compares the observed number of pairs in the same genomic bin with the expected count under uniform sampling. Check both counts alongside the ratio. The report flags low depth when fewer than five pairs are observed.
