# Sublibrary similarity prototype (inactive)

This prototype is switched off while the method is under review. The pipeline does
not compute similarity, and reports do not show a similarity panel. The standalone
code and its tests are kept for future work.

## Prototype design

The prototype is for multiplexed chromatin reports with at least two resolved
sublibraries. It adds a **Sublibrary similarity** panel to Size and genomic profiles,
above the collapsed per-library profiles, and compares where each sublibrary's
alignments fall in the genome. All sublibraries come from the same sample and
reference; the pooled total is left out.

The panel offers Spearman (default) and Pearson correlation, 10 kb / 100 kb
(default) / 1 Mb windows, an average-linkage dendrogram, and downloadable correlation
matrices and sparse bin counts. It works offline in the report ZIP; PDF export
prints the heatmap that is selected.

## Counting and correlation

- Use the existing eligible primary alignments and the configured MAPQ threshold
  (normally 20), and keep only non-dimer units confidently assigned to a sublibrary.
  The reporting pipeline already excludes secondary, supplementary,
  duplicate-flagged, QC-failed and alignment-ineligible records.
- Use the same consecutive, non-overlapping bins on the primary nuclear chromosomes
  for every sublibrary, with the last bin of each chromosome clipped to its length.
  Mitochondrial and non-primary sequences are excluded.
- Each alignment counts once in every bin that its aligned M/=/X blocks overlap.
  Soft clips, deletions and skipped regions add no coverage. Several blocks in the
  same bin still add one count.
- All bins are kept by default, including bins that are empty in every sublibrary.
  An optional filter drops those shared-empty bins. In sparse data this can create
  negative correlation, so the filtered view carries a short notice.
- Spearman uses average ranks for ties. Pearson uses raw counts; dividing each
  library's counts by its total to get CPM gives the same coefficient.
  There is no outlier removal or downsampling.
- Cluster with average linkage on distance `1 - correlation`, breaking ties in a
  fixed order. A constant vector, or fewer than two bins to compare, gives no
  coefficient; the panel shows a dash, not zero. Libraries without a coefficient
  are listed last and left out of the dendrogram.

Counts, correlations, the chromosomes used, eligible alignment counts, window sizes,
filtering mode and clustering are saved in
`assets/<sample>.sublibraries.similarity.json` and the SVG/TSV files beside it.
The count TSVs are sparse: a genome window that is not listed has zero counts in
every library. Expand them with the matching reference chromosome sizes. The default
correlations and tie ranks include those unlisted all-zero windows.

The method follows deepTools
[multiBamSummary](https://deeptools.readthedocs.io/en/latest/content/tools/multiBamSummary.html)
and [plotCorrelation](https://deeptools.readthedocs.io/en/latest/content/tools/plotCorrelation.html).
It counts the pipeline's recovered inserts, so the numbers can differ from running
deepTools on a BAM with its default filters.

At shallow depth, sampling noise and bin size can dominate the result. Read the
correlation as a description of the data, not as proof that two libraries are
replicates or that an experiment worked. The panel is for chromatin libraries;
RNA expression and Micro-C contact maps need their own comparisons.
