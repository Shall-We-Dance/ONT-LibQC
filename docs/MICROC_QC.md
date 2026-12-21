# Micro-C QC

Choose **Micro-C** to inspect digestion, ligation and contact recovery in a finished library. Select the matching genome assembly. For a local run, set the sample type to `microc` in [config.example.yaml](../config.example.yaml).

[Open the HL120 example report](https://ontlibqc.org/example/samples/HL120.html) · [Run your own data](../README.md#run-your-data)

## How large were the fragments before ligation?

Start with **Inferred pre-ligation fragment size**. The curve uses the genomic span of each aligned block in inserts with multiple resolved blocks. The full-library size plot measures the complete reconstructed library unit, so the two peaks can occur at different lengths.

![HL120 inferred fragment sizes. The median is 137 bp, and 79.8% of fragments are at least 100 bp and shorter than 200 bp.](../example_report/assets/HL120.microc.mnase.svg)

HL120 has **4,772 inferred fragments** with a median length of **137 bp**. Each curve is scaled to its own peak of 100. Use the fragment counts below the plot to compare how much evidence supports each curve.

## How often can the report resolve a junction?

**Genomic blocks per library unit** groups full inserts by the number of genomic blocks resolved by split alignment. The adjacent boxplots show how insert lengths vary with block count.

In HL120, **49.6%** of the 4,749 screened non-dimer units have at least two resolved blocks. The denominator includes unresolved units. Short or adjacent fragments can align as a single block, so this percentage describes visible junction evidence. Use the one-block and unresolved fractions to see how much of the library is harder to interpret.

## How many contacts pass filtering?

The contact analysis follows insert ends through mapping, filtering and duplicate removal. Read the rates alongside their counts, especially for small sublibraries.

| Metric | Calculation in HL120 | Result |
| --- | --- | ---: |
| Valid-contact rate | 2,297 unique valid contacts / 4,747 mappable units | 48.4% |
| Cis ratio | 2,247 same-chromosome contacts / 2,297 unique valid contacts | 97.8% |
| Long-range cis fraction | 563 same-chromosome contacts at least 10 kb apart / 2,297 unique valid contacts | 24.5% |

The remaining 50 valid contacts are between chromosomes (trans). The long-range threshold is configurable. Check the threshold and reference assembly before comparing libraries.

## What do the Pairtools categories mean?

The workflow takes up to 150 bp from each end of a reconstructed insert. The ends can overlap. After fastp filtering and alignment, Pairtools classifies each parsed pair.

- **UU** means both ends map uniquely.
- **UR/RU** groups single-ligation pairs rescued by Pairtools.
- **DD** marks coordinate duplicates at the observed depth. This count alone cannot estimate PCR duplication or library complexity.
- **WW** marks masked complex walks. **Other** includes the remaining pair types, such as unmapped or non-unique ends. The [Pairtools parsing guide](https://pairtools.readthedocs.io/en/latest/parsing.html) describes the pair types.

The bars use all parsed pairs as their denominator. Pairs removed by fastp are listed separately. For example, the UU percentage and the valid-contact rate answer different questions because the latter includes downstream contact filters.

## Local settings and report files

BWA-MEM2 is the default aligner for end mapping, full-insert ligation analysis and Pairtools. To use classic BWA-MEM, set `mapper: bwa-mem` for the sample and point `bwa_index` at an index built with `bwa index`. Portal operators can set `microc_mapper` per reference.

In the downloaded report, open `data/pairtools/` for pair types and counts, `data/ligation/` for block and fragment lengths, and `data/metrics/` for contact statistics.
