# Example reports

[View online](https://ontlibqc.org/example/index.html), or open `index.html` in a browser after downloading this folder. Keep the folder together so figures and data links work.

| Sample | Assay | Reference | Raw ONT reads |
| --- | --- | --- | ---: |
| [HL240](samples/HL240.html) | Chromatin | hg38 | 2,936 |
| [HL120](samples/HL120.html) | Micro-C | dm6 | 4,799 |

These are real results, with figures and downloadable data. The overview tables list only these two samples, and file paths in the metadata have been replaced with placeholders. [Example FASTQs](../portal/example_inputs/README.md) are available for running your own analysis.

## Chromatin: custom BED profiles

In HL240, choose an hg38 BED file, select **Plot mode**, confirm the coordinates and click **Draw metaplot**. The report offers SVG, data and provenance downloads for the new result.

Choosing another BED clears the previous browser plot and asks you to confirm the coordinates again. New plots stay in your browser and are not added to the saved report, so export them before you leave the page.

## Micro-C: contacts and structure

HL120 includes Pairtools categories, contact metrics, ligation structure and MNase size evidence. Pairtools uses overlapping 150-bp insert ends, fastp and BWA-MEM2. Percentages are out of all parsed pairs, including DD, WW and Other.

Counts, fractions, settings and per-unit pair types are included. DD counts pairs with the same coordinates; it is not an estimate of PCR duplication or library complexity. The promoter / gene / distal charts appear only in Chromatin reports.
