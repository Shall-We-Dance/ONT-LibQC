# Example FASTQ inputs

These two small research libraries are the complete inputs for the [public example reports](https://ontlibqc.org/example/index.html).

| Download | Assay | Reference | Reads | Source |
| --- | --- | --- | ---: | --- |
| [HL120.fastq.gz](https://ontlibqc.org/example-inputs/HL120.fastq.gz) | Micro-C | dm6 | 4,799 | Fruit fly research library |
| [HL240.fastq.gz](https://ontlibqc.org/example-inputs/HL240.fastq.gz) | Chromatin | hg38 | 2,936 | U2OS cell line |

Neither library comes from a patient. The files keep every read with its identifier, sequence and qualities. Only the acquisition metadata after each identifier and the optional comment on the `+` line were removed. Nothing was downsampled.

**Load example** fills in the reference and assay and keeps Auto library detection and the server's default mapper; you submit it yourself. After a reference or software update, results can differ from the saved reports.

[manifest.json](manifest.json) lists download checksums, sizes and settings. This folder serves only the two example files; uploads from users are never served from it.
