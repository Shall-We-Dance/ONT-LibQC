[ONT-LibQC](../README.md) / Web portal

# Web portal

A self-hosted interface for uploading FASTQ files, running ONT-LibQC and sharing private reports. Each file has its own settings and task link. Email notifications are optional.

**[Public server](https://ontlibqc.org)** · [Help](https://ontlibqc.org/help) · [Example reports](https://ontlibqc.org/example/index.html)

## Submit a library

1. Add `.fastq`, `.fq`, `.fastq.gz` or `.fq.gz` files. Basecall POD5/FAST5 files first.
2. Choose a **Reference genome** and **Library assay** for each file; nothing is preselected. With several files, **Apply to all** copies these two settings. Sample names and other settings stay per file.
3. **Single cell (Beta)** detects the library type and barcode layout on fully configured references. For other assays, leave library structure on **Auto** or customize adapters and fixed-length UMIs.
4. Add an email address if you want to be notified, tick the data declarations and submit. Save the private task links.

**Mixed genomes** accepts 2–8 candidate assemblies for Chromatin, Micro-C and RNA. Choose one assay for the pool. The screen compares reconstructed inserts against the selected Bowtie2 indexes, using both ends for Micro-C and trimmed inserts for RNA. A physical sublibrary goes to one assembly when at least five inserts support it and it wins more than half of the confident calls. This keeps the whole sublibrary together, including inserts that had no clear species call. Unresolved libraries and unassigned indexes stay in the overview. If no physical indexes can be distinguished, each assembly gets only its confidently matched inserts, with the same five-insert minimum.

A single report compares sublibraries side by side and labels each with its reference. Each group uses its own mapper, annotations and RNA length defaults. Pool shares use the original totals. A read with units from two sublibraries can contribute to both. In API submissions, send the candidate IDs in `mixed_references` and set `reference` to the first ID. The order has no effect on the vote.

**RNA (Beta)** covers RNA-seq, CLIP-seq and small RNA-seq. It needs a reference with a prepared STARlong index. In Advanced settings, sequence motif analysis and small RNA screening both default to Auto. RNA QC works out RNA composition, splicing and strand bias from the library inserts themselves, so you don't have to enter the kit or protocol. A reference without an RNA index still offers Chromatin and Micro-C.

When several finished RNA tasks are open together, the task page compares their gene counts in your browser, using the access each task link already gives. Two libraries are compared when they share the assay, genome assembly and annotation checksum, each has at least 200 gene-assigned inserts, and at least 20 genes are detected in both. The correlation is descriptive: it does not show that two libraries are replicates.

The scRNA-seq workflow uses a STARlong reference and verified barcode lists for 10x Chromium, MGI C4 and Parse. The private report includes barcode ranks, gene-assigned UMIs and downloadable barcode-by-gene counts.

Mycoplasma and foreign-sequence screens are on by default for Chromatin, Micro-C and RNA when the reference has a prepared panel, and you can switch them off. For RNA they flag unexpected sequence but do not measure how much of the RNA came from each source. A screen without a panel stays off. Declaring a spike-in you added on purpose is a separate option.

**Do not upload human patient data, even if de-identified, or other sensitive personal data.** This covers reads, BED files, filenames and sample names. The upload form asks you to confirm that you have permission to upload the data and that it follows this policy. The server relies on your confirmation; it does not screen uploads.

## Library structure and fixed-length UMIs

The diagram follows one physical strand:

```text
5′ P5 - i5 - adapter - insert - adapter - i7 - P7 3′
```

**Auto** detects P5/P7 handles, inner adapters and physical i5/i7 indexes. **Customize** supports:

| Control | Behavior |
| --- | --- |
| Add UMI | Click a gap, then set a fixed length of 1–64 bp |
| Move or remove UMI | Use each row's controls, or drag a block/row handle to a gap; dropping on another UMI swaps positions |
| Adapter preset | Select TruSeq / Nextera, or keep automatic detection |
| Custom sequences | Set P5/P7 handles and either inner adapter independently; each accepts 16–80 A/C/G/T bases |
| Index lengths | Set expected lengths from 0–24 bp, with a two-base ONT indel tolerance |
| Apply structure to all | Copy the complete structure settings to other files in the submission |

Each UMI you add has its own row. Supported positions are `before_i5`, `after_i5`, `before_insert`, `after_insert`, `before_i7` and `after_i7`. If you switch back to Auto, your draft stays in the editor but is not submitted.

### Sequence orientation

Read 1 and Read 2 are reading directions, not blocks of sequence. The short arrows start where reading starts: at the end of the insert, or at a UMI that sits between the insert and the adapter. The sequencing primers bind the adapters, so the adapter sequence is not at the start of Read 1 or Read 2.

Enter custom sequences as they appear on the displayed strand, **5′ P5 to P7**. On this strand the standard P7 end is `ATCTCGTATGCCGTCTTCTGCTTG`, the reverse complement of the usual P7 oligo. The same goes for `adapter_i7_sequence`: give the sequence on this strand, not the primer on the opposite strand.

Set inner adapters through **Adapter & index settings**, or click an Adapter block. If you fill in `adapter_i5_sequence` or `adapter_i7_sequence`, it replaces the preset on that side. A side left blank uses the preset, or tries both supported presets when Auto is selected. These sequences are used for reconstruction, dimer detection, modeled full-library lengths and the report diagrams.

### UMI interpretation

UMIs are cut out of the indexes and inserts before mapping. The per-unit table lists each UMI and the combined UMI, and modeled full-library lengths include them. Reports show the layout and how many UMIs were extracted, for the whole library and for each sublibrary.

- If the adapter sequence next to a UMI is missing, that UMI is recorded as unknown. A gap shorter than the configured layout is rejected.
- UMIs are taken at fixed positions, so an ONT insertion or deletion inside a UMI is not corrected.
- UMIs are extracted and reported only. There is no UMI error correction or UMI-based deduplication, and assay counts are unchanged.
- With random UMIs, the dimer screen on unreconstructed reads, which matches a zero-insert template, is not available. Dimers are still called from the reconstructed insert length.

The report diagram shows i5/i7 sequences, adapter types and UMI lengths. Expand **P5/P7 & adapter sequences** for the full motifs and their support. It separates the custom sequences found in the reads from those that were configured but not seen.

## Read and save results

Each submission gets a private link: `/j/#<key>` for one task, `/b/#<key>` for a batch. Save the whole link, including the part after `#`. It opens your results directly and is the only way back to them. Viewing and downloading need no cookies or browser storage.

- Older `/jobs/<id>#<token>` and `/#jobs=...` links still work. They are replaced by the short form once every task in them has been verified.
- Report pages, figures and downloads use separate `/r/<key>` links. These last until the report expires or is deleted, and they cannot cancel or delete a task. Old `/reports/...?...` links redirect once access is verified and keep their original lifetime.
- If a report link has expired, open the original task link again.
- Reports are kept for 180 days after completion unless you delete them earlier.

The page header shows how many jobs are running and queued. Expand it for the total number of jobs and a cumulative chart by UTC date. These public numbers are totals only, with no sample names, file names, addresses or task links.

An online job opens straight to its sample report. **Download complete report (ZIP)** includes the saved HTML, figures, tables and settings. Extract it and open `report/index.html`; keep the folder together so the links work.

Anyone with a multiplexed sample report link can choose **Physical indexes → Edit names** to rename that sample’s sublibraries. Saved names appear beside the original sublibrary IDs in shared reports. The next ZIP download includes the names in the sample page and in `data/sublibrary_names.tsv` for joining with analysis tables.

### Custom BED profiles

Chromatin reports keep the BED plot submitted with the analysis and accept additional BEDs in the browser. Choose **Plot mode** (`Auto`, `Reference point` or `Region (scaled)`), confirm the assembly coordinates and click **Draw metaplot**.

In the browser, a BED can be up to 10 MiB and 100,000 retained regions. Folders and unreadable files are rejected. Choosing another file clears the previous browser plot and asks you to confirm the coordinates again. New reports show the name of the BED you submitted; older reports may not.

Plots drawn in the browser are not added to the saved ZIP, so export them with their own download controls before you leave the page.

### Progress

Upload progress is the share of bytes sent. Analysis progress is the share of workflow steps finished. Steps take different amounts of time, so the percentage is not a time estimate. Progress is kept when you refresh the page. The page follows your system's **Reduce Motion** setting.

The worker records progress about every 3 seconds. The browser asks for it every 10 seconds, or every 30 seconds in a background tab, and backs off when it is rate limited. When the frontend and the compute host are separate, updates can lag by the transfer time plus the bridge's 5-second cycle. An SSH interruption between the two hosts does not stop the analysis; the report appears once the whole bundle has arrived and been checked.

## Public examples and help

**Load example** selects HL120 (dm6 / Micro-C) or HL240 (hg38 / Chromatin), fills in the reference and assay, and leaves structure detection on Auto. You still tick the data declarations and submit yourself.

The [example FASTQs](example_inputs/README.md) keep read IDs, sequences and qualities; acquisition metadata has been removed. `/example-inputs/` serves these files and nothing else.

The public `/help` page covers formats, settings, interpretation, limits and common errors. `/license` and `/LICENSE` show the full MIT License. These pages and the example reports need no login.

## Host your own server

| Guide | Contents |
| --- | --- |
| [Deployment](docs/deployment.md) | Installation, HTTPS, renewal, migration and separate compute hosts |
| [Reference and index preparation](docs/references.md) | Reuse or build references, memory needs and optional panels |
| [Security and limits](docs/security.md) | Isolation, private access, request pools, quotas and retention |
| [Email notifications](docs/email.md) | Optional SMTP delivery, batch summaries, retries and sender authentication |

The operator sets reference paths, executables, downloads and resource limits. Users cannot point the server at paths or commands of their own.

## Reference and index preparation

Prepare or adopt references before starting the server. The [reference guide](docs/references.md) lists commands, supported assemblies and index requirements. BWA-MEM2 is the default Micro-C aligner; classic BWA-MEM is available if you build its index.

## Email notification

An email address is optional. If email is enabled and you give an address, you get one summary when every file in the submission has finished. Otherwise, use the private task links you saved. See [SMTP setup and delivery behavior](docs/email.md).

## Isolation and data handling

The public web service never runs analyses; each analysis runs in its own isolated container. Results can be opened only with the private task link. Reads and working files are deleted after processing, and reports are removed when the retention period ends. See [security, limits and retention](docs/security.md).

## Single cell (Beta)

Select **Single cell** for [scRNA-seq](../docs/SCRNA_QC.md), [scATAC-seq](../docs/SCATAC_QC.md) or [spatial transcriptomics](../docs/SPATIAL_QC.md).
[Automatic recognition](../docs/SC_RECOGNITION.md) requires the verified STARlong reference, Bowtie 2 index, chromosome sizes and the full barcode set.
Run `python workflow/scripts/ont_qc.py prepare-sc-barcodes --out BARCODE_DIR` from the project root and refresh the portal catalog with `enable-scrna` using that directory.
References with only the original scRNA resources retain the scRNA-seq workflow.
