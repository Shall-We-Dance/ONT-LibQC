[Portal guide](../README.md) / References

# Reference and index preparation

## Reuse prepared references

Adopt an existing workflow configuration without copying or rebuilding its references:

```bash
/srv/ont-qc/venv/bin/python portal/scripts/prepare_references.py adopt \
  --config /path/to/existing/config.yaml \
  --output /srv/ont-qc/references/common/catalog.admin.json
```

`adopt` reads only the reference settings of that configuration; its samples, raw reads, tools and reports are ignored. It checks that the FASTA, annotation, chromosome sizes and the complete Bowtie2 and BWA-MEM2 index sets exist. Optional Mycoplasma and spike-in panels are offered only when their indexes are ready. If a reference FASTA is a symlink, the BWA index prefix is still resolved correctly.

## Build new references

From the repository root:

```bash
/srv/ont-qc/venv/bin/python portal/scripts/prepare_references.py build \
  --output /srv/ont-qc/references/common --threads 2
```

The script downloads each reference FASTA and its matching GTF over HTTPS. Chromosome sizes and the Bowtie2, BWA-MEM2 and Minimap2 indexes are then built in Docker containers without network access. The results are written to the output directory, outside the Docker images, so they survive image upgrades and can be mounted read-only by analysis jobs. The portal does not download references when it starts. When the build has finished, initialize the portal with the generated `catalog.admin.json`.

The [default source list](../deploy/references.common.yaml) pins an annotated RefSeq assembly for each species:

| Species | Assembly | NCBI reference |
| --- | --- | --- |
| Human | GRCh38.p14 | [GCF_000001405.40](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/) |
| Mouse | GRCm39 | [GCF_000001635.27](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001635.27/) |
| Rat | GRCr8 | [GCF_036323735.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_036323735.1/) |
| Fruit fly | Release 6 plus ISO1 MT | [GCF_000001215.4](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001215.4/) |
| C. elegans | WBcel235 | [GCF_000002985.6](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000002985.6/) |
| Zebrafish | GRCz12ab | [GCF_052040795.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_052040795.1/) |
| Budding yeast | R64 | [GCF_000146045.2](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000146045.2/) |
| Fission yeast | ASM294v3 | [GCF_000002945.2](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000002945.2/) |
| Arabidopsis | TAIR10.1 | [GCF_000001735.4](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001735.4/) |
| Rice | AGIS1.0 | [GCF_034140825.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_034140825.1/) |

Use the assembly and annotation versions pinned in the source list. If you replace an assembly, use the annotation made for it, or parts of the report will be missing. Change the pinned sources only when you mean to. Older assemblies such as hg19 and mm10 are not in the default list.

Use `--only hg38 dm6` to prepare a subset, or `--sources /path/to/sources.yaml` with [the custom template](../deploy/references.example.yaml). For references from the common list, chromosome names in the FASTA and GTF are converted together using NCBI assembly reports. The generated `chrom.sizes` and the catalog show the names that BED uploads must use.

## Memory and interrupted builds

References are built one at a time, smallest genome first. The default is 2 CPUs, with a memory limit estimated for each tool and genome. Bowtie2 is given larger blocks so that it scans the genome fewer times, within the same memory limit. `--memory 96g` is the most a build may use, not what every reference gets. BWA-MEM2 indexing needs about 28 bytes per genome base plus overhead, so a new human-sized reference takes roughly 80–90 GiB during this one-time step. The script checks free memory first, keeping 16 GiB in reserve by default, and stops before starting a build that would not fit. The memory limits for analyses are separate and are set in `limits.yaml`.

Finished references are reused. An interrupted build leaves `.building-<reference>` and `build.log` behind; run the same command again and it skips the download and index steps that are already done. If you change the source settings, use a new output directory. A reference appears in the generated catalog only when it is complete. Do not replace an index while analysis jobs are using it.

To reuse references you have already prepared for the same assemblies, add `--reuse-catalog /path/to/catalog.admin.json`; their annotation and screening settings are kept. Only the operator decides source URLs, file paths and build commands. Nothing a user uploads can trigger a download or a build.

## Minimap2 indexes

Minimap2 indexes are built with the workflow's settings for short units (`-k 9 -w 5`) and hold the whole reference in one index. Online jobs load the prepared index instead of building one for every submission, after checking its header for compatible parameters. Memory for a job is the index size plus a reserved overhead, up to the 20 GiB online limit. That limit is separate from the memory used to build the index. The [Minimap2 indexing options](https://lh3.github.io/minimap2/minimap2.html) explain how a saved index keeps its settings.

The default `build` command prepares all three aligners. To add Minimap2 indexes to an existing administrator catalog:

```bash
/srv/ont-qc/venv/bin/python portal/scripts/prepare_references.py minimap2 \
  --catalog /srv/ont-qc/references/common/catalog.admin.json \
  --output /srv/ont-qc/references/minimap2 --threads 2
```

Use the generated `catalog.admin.json` when initializing or updating the portal. An adopted reference without a Minimap2 index still works with Bowtie2 and BWA-MEM2. In a workflow configuration, the optional `minimap2_index` field points to the saved `.mmi` file; without it, a standalone run falls back to the FASTA.

## Optional screening panels

Mycoplasma and spike-in panels, which compete against the host genome, are configured by the operator in the custom source template. A newly prepared genome has both screens off until you provide a panel for it. A panel made for another species is never used in its place.

## TE annotation and genomic-region enrichment

To add TE enrichment, set the operator field `te_bed` to a BED of transposable elements only, for the same assembly (plain or gzip), and `te_source` to the public URL of the annotation it came from. The BED is mounted read-only into analysis jobs. Without it, reports show TE enrichment as unavailable, not as zero.

`portal/scripts/prepare_te_annotation.py` converts downloaded UCSC `rmsk` tables or RepeatMasker `.out` files. Supply `--source`, `--format rmsk` or `--format out`, `--sizes`, `--source-sizes`, `--output`, `--assembly` and `--source-url`; GenArk chromosome names may also need `--aliases`. `--primary` supplies the required chromosome list. Chromosome lengths must match the reference. The converter merges TE intervals and includes DNA, LINE, SINE, LTR, RC, Retroposon, PLE and Helitron classes; it excludes simple repeats, satellites, low complexity, RNA and unclassified repeats. A sidecar records source and BED checksums, assembly, included classes and coverage. Sources include [UCSC RepeatMasker tables](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=rmsk) and the matching accession's [GenArk assembly files](https://hgdownload.soe.ucsc.edu/hubs/).

The three genomic regions are assigned as before: promoter first, then gene body, then distal. TE overlap is counted on its own, so an alignment on a TE also belongs to one of the three regions. Each eligible alignment counts once per category, even if it overlaps several TE copies.

The background shown is the overlap fraction expected if alignments with the observed lengths were placed uniformly on the chromosomes they came from. It is calculated exactly, over every valid start position including chromosome ends, with no random simulation. Enrichment is the sample fraction divided by this background. The SVG metadata also records the plain fraction of genome bases that each category covers. If the background is zero or unavailable, no enrichment is given. Read these ratios as a description of the MAPQ-filtered alignments. They are not enrichment over an input control, they come with no significance test, and they are not corrected for how mappable repeats are.

## Shallow single-cell RNA references

Prepare the barcode files once on the operator host and verify them against an existing STAR catalog. The example uses an output directory separate from the original catalog.

```sh
python workflow/scripts/ont_qc.py prepare-scrna-barcodes --out /srv/ont-qc/references/scrna-barcodes
python portal/scripts/prepare_references.py enable-scrna \
  --catalog /srv/ont-qc/references/star/catalog.admin.json \
  --barcodes /srv/ont-qc/references/scrna-barcodes \
  --output /srv/ont-qc/references/scrna-catalog
```

The first command downloads four 10x on-lists, an MGI C4 barcode definition and the Parse on-list, and checks each file against its pinned SHA-256. The second command writes the absolute path of the `scrna_barcodes` directory to `catalog.admin.json`. In `catalog.public.json` it only adds availability flags to the existing reference descriptions. Use these two catalogs for the worker and the frontend. A reference offers shallow single-cell RNA when STARlong is enabled, the STAR manifest names that catalog reference, and the annotation's SHA-256 matches the index. Jobs read the verified barcode files locally, without network access.

Each reference can also name an assembly-matched `rna_family_gtf`, a UCSC `repeatmasker` table and an `rna_source_panel` directory containing `panel.fa` and `panel.json`. By default the workflow uses the host GTF and the bundled rRNA panel. To add a competitive species screen, configure the existing top-level `species_composition.indexes` map of Bowtie 2 prefixes. The screen requires the expected host and at least one competitor with complete indexes. `species_composition.assembly_aliases` can map a host catalog ID to the corresponding species-panel ID. Reports distinguish the host reference used for RNA alignment from the expected species-panel reference.
