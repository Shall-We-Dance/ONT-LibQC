rule rna_prepare:
    input:
        script="workflow/scripts/rna_prepare.py",
        inserts=f"{OUT}/prepared/{{sample}}.inserts.fastq.gz",
        reads=f"{OUT}/qc/adapters/{{sample}}.reads.tsv.gz",
    output:
        fastq=temp(f"{OUT}/prepared/{{sample}}.rna.fastq.gz"),
        summary=temp(f"{OUT}/qc/rna_preparation/{{sample}}.json"),
        units=temp(f"{OUT}/qc/rna_preparation/{{sample}}.units.tsv.gz"),
    wildcard_constraints:
        sample="|".join(RNA) if RNA else "(?!)"
    params:
        python=PYTHON,
        p5=lambda wc: int(config["samples"][wc.sample].get("rna_trim_p5_bp", 0)),
        p7=lambda wc: int(config["samples"][wc.sample].get("rna_trim_p7_bp", 0)),
        structure=library_structure_config,
    conda:
        "../envs/ont-qc.yaml"
    shell:
        "{params.python:q} {input.script:q} --fastq {input.inserts:q} --read-table {input.reads:q} --output {output.fastq:q} --summary {output.summary:q} --units-tsv {output.units:q} --structure-json {params.structure:q} --p5 {params.p5} --p7 {params.p7}"


rule rna_sources:
    input:
        script="workflow/scripts/rna_sources.py",
        inserts=f"{OUT}/prepared/{{sample}}.rna.fastq.gz",
        reference="workflow/resources/rna_sources/panel.fa",
        manifest="workflow/resources/rna_sources/panel.json",
    output:
        units=temp(f"{OUT}/qc/rna_sources/{{sample}}.units.tsv.gz"),
        summary=temp(f"{OUT}/qc/rna_sources/{{sample}}.json"),
    log:
        f"{OUT}/logs/rna_sources/{{sample}}.log"
    wildcard_constraints:
        sample="|".join(RNA) if RNA else "(?!)"
    params:
        python=PYTHON,
        minimap2=MINIMAP2,
    conda:
        "../envs/ont-qc.yaml"
    shell:
        r"""
        mkdir -p $(dirname {log:q})
        {params.python:q} {input.script:q} --input {input.inserts:q} \
          --reference-fasta {input.reference:q} --reference-manifest {input.manifest:q} \
          --output {output.units:q} --summary {output.summary:q} --minimap2 {params.minimap2:q} > {log:q} 2>&1
        """


def rna_mode(wc, key):
    value = config["samples"][wc.sample].get(key, "auto")
    if isinstance(value, bool):
        return "on" if value else "off"
    if value not in ("auto", "on", "off"):
        raise ValueError(f"Sample {wc.sample}: {key} must be auto, on or off")
    return value


def small_rna_resources(wc):
    """Generic resources: host index, RepeatMasker table and miRBase mature sequences."""
    if rna_mode(wc, "small_rna") == "off":
        return {}
    ref = reference_for(wc.sample)
    shared = config.get("small_rna", {})
    files = {"repeatmasker": ref.get("repeatmasker"), "mirbase": ref.get("mirbase_mature", shared.get("mirbase_mature"))}
    return {key: value for key, value in files.items() if value}


def small_rna_args(wc):
    if rna_mode(wc, "small_rna") == "off":
        return []
    ref = reference_for(wc.sample)
    mapper = config["samples"][wc.sample].get("small_rna_mapper", "bowtie2")
    if mapper not in ("bowtie2", "starlong"):
        raise ValueError("small_rna_mapper must be bowtie2 or starlong")
    index = ref.get("star_index" if mapper == "starlong" else "bowtie2_index")
    args = ["--small-rna-mapper", mapper]
    if not index:
        return args
    args += ["--small-rna-genome", index]
    args += ["--starlong", STARLONG] if mapper == "starlong" else ["--bowtie2", Bowtie2]
    for name in ("pirna_lengths", "sirna_lengths"):
        value = config["samples"][wc.sample].get(name)
        if value is not None:
            args += ["--" + name.replace("_", "-"), str(value)]
    for key, value in small_rna_resources(wc).items():
        args += ["--" + key, value]
    if ref.get("small_rna_mirbase_species"):
        args += ["--mirbase-species", ref["small_rna_mirbase_species"]]
    pirna = ref.get("small_rna_pirna", "auto")
    if isinstance(pirna, bool):
        pirna = "on" if pirna else "off"
    args += ["--small-rna-pirna", str(pirna),
             "--random-match-rate", str(config.get("species_composition", {}).get("random_match_rate", 0.01))]
    return args


def species_calls_input(wc):
    """Per-unit species calls colour the RNA family and region bars when a panel is configured."""
    if config.get("species_composition", {}).get("indexes"):
        return [f"{OUT}/qc/species_composition/{wc.sample}.units.tsv.gz"]
    return []


rule rna_qc:
    input:
        script="workflow/scripts/rna_qc.py",
        small_script="workflow/scripts/small_rna.py",
        small_resources=lambda wc: list(small_rna_resources(wc).values()),
        engine="workflow/scripts/species_screen.py",
        palette="workflow/scripts/report_palette.py",
        motifs="workflow/scripts/rna_motifs.py",
        sequences="workflow/scripts/library_sequences.py",
        bam=f"{OUT}/bam/{{sample}}.bam",
        bai=f"{OUT}/bam/{{sample}}.bam.bai",
        annotation=annotation_input,
        reads=f"{OUT}/qc/adapters/{{sample}}.reads.tsv.gz",
        assignments=f"{OUT}/qc/adapters/{{sample}}.index_assignments.tsv.gz",
        inserts=f"{OUT}/prepared/{{sample}}.rna.fastq.gz",
        preparation=f"{OUT}/qc/rna_preparation/{{sample}}.json",
        preparation_units=f"{OUT}/qc/rna_preparation/{{sample}}.units.tsv.gz",
        source_units=f"{OUT}/qc/rna_sources/{{sample}}.units.tsv.gz",
        source_summary=f"{OUT}/qc/rna_sources/{{sample}}.json",
        species=species_calls_input,
    output:
        evidence=temp(directory(f"{OUT}/qc/rna/{{sample}}")),
    threads: 4
    log:
        f"{OUT}/logs/rna/{{sample}}.log"
    wildcard_constraints:
        sample="|".join(RNA) if RNA else "(?!)"
    params:
        python=PYTHON,
        samtools=SAMTOOLS,
        small=lambda wc: rna_mode(wc, "small_rna"),
        motifs=lambda wc: rna_mode(wc, "motif_analysis"),
        small_args=small_rna_args,
        species=lambda wc, input: ["--species-calls", input.species[0]] if input.species else [],
        assay=lambda wc: assay(wc.sample),
        mapq=MAPQ,
        assembly=lambda wc: str(reference_for(wc.sample).get("assembly", reference_name(wc.sample))),
    conda:
        "../envs/ont-qc.yaml"
    shell:
        r"""
        mkdir -p $(dirname {log:q})
        {params.python:q} {input.script:q} --bam {input.bam:q} --gtf {input.annotation:q} \
          --read-table {input.reads:q} --fastq {input.inserts:q} \
          --index-assignments {input.assignments:q} --preparation-json {input.preparation:q} --assembly {params.assembly:q} \
          --preparation-tsv {input.preparation_units:q} --source-assignments {input.source_units:q} --source-summary {input.source_summary:q} \
          --sample {wildcards.sample:q} --assay {params.assay:q} --out-dir {output.evidence:q} \
          --motif-analysis {params.motifs:q} --small-rna {params.small:q} {params.small_args:q} {params.species:q} --threads {threads} --samtools {params.samtools:q} --mapq {params.mapq} > {log:q} 2>&1
        """
