def species_indexes(sample):
    ref = config["samples"][sample].get("reference", DEFAULT_REFERENCE)
    panel = dict(config["species_composition"]["indexes"])
    panel[ref] = reference_for(sample)["bowtie2_index"]
    return panel


def species_rna_inputs(wc):
    if assay(wc.sample) != "rnaseq" or not small_rna_panel(wc):
        return []
    return [f"{OUT}/qc/rna/{wc.sample}", f"{OUT}/prepared/{wc.sample}.rna.fastq.gz"]


rule species_composition:
    input:
        raw=fastqs,
        rna=species_rna_inputs,
        table=rules.prepare_library_units.output.reads,
        summary=rules.prepare_library_units.output.summary,
        script="workflow/scripts/species_composition.py",
        sequences="workflow/scripts/library_sequences.py",
        scopes="workflow/scripts/library_scopes.py",
    output:
        temp(f"{OUT}/qc/species_composition/{{sample}}.json"),
    threads: 4
    params:
        python=PYTHON,
        bowtie2=Bowtie2,
        rna_args=lambda wc, input: ["--rna", *input.rna] if input.rna else [],
        legs=lambda wc: ["--microc-leg-length", str(int(PARAMS.get("microc_leg_length", 100)))] if assay(wc.sample) == "microc" else [],
        indexes=lambda wc: json.dumps(species_indexes(wc.sample)),
        reference=lambda wc: config["samples"][wc.sample].get("reference", DEFAULT_REFERENCE),
    log:
        f"{OUT}/logs/species_composition/{{sample}}.log"
    conda:
        "../envs/ont-qc.yaml"
    shell:
        "{params.python:q} {input.script:q} --raw {input.raw:q} --table {input.table:q} "
        "--summary {input.summary:q} --reference {params.reference:q} --indexes {params.indexes:q} "
        "--bowtie2 {params.bowtie2:q} --threads {threads} {params.legs:q} {params.rna_args:q} --output {output:q} > {log:q} 2>&1"
