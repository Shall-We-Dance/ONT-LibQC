def species_indexes(sample):
    ref = config["samples"][sample].get("reference", DEFAULT_REFERENCE)
    panel = dict(config["species_composition"]["indexes"])
    panel[ref] = reference_for(sample)["bowtie2_index"]
    return panel


def species_prepared_inputs(wc):
    # RNA assays screen the technically trimmed inserts used by RNA QC.
    return [f"{OUT}/prepared/{wc.sample}.rna.fastq.gz"] if wc.sample in RNA else []


rule species_composition:
    input:
        raw=fastqs,
        prepared=species_prepared_inputs,
        table=rules.prepare_library_units.output.reads,
        summary=rules.prepare_library_units.output.summary,
        script="workflow/scripts/species_composition.py",
        sequences="workflow/scripts/library_sequences.py",
        engine="workflow/scripts/species_screen.py",
        scopes="workflow/scripts/library_scopes.py",
    output:
        json=temp(f"{OUT}/qc/species_composition/{{sample}}.json"),
        units=temp(f"{OUT}/qc/species_composition/{{sample}}.units.tsv.gz"),
    threads: 4
    params:
        python=PYTHON,
        bowtie2=Bowtie2,
        prepared=lambda wc, input: ["--prepared", input.prepared[0]] if input.prepared else [],
        rate=lambda wc: float(config["species_composition"].get("random_match_rate", 0.01)),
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
        "--bowtie2 {params.bowtie2:q} --random-match-rate {params.rate} --threads {threads} {params.legs:q} {params.prepared:q} --output {output.json:q} --units-output {output.units:q} > {log:q} 2>&1"
