import shlex
from pathlib import Path

from gwflow import Task, task_template

from .inputs import validate
from .parameters import validate_sample
from .resources import job_budget


@task_template
def lilac(*, tumor, normal, purple, fasta, fai, sequence_dict, reference_files, resources, image) -> Task:
    """Run hmftools-lilac:2.0--hdfd78af_0 in an explicitly staged SIF."""
    options, heap = job_budget(resources)

    name = tumor.sample_name
    validate_sample(name)
    validate_sample(normal.sample_name)
    if name == normal.sample_name:
        raise ValueError("Provide distinct tumor and normal samples")
    staged = {"tumor.bam": tumor.bam, "tumor.bam.bai": tumor.bai,
              "normal.bam": normal.bam, "normal.bam.bai": normal.bai,
              "reference.fa": fasta, "reference.fa.fai": fai, "reference.dict": sequence_dict,
              f"purple/{name}.purple.cnv.gene.tsv": purple["gene_copy_numbers"],
              f"purple/{name}.purple.somatic.vcf.gz": purple["somatic_vcf"],
              f"purple/{name}.purple.somatic.vcf.gz.tbi": purple["somatic_tbi"]}
    for filename in ("hla.38.bed", "hla_ref_aminoacid_sequences.csv",
                     "hla_ref_nucleotide_sequences.csv", "lilac_allele_frequencies.csv"):
        staged["hla/" + filename] = reference_files[filename]
    outputs = {"alleles": f"{name}.lilac.tsv", "qc": f"{name}.lilac.qc.tsv"}
    args = ["lilac", f"-Xmx{heap}m", "-sample", name, "-reference_bam", "normal.bam",
            "-tumor_bam", "tumor.bam", "-purple_dir", "purple/", "-ref_genome", "reference.fa",
            "-ref_genome_version", "38", "-resource_dir", "hla/", "-freq_score_penalty", "0.0009",
            "-genes", "ALL", "-sequencing_type", "ILLUMINA", "-threads", str(options["cores"]),
            "-output_dir", "./"]

    validate(staged, image)
    task = Task(inputs=list(staged.values()))
    target = task.target("process", inputs=task.inputs, stage_as=staged,
                         outputs=list(outputs.values()), image=Path(image), **options)
    target << shlex.join(args)
    for key, filename in outputs.items():
        task.retain(key, source=target.output(filename), path=filename)
    return task
