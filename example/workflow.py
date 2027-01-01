import os
from gwflow import Workflow
from gwflow_genomics import BamSample
from gwflow_hmftools_lilac import lilac

inputs = dict(tumor=BamSample("T", "T.bam", "T.bam.bai"), normal=BamSample("N", "N.bam", "N.bam.bai"),
            purple={"gene_copy_numbers": "T.purple.cnv.gene.tsv", "somatic_vcf": "T.purple.somatic.vcf.gz",
                    "somatic_tbi": "T.purple.somatic.vcf.gz.tbi"},
            fasta="ref.fa", fai="ref.fa.fai", sequence_dict="ref.dict",
            reference_files={k: k for k in ("hla.38.bed", "hla_ref_aminoacid_sequences.csv",
                                             "hla_ref_nucleotide_sequences.csv", "lilac_allele_frequencies.csv")})
gwf = Workflow()
task = lilac(**inputs, resources=dict(cores=4, memory="16g", walltime="12:00:00"),
                 image=os.environ.get("WORKFLOW_SIF"))
analysis = gwf.task(task, key="pair")
