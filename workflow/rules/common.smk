import glob

import pandas as pd
from snakemake.utils import validate

import os
from pathlib import Path
from snakemake.exceptions import WorkflowError

##### CHECK VALIDITIY OF SAMPLES CSV #####


### Path to samples
SAMPLES_PATH = Path(config.get("samples"))


### Does samples file exist?
if not SAMPLES_PATH.exists():
    raise WorkflowError(f"Samples CSV not found!")


### Load sample information
samples = (
    pd.read_csv(SAMPLES_PATH, dtype={"sample_name": str})
    .set_index(["sample_name"], drop=False)
    .sort_index()
)


##### HELPFUL CONFIG PARSING #####

# Which adapter trimmer to use
TRIMMER = config.get("trimmer", "cutadapt")

# Need some sort of tangible file to confirm that alignment
# index has been built/exists
if config.get("indices", "index").endswith("/"):
    INDEX_PATH = str(config.get("indices", "index"))
    INDEX_PATH = INDEX_PATH[:-1]
else:
    INDEX_PATH = str(config.get("indices", "index"))
star_indices = glob.glob(f"{INDEX_PATH}/genomeParameters.txt")

##### FUNCTIONS USED THROUGHOUT #####


### Get paths to fastqs for trimming
def get_units_fastqs(wildcards):
    s = samples.loc[(wildcards.sample)]
    if pd.isna(s["fq1"]):
        # SRA sample (always paired-end for now)
        accession = s["sra"]
        PE = s["PE"]
        if PE:
            return expand(
                "sra/{accession}_{read}.fastq",
                accession=accession,
                read=["R1", "R2"],
            )
        else:
            return expand(
                "sra/{accession}_{read}.fastq",
                accession=accession,
                read=["R1", "R2"],
            )
    if not is_paired_end(wildcards.sample):
        return [
            s["fq1"],
        ]
    else:
        return [s["fq1"], s["fq2"]]


### Figure out if sample is paired end
def is_paired_end(sample):
    sample_units = samples.loc[sample]
    fq2_null = bool(sample_units["fq2"])
    sra_null = bool(sample_units["sra"])
    paired = ~fq2_null | ~sra_null
    return paired


### Get paths to fastqs for alignment
def get_fq(wildcards):
    if config["trim_reads"]:
        # activated trimming, use trimmed data
        if is_paired_end(wildcards.sample):
            # paired-end sample
            return dict(
                zip(
                    ["fq1", "fq2"],
                    expand(
                        "results/trimmed/{sample}_{read}.fastq.gz",
                        read=["R1", "R2"],
                        **wildcards,
                    ),
                )
            )
        # single end sample
        return {"fq1": "results/trimmed/{sample}_single.fastq.gz".format(**wildcards)}
    else:
        # no trimming, use raw reads
        fqs = get_units_fastqs(wildcards)
        if len(fqs) == 1:
            return {"fq1": f"{fqs[0]}"}
        elif len(fqs) == 2:
            return {"fq1": f"{fqs[0]}", "fq2": f"{fqs[1]}"}
        else:
            raise ValueError(f"Expected one or two fastq file paths, but got: {fqs}")


### What samples get merged
SAMPS_TO_MERGE = samples["sample_name"].tolist()


### Get final output
def get_final_output():
    ### What needs to be included?
    # 1) bam files
    # 2) Coverage tracks
    # 3) +/- bedgraphs, for 3'-end data
    # 4) PAS calls by PINTs for 3'-end data
    # 5) PAS calls by Bedtools for 3'-end data
    # 6) 3'UTR annotation for 3'-end data
    # 7) featureCounts 3'UTR quantification (3'-seq data)
    # 8) +/- bigwigs, for 3'-end data, one per sample
    # 9) featureCounts gene quantification (RNA-seq data)

    # 1)
    final_output = expand("results/align/{sample}.bam", sample=SAMPS_TO_MERGE)

    if config.get("method", "3pseq") == "3pseq":
        if config.get("run_PINTS", False):
            # 4)
            final_output.append("results/call_PAS/PAS_1_divergent_peaks.bed")

        # 5)
        final_output.append(
            expand(
                "results/summarise_PAS_clusters/summarise_clusters_{strand}.bg",
                strand=["plus", "minus"],
            )
        )

        # 3)
        final_output.append(
            expand(
                "results/merge_3pend_bg/merged_3pend_{strand}.bg",
                strand=["plus", "minus"],
            )
        )

        # 6)
        final_output.append("results/threepUTR_annotation.gtf")

        # 7)
        final_output.append(
            expand(
                "results/quantify_3pUTR/{sample}_3pUTR.featureCounts",
                sample=SAMPS_TO_MERGE,
            )
        )

        # 8)
        final_output.append(
            expand(
                "results/threep_end_bw/{sample}_{strand}.bw",
                sample=SAMPS_TO_MERGE,
                strand=["plus", "minus"],
            )
        )

    else:
        # 9)
        final_output.append(
            expand(
                "results/quantify_genes/{sample}_gene.featureCounts",
                sample=SAMPS_TO_MERGE,
            )
        )

    # 2)
    final_output.append(expand("results/coverage/{sample}.bw", sample=SAMPS_TO_MERGE))

    return final_output
