### Combine bams for single PINTS call
rule merge_full_bams:
    input:
        expand("results/filter/{sample}.bam", sample=SAMPS_TO_MERGE),
    output:
        "results/merged/merged.bam",
    log:
        "logs/merge_bams/merge.log",
    conda:
        "../envs/genomictools.yaml"
    threads: 8
    shell:
        """
        samtools merge -o {output} -@ {threads} {input} 1> {log} 2>&1
        """


### Combine bams with only informative read kept for single bedtools call
rule merge_informative_bams:
    input:
        expand(
            "results/informative_read/{sample}_informative.bam", sample=SAMPS_TO_MERGE
        ),
    output:
        "results/merged/merged_informative.bam",
    log:
        "logs/merge_informative_bams/merge.log",
    conda:
        "../envs/genomictools.yaml"
    threads: 8
    shell:
        """
        samtools merge -o {output} -@ {threads} {input} 1> {log} 2>&1
        """
