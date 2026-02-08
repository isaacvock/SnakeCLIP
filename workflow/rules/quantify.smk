### Quantify 3'UTR usage (3'-end data)
# Not generalized for single-end data
rule quantify_3pUTR:
    input:
        bam="results/informative_read/{sample}_informative.bam",
        gtf="results/threepUTR_annotation.gtf",
    output:
        "results/quantify_3pUTR/{sample}_3pUTR.featureCounts",
    conda:
        "../envs/genomictools.yaml"
    params:
        strandedness=config.get("strandedness", "reverse"),
    log:
        "logs/quantify_3pUTR/{sample}.log",
    threads: 20
    shell:
        """
        library="{params.strandedness}"

        if [[ "$library" == "reverse" ]]; then
            strand=2
            readpos=5
        else
            strand=1
            readpos=3
        fi

        featureCounts -s "$strand" -a {input.gtf} -f \
            -O -t 3UTR -p -T {threads} --extraAttributes gene_id \
            --read2pos "$readpos" -o {output} {input.bam} 1> {log} 2>&1
        """


### Quantify gene expression (RNA-seq)
rule quantify_genes:
    input:
        bam="results/filter/{sample}.bam",
        gtf=config.get("annotation"),
    output:
        "results/quantify_genes/{sample}_gene.featureCounts",
    conda:
        "../envs/genomictools.yaml"
    params:
        strandedness=config.get("strandedness", "reverse"),
    log:
        "logs/quantify_genes/{sample}.log",
    threads: 20
    shell:
        """
        library="{params.strandedness}"

        if [[ "$library" == "reverse" ]]; then
            strand=2
        else
            strand=1
        fi

        featureCounts -s "$strand" -a {input.gtf} -f \
            -O --nonOverlap 0 -p -T {threads} --extraAttributes gene_id \
            -o {output} {input.bam} 1> {log} 2>&1
        """
