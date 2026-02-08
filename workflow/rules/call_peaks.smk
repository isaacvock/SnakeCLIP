### Alternatively, identify regions of transcript end clusters, representing likely
### cleavage and polyadenylation sites
rule cluster_PAS_bedtools:
    input:
        "results/merge_3pend_bg/merged_3pend_{strand}.bg",
    output:
        "results/call_PAS/bedtools_clusters_{strand}.bg",
    log:
        "logs/call_PAS_bedtools/bedtools_cluster_{strand}.log",
    params:
        extra=config.get("bedtools_cluster_distance", 50),
    conda:
        "../envs/genomictools.yaml"
    threads: 1
    shell:
        """
        bedtools cluster -d {params.extra} -i {input} > {output} 2>{log}
        """


### Get coverage, start & end for all peak clusters
rule summarise_PAS_clusters:
    input:
        "results/call_PAS/bedtools_clusters_{strand}.bg",
    output:
        "results/summarise_PAS_clusters/summarise_clusters_{strand}.bg",
    log:
        "logs/summarise_PAS_clusters/{strand}.log",
    conda:
        "../envs/genomictools.yaml"
    threads: 1
    shell:
        """
        bedtools groupby -g 1,5 -c 2,3,4 -o min,max,sum -i {input} > {output} 2> {log}
        """


### Use peak calls to make UTR GTF
# Strand logic a bit confusing as + is - and - is + due to reverse
# strandedness of libraries
rule make_threepUTR_gtf:
    input:
        bed=expand(
            "results/summarise_PAS_clusters/summarise_clusters_{strand}.bg",
            strand=["minus", "plus"],
        ),
        gtf=config.get("annotation"),
    output:
        "results/threepUTR_annotation.gtf",
    log:
        "logs/make_threepUTR_gtf/make_threepUTR_gtf.log",
    conda:
        "../envs/Rbio.yaml"
    params:
        rscript=workflow.source_path("../scripts/make_3pgtf.R"),
        coverage=config.get("cluster_coverage", 100),
        fxn=config.get("cluster_fxn", 0.0),
        extension=config.get("extension", 0),
    threads: 1
    shell:
        """
        chmod +x {params.rscript}
        {params.rscript} \
            --bed_minus {input.bed[0]} \
            --bed_plus {input.bed[1]} \
            --gtf {input.gtf} \
            --output {output} \
            --extension {params.extension} \
            --min_coverage {params.coverage} \
            --min_fxn {params.fxn} 1> {log} 2>&1
        """
