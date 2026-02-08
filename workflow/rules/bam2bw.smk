### For paired-end experiments, keep only the read that "matters"
# Read 1, first nucleotide represents the transcript end
rule get_informative_read:
    input:
        "results/filter/{sample}.bam",
    output:
        "results/informative_read/{sample}_informative.bam",
    log:
        "logs/get_informative_read/{sample}.log",
    conda:
        "../envs/genomictools.yaml"
    threads: 8
    shell:
        """
        samtools view -@ {threads} -hb -f 64 {input} -o {output} 1> {log} 2>&1
        """


### Convert to PAS location tracks
# Input generated in merge.smk rule
# Strandedness handling a bity wonky
rule bam_to_3pend_bg:
    input:
        "results/informative_read/{sample}_informative.bam",
    output:
        "results/bam2bg/{sample}_informative_{strand}.bg",
    log:
        "logs/bam2_3pend_bg/{sample}_{strand}.log",
    conda:
        "../envs/genomictools.yaml"
    params:
        strandedness=config.get("strandedness", "reverse"),
    threads: 1
    shell:
        r"""
        strand="{wildcards.strand}"
        library="{params.strandedness}"

        if [[ "$strand" == "plus" ]]; then
            if [[ "$library"  == "reverse" ]]; then
                strand_symbol="-"
            else
                strand_symbol="+"
            fi
        elif [[ "$strand" == "minus" ]]; then
            if [[ "$library"  == "reverse" ]]; then
                strand_symbol="+"
            else
                strand_symbol="-"
            fi
        fi

        genomeCoverageBed -ibam {input} -bg -strand "$strand_symbol" -5 \
        | LC_COLLATE=C sort -k1,1 -k2,2n > {output} 2>{log}
        """


rule chrom_sizes_from_fasta:
    input:
        fa=config.get("genome"),
    output:
        sizes="chrom_sizes/genome.chrom.sizes",
    conda:
        "../envs/genomictools.yaml"
    log:
        "logs/chrom_sizes_from_fasta/sizes.log",
    shell:
        r"""
        set -euo pipefail
        samtools faidx {input.fa}
        cut -f1,2 {input.fa}.fai > {output.sizes} 2>{log}
        """


rule end_bg_to_bw:
    input:
        bg="results/bam2bg/{sample}_informative_{strand}.bg",
        sizes="chrom_sizes/genome.chrom.sizes",
    output:
        "results/threep_end_bw/{sample}_{strand}.bw",
    conda:
        "../envs/genomictools.yaml"
    log:
        "logs/end_bg_to_bw/{sample}_{strand}.log",
    shell:
        """
        bedGraphToBigWig {input.bg} {input.sizes} {output} 1> {log} 2>&1
        """


rule merge_3pend_bg:
    input:
        expand(
            "results/bam2bg/{sample}_informative_{{strand}}.bg", sample=SAMPS_TO_MERGE
        ),
    output:
        "results/merge_3pend_bg/merged_3pend_{strand}.bg",
    params:
        strandedness=config.get("strandedness", "reverse"),
        coverage_cutoff=config.get("coverage_cutoff", 10),
    conda:
        "../envs/genomictools.yaml"
    log:
        "logs/merge_3pend_bg/{strand}.log",
    shell:
        r"""
        T={params.coverage_cutoff}
        strand="{wildcards.strand}"
        library="{params.strandedness}"

        if [[ "$strand" == "plus" ]]; then
            if [[ "$library"  == "reverse" ]]; then
                strand_symbol="-"
            else
                strand_symbol="+"
            fi
        elif [[ "$strand" == "minus" ]]; then
            if [[ "$library"  == "reverse" ]]; then
                strand_symbol="+"
            else
                strand_symbol="-"
            fi
        fi

        bedtools unionbedg -filter 0 -i {input} \
        | awk 'BEGIN{{OFS="\t"}}{{s=0; for(i=4;i<=NF;i++) s+=$i; print $1,$2,$3,s}}' \
        | awk -v T="$T" -v OFS='\t' '$4>=T' \
        | LC_COLLATE=C sort -k1,1 -k2,2n > {output} 2>{log}
        """


### Coverage tracks for all samples


# Need to index bams first
rule index_bams:
    input:
        "results/filter/{sample}.bam",
    output:
        "results/filter/{sample}.bam.bai",
    conda:
        "../envs/genomictools.yaml"
    log:
        "logs/index_bams/{sample}.log",
    threads: 8
    shell:
        """
        samtools index -@ {threads} {input} 1> {log} 2>&1
        """


# Then can make coverage tracks
rule coverage_tracks:
    input:
        bam="results/filter/{sample}.bam",
        bai="results/filter/{sample}.bam.bai",
    output:
        "results/coverage/{sample}.bw",
    log:
        "logs/coverage_tracks/{sample}.log",
    conda:
        "../envs/genomictools.yaml"
    params:
        extra=config.get("deeptools_params", ""),
    threads: 8
    shell:
        """
        bamCoverage {params.extra} -p {threads} -b {input.bam} -o {output} 1> {log} 2>&1
        """
