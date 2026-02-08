if config.get("aligner", "star") == "star":

    # Build STAR index
    rule index:
        input:
            fasta=config["genome"],
            gtf=config["annotation"],
        output:
            outdir=directory(config.get("indices", "star_index")),
            outfile=star_indices,
        params:
            extra=config["star_index_params"],
        log:
            "logs/index/star_index_genome.log",
        conda:
            "../envs/star.yaml"
        threads: 24
        script:
            "../scripts/star-index.py"

    # Align with STAR
    # I think passing GTF here is redundant given how
    # indexing is done, but I don't think it hurts and
    # can catch provided-index-edge-cases
    rule align:
        input:
            unpack(get_fq),
            idx=config.get("indices", "star_index"),
            gtf=config["annotation"],
        output:
            aln="results/align/{sample}.bam",
            reads_per_gene="results/align/{sample}_ReadsPerGene.out.tab",
            log="results/align/{sample}_Log.out",
            sj="results/align/{sample}_SJ.out.tab",
            log_final="results/align/{sample}_Log.final.out",
        log:
            "logs/align/{sample}_star.log",
        params:
            extra=lambda wc, input: " ".join(
                [
                    "--outSAMtype BAM SortedByCoordinate",
                    "--quantMode GeneCounts",
                    f'--sjdbGTFfile "{input.gtf}"',
                    lookup(within=config, dpath="star_align_params", default=""),
                ]
            ),
        threads: 24
        wrapper:
            "v7.2.0/bio/star/align"

elif config.get("aligner", "star") == "hisat2":
    ValueError("aligner currently can only be star")

    ### INDEX BUILDING

    # Get exons from annotation using hisat2's custom python script
    rule get_exons:
        input:
            annotation=config["annotation"],
        output:
            "results/get_exons/exons.exon",
        log:
            "logs/get_exons/exons.log",
        conda:
            "../envs/hisat2.yaml"
        threads: 1
        shell:
            "hisat2_extract_exons.py {input.annotation} 1> {output} 2> {log}"

    # Get splice sites from annotation using hisat2's custom python script
    rule get_ss:
        input:
            annotation=config["annotation"],
        output:
            "results/get_ss/splice_sites.ss",
        log:
            "logs/get_ss/ss.log",
        conda:
            "../envs/hisat2.yaml"
        threads: 1
        shell:
            "hisat2_extract_splice_sites.py {input.annotation} 1> {output} 2> {log}"

    # Build hisat2 index
    rule index:
        input:
            fasta=config["genome"],
            annotation=config["annotation"],
            ss="results/get_ss/splice_sites.ss",
            exons="results/get_exons/exons.exon",
        output:
            directory(config["indices"]),
        params:
            prefix=HISAT2_BASE,
            extra="{} {}".format(
                "--ss results/get_ss/splice_sites.ss --exon results/get_exons/exons.exon",
                config["hisat2_index_params"],
            ),
        log:
            "logs/index/hisat2_index.log",
        threads: 20
        wrapper:
            "v7.6.1/bio/hisat2/index"

    ### ALIGNMENT

    rule align:
        input:
            reads=unpack(get_fq),
            idx=config["indices"],
        output:
            "results/align/{sample}.bam",
        log:
            "logs/align/{sample}_hisat2.log",
        params:
            extra="{}".format(config["hisat2_align_params"]),
        threads: 20
        wrapper:
            "v7.6.1/bio/hisat2/align"


### Filtering out multi-mappers, unmapped reads, and reads missing their pair
rule filter:
    input:
        "results/align/{sample}.bam",
    output:
        "results/filter/{sample}.bam",
    log:
        "logs/filter/{sample}.log",
    conda:
        "../envs/genomictools.yaml"
    threads: 4
    shell:
        """
        samtools view -@ {threads} -bh -F 0x4 -F 0x8 -F 0x100 -F 0x200 -F 0x400 -F 0x800 -o {output} {input} 1> {log} 2>&1
        """
