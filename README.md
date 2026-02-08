# SnakeCLIP

eCLIP Snakemake pipeline. Inspired by ENCODE but reimagined to be more reproducible and robust.

## Pipeline outline

### Inputs

* IP FASTQs
* SMInput FASTQs
* Reference FASTA and GTF

### Steps

* QC (fastQC)
* Demultiplex and extract UMIs in a protocol-aware manner
* Adapter trimming
* Alignment
* Deduplication
* Create coverage tracks
* Call peaks
* SMInput normalization
* Identify reproducible peaks (IDR workflow)




