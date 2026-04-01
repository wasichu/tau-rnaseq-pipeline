#!/usr/bin/env nextflow

// main.hf
params.outdir = "results"
params.reads = "/home/ap/usb/rnaseq-pipeline/*_{1,2}.fastq"

params.index_dir = "/home/ap/Grams/Python/Bioinformatics/Reference/grch38_snp_tran"
params.gtf = "/home/ap/Grams/Python/Bioinformatics/Reference/gencode.v49.annotation.gtf"
params.salmon_index = "/home/ap/Grams/Python/Bioinformatics/Reference/salmon_index"


process FASTQC {
  publishDir "${params.outdir}/fastqc", mode: 'copy'

  input:
  tuple val(sample_id), path(reads)

  output:
  path "*.html"
  path "*.zip"

  script:
  """
  fastqc ${reads}
  """
}

process TRIM {
    publishDir "${params.outdir}/trimmed", mode: 'copy'

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path("*_val_*.fq")

    script:
    """
    trim_galore -j 4 --paired ${reads[0]} ${reads[1]}
    """
}

process ALIGN {
    publishDir "${params.outdir}/aligned", mode: 'copy'
    maxForks 1

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path("${sample_id}.bam")

    script:
    """
    hisat2 -x ${params.index_dir}/genome_snp_tran \
           -1 ${reads[0]} \
           -2 ${reads[1]} \
           -p 4 \
           | samtools view -Sb - > ${sample_id}.bam
    """
}

process SALMON_QUANT {
    publishDir "${params.outdir}/salmon", mode: 'copy'
    maxForks 1
    
    input:
    tuple val(sample_id), path(reads)
    
    output:
    path "${sample_id}"
    
    script:
    """
    salmon quant -i ${params.salmon_index} \
                 -l A \
                 -1 ${reads[0]} -2 ${reads[1]} \
                 -o ${sample_id} \
                 --validateMappings
    """
}

process QUANTIFY {
    publishDir "${params.outdir}/counts", mode: 'copy'

    input:
    tuple val(sample_id), path(bam)

    output:
    path "${sample_id}_counts.txt"

    script:
    """
    featureCounts -p -t exon -g gene_id \
                  -a ${params.gtf} \
                  -o ${sample_id}_counts.txt \
                  ${bam}
    """
}

workflow {
  read_pairs_ch = Channel
    .fromFilePairs(params.reads, checkIfExists: true)

  FASTQC(read_pairs_ch)
  trimmed = TRIM(read_pairs_ch)
  SALMON_QUANT(trimmed)
}
