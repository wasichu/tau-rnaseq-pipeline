#!/usr/bin/env nextflow

// main.hf
params.read1 = "SRR27985027_1.fastq"
params.read2 = "SRR27985027_2.fastq"

params.index_dir = "/home/ap/Grams/Python/Bioinformatics/Reference/grch38_snp_tran"
params.gtf = "/home/ap/Grams/Python/Bioinformatics/Reference/gencode.v49.annotation.gtf"

process FASTQC {
  input:
  path read1
  path read2

  output:
  path "*.html"

  script:
  """
  fastqc ${read1} ${read2}
  """
}

process TRIM {
    input:
    path read1
    path read2

    output:
    path "*.fq"

    script:
    """
    trim_galore -j 4 --paired ${read1} ${read2}
    """
}

process ALIGN {
    input:
    path trimmed_reads

    output:
    path "*.bam"

    script:
    """
    hisat2 -x ${params.index_dir}/genome_snp_tran \
           -1 ${trimmed_reads[0]} \
           -2 ${trimmed_reads[1]} \
           -p 4 \
           | samtools view -Sb - > aligned.bam
    """
}

process QUANTIFY {
    input:
    path bam

    output:
    path "counts.txt"

    script:
    """
    featureCounts -p -t exon -g gene_id \
                  -a ${params.gtf} \
                  -o counts.txt \
                  ${bam}
    """
}

workflow {
  read1 = Channel.fromPath(params.read1)
  read2 = Channel.fromPath(params.read2)

  FASTQC(read1, read2)
  trimmed = TRIM(read1, read2)
  bam = ALIGN(trimmed)
  QUANTIFY(bam)
}
