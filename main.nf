// main.hf
params.read1 = "SRR27985027_1.fastq"
params.read2 = "SRR27985027_2.fastq"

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

workflow {
  read1 = Channel.fromPath(params.read1)
  read2 = Channel.fromPath(params.read2)

  FASTQC(read1, read2)
  TRIM(read1, read2)
}
