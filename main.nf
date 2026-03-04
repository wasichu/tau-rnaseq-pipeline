// main.hf
params.reads = "SRR27985027_{1,2}.fastq"

process FASTQC {
  input:
  path reads

  output:
  path "*.html"

  script:
  """
  fastqc ${reads}
  """
}

workflow {
  read_pairs_ch = Channel.fromPath(params.reads)
  FASTQC(read_pairs_ch)
}
