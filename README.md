# RNA-seq Pipeline for Tau Pathology Study

## Project Overview
Analysis of iPSC-derived neuron RNA-seq data investigating P301S tau mutation and fibril seeding effects (PRJNA1076936)

## Pipeline Architecture
- Nextflow workflow orchestration
- Salmon for alignment-free quantification
- DESeq2 for differential expression

## Requirements
- Hardware: 16GB RAM minimum
- Storage: 1.5TB for raw data + processing
- Software: [list versions]

## Installation
[pixi setup, R packages]

## Usage
```bash
nextflow run main.nf \
  -work-dir /path/to/work \
  --reads '/path/to/*_{1,2}.fastq' \
  --outdir /path/to/results
```

## Results
- 19 samples processed
- 1,946 DEGs between P301S and WT
- [summary of findings]

## Key Decisions
- Switched from HISAT2 to Salmon due to memory constraints
- Used external storage for large FASTQ files
- [other engineering decisions]

## Files
- `main.nf` - Nextflow pipeline
- `deseq2_analysis.R` - Differential expression analysis
- `results/` - Output files
