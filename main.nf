#!/usr/bin/env nextflow

/*
 * RNA-seq Analysis Pipeline
 * 
 * Processes paired-end RNA-seq data through:
 * 1. Quality Control (FastQC)
 * 2. Adapter Trimming (Trim Galore)
 * 3. Quantification (Salmon - alignment-free)
 *
 * Author: Garrett
 * Last updated: 2026-04-07
 */

// ============================================================
// PARAMETERS
// ============================================================

// Input/Output
params.reads = "data/fastq/*_{1,2}.fastq"
params.outdir = "results"

// Reference files
params.salmon_index = "reference/salmon_index_v49"

// ============================================================
// PROCESSES
// ============================================================

/*
 * Quality Control
 * Generates HTML reports and zip files with quality metrics
 */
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

/*
 * Adapter Trimming
 * Removes adapter sequences and low-quality bases
 * Uses 4 threads for parallel processing
 */
process TRIM {
    publishDir "${params.outdir}/trimmed", mode: 'copy'

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path("*_val_*.fq")

    script:
    """
    trim_galore --cores 4 --paired ${reads[0]} ${reads[1]}
    """
}

/*
 * Salmon Quantification
 * Alignment-free transcript quantification
 * 
 * maxForks 1: Process one sample at a time to avoid memory issues
 * -l A: Automatic library type detection
 * --validateMappings: Use selective alignment for improved accuracy
 */
process SALMON_QUANT {
    publishDir "${params.outdir}/salmon", mode: 'copy'
    maxForks 1  // Sequential processing for 16GB RAM systems

    input:
    tuple val(sample_id), path(reads)

    output:
    path "${sample_id}"

    script:
    """
    salmon quant -i ${params.salmon_index} \
                 -l A \
                 -1 ${reads[0]} \
                 -2 ${reads[1]} \
                 -o ${sample_id} \
                 --validateMappings
    """
}

// ============================================================
// WORKFLOW
// ============================================================

workflow {
    // Create channel from paired FASTQ files
    read_pairs_ch = Channel
        .fromFilePairs(params.reads, checkIfExists: true)

    // Execute pipeline
    FASTQC(read_pairs_ch)
    trimmed = TRIM(read_pairs_ch)
    SALMON_QUANT(trimmed)
}
