# RNA-seq Analysis Pipeline: iPSC Tau Pathology Model

This repo contains a hands-on bioinformatics project applying RNA-seq analysis techniques to real published data, demonstrating end-to-end pipeline development from data acquisition through statistical analysis.

## Project Overview

Differential expression analysis of [PRJNA1076936](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1076936) investigating P301S tau mutation and fibril seeding effects in human iPSC-derived neurons.

The pipeline in this repo roughly follows the guidance of [an NIH article](https://pmc.ncbi.nlm.nih.gov/articles/PMC12067304/) on basic RNQ sequencing data processing.


## Key Findings

- 1,946 genes differentially expressed between P301S and WT
- P301S mutation drives 44% of transcriptional variance
- Tau fibril seeding contributes additional 10% variance
- UFMylation pathway genes show stable expression (functional requirement without transcriptional change)

---

## Installation

### Prerequisites
- Linux system (tested on Arch Linux)
- ~16GB RAM minimum
- ~1.5TB storage for full analysis

### 1. Install Pixi Package Manager
```bash
curl -fsSL https://pixi.sh/install.sh | bash
# Restart shell or source your profile
```

### 2. Clone Repository
```bash
git clone https://github.com/yourusername/rnaseq-pipeline.git
cd rnaseq-pipeline
```

### 3. Install Pipeline Dependencies
```bash
# Install all bioinformatics tools from pixi.toml
pixi install

# Verify installations
pixi run fastqc --version    # 0.12.1
pixi run salmon --version    # 1.10.0+
pixi run nextflow -version   # 23.10.0+
```

### 4. Install R and Dependencies
```bash
# Install R via system package manager (recommended)
sudo pacman -S r-base gcc-fortran  # Arch Linux
# OR: sudo apt install r-base gfortran  # Ubuntu/Debian

# Set CRAN mirror (one-time setup)
echo 'options(repos = c(CRAN = "https://cloud.r-project.org"))' >> ~/.Rprofile

# Install R packages
Rscript scripts/install_packages.R
```

### 5. Download Reference Files

See [Data Sources](#data-sources--reference-files) section below for:
- GENCODE transcriptome and GTF files
- Building Salmon index
- Downloading SRA data (optional)

### Verify Installation
```bash
# Check all tools are available
pixi run salmon --version
pixi run fastqc --version
pixi run trim_galore --version
pixi run nextflow -version

# Check R packages
Rscript -e "packageVersion('DESeq2')"
Rscript -e "packageVersion('tximport')"
```

## Data Sources & Reference Files

Note that the files needed for the pipeline (the FASTQ samples, the reference genome and the salmon index) are not checked into the repo and need to be obtained using the instructions below before first running the Nextflow pipeline.

### Raw Sequencing Data

**Source:** NCBI Sequence Read Archive (SRA)  
**BioProject:** [PRJNA1076936](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1076936)  
**Publication:** "Human iPSC-derived neuron model of tauopathy reveals UFMylation as a modifier of tau propagation"  
**Data Type:** Paired-end RNA-seq (Illumina NovaSeq 6000, 2×202bp reads)  
**Samples:** 19 samples across 4 experimental conditions  

**Sample breakdown:**
- 5 samples: WT (4R tau) + Vehicle (untreated)
- 5 samples: WT (4R tau) + K18 tau fibrils
- 5 samples: P301S mutant + Vehicle (untreated)
- 4 samples: P301S mutant + K18 tau fibrils

**Download instructions:**
```bash
# Option 1: Using SRA Toolkit (requires ~1.2TB storage)
# Install sra-tools if not using pixi
pixi add sra-tools  # or: conda install -c bioconda sra-tools

# Download sample metadata
# Go to: https://www.ncbi.nlm.nih.gov/Traces/study/?acc=PRJNA1076936
# Click "Metadata" → Download "SraRunTable.txt"

# Download all samples (parallel downloads, adjust -P based on bandwidth)
cat srr_accessions.txt | xargs -n 1 -P 2 fasterq-dump --progress --outdir data/fastq/

# Expected download time: 4-8 hours (bandwidth dependent)
```

**SRR Accession list (`scripts/SRR_Acc_List.txt`)**

**Expected file sizes:**
- Per sample (paired-end): 20-40 GB
- Total for 19 samples: ~1.2 TB

---

### Reference Genome & Annotations

**Source:** [GENCODE Human Release 49](https://www.gencodegenes.org/human/release_49.html)  
**Genome build:** GRCh38.p14  
**Release date:** January 2024

#### Transcriptome FASTA (for Salmon quantification)
```bash
# Create reference directory
mkdir -p reference

# Download transcriptome sequences
wget -P reference/ \
  https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.transcripts.fa.gz

# Verify download (optional)
md5sum reference/gencode.v49.transcripts.fa.gz
# Expected: [checksum from GENCODE site]
```

**File details:**
- Filename: `gencode.v49.transcripts.fa.gz`
- Size: ~52 MB (compressed)
- Contains: All transcript sequences from protein-coding and non-coding genes

#### Gene Annotation GTF (for DESeq2 analysis)
```bash
# Download primary assembly annotation
wget -P reference/ \
  https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.primary_assembly.annotation.gtf.gz

# Decompress for use in R
gunzip reference/gencode.v49.primary_assembly.annotation.gtf.gz
```

**File details:**
- Filename: `gencode.v49.primary_assembly.annotation.gtf`
- Size: ~50 MB (uncompressed)
- Contains: Gene/transcript coordinates, biotypes, gene names

---

### Building Salmon Index

**Prerequisites:** Salmon installed via pixi

**Build command:**
```bash
# Build Salmon index (~10-15 minutes, requires ~2-3GB RAM)
pixi run salmon index \
  -t reference/gencode.v49.transcripts.fa.gz \
  -i reference/salmon_index_v49 \
  --gencode \
  -k 31

# Verify index was created
ls -lh reference/salmon_index_v49/
```

**Index parameters explained:**
- `-t`: Input transcriptome FASTA
- `-i`: Output index directory name
- `--gencode`: Handle GENCODE-specific header format (pipe separators)
- `-k 31`: K-mer length (default, good for reads >75bp)

**Expected output:**
- Directory: `reference/salmon_index_v49/`
- Size: ~2 GB
- Build time: 10-15 minutes on modern CPU

**Note:** Salmon indices are platform-specific and should be built locally rather than downloaded.

---

### Sample Metadata

**File:** `SraRunTable.txt`  
**Source:** SRA Run Selector  

**Download:**
1. Go to: https://www.ncbi.nlm.nih.gov/Traces/study/?acc=PRJNA1076936
2. Click "Metadata" or "Download" → "Metadata"
3. Save as `SraRunTable.txt` in project root

**Key columns used:**
- `Run`: SRR accession (sample identifier)
- `genotype`: `4R` (WT) or `4R_P301S` (mutant)
- `treatment`: `Vehicle` (untreated) or `K18` (tau fibrils)

**This file is required for DESeq2 analysis** to map samples to experimental conditions.

---

### Quick Setup Script

For convenience, `scripts/setup_references.sh` contains a script to download all references

**Usage:**
```bash
./scripts/setup_references.sh
```

---

### Total Storage Requirements

**Summary:**
- GENCODE files: ~105 MB
- Salmon index: ~2 GB
- Raw FASTQ files: ~1.2 TB
- Pipeline work directory: ~600 GB (trimmed files, intermediate results)
- Final results: ~500 MB

**Recommended:** 1.5-2 TB free storage on external drive

---

### Version Information

**Critical for reproducibility:**

| Component | Version | Notes |
|-----------|---------|-------|
| GENCODE | v49 | Released January 2024 |
| Genome build | GRCh38.p14 | - |
| Salmon index k-mer | 31 | Default for reads >75bp |
| SRA data | Original upload | Feb 2024 |

**Why versions matter:** Different GENCODE versions have different gene annotations. Using v49 ensures your gene counts match this analysis.

---

## Usage

### Running the Pipeline

**Basic usage with default paths:**
```bash
nextflow run main.nf
```

**Custom paths:**
```bash
nextflow run main.nf \
  --reads 'data/fastq/*_{1,2}.fastq' \
  --salmon_index reference/salmon_index_v49 \
  --outdir results
```

**For systems with limited RAM (16GB), Salmon runs sequentially** (one sample at a time) via `maxForks 1` to prevent memory thrashing.

### Pipeline Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--reads` | `data/fastq/*_{1,2}.fastq` | Input FASTQ files (paired-end) |
| `--salmon_index` | `reference/salmon_index_v49` | Path to Salmon index |
| `--outdir` | `results` | Output directory for results |

### Example: Full Pipeline Run
```bash
# 1. Ensure reference files are ready
./scripts/setup_references.sh

# 2. Download or link FASTQ data to data/fastq/
./scripts/download_SRRs.sh  # Or copy existing files

# 3. Run pipeline
nextflow run main.nf

# 4. Run DESeq2 analysis
Rscript scripts/deseq2_analysis.R
```

### Expected Runtime

**On system with 16GB RAM (maxForks 1):**
- FastQC: ~5-10 minutes (all samples)
- Trimming: ~30-60 minutes (all samples)
- Salmon quantification: ~5-6 hours (19 samples × 15-20 min each)
- **Total pipeline: ~6-7 hours**

**DESeq2 analysis:** 15-30 minutes

### Output Structure
```
results/
├── fastqc/          # Quality control reports
├── trimmed/         # Trimmed FASTQ files
└── salmon/          # Quantification results
    ├── SRR27985027/
    │   └── quant.sf
    ├── SRR27985028/
    └── ...
```

### Resuming Failed Runs

Nextflow caches completed steps. If pipeline fails, resume with:
```bash
nextflow run main.nf -resume
```

Only failed/incomplete steps will re-run.

## Pipeline Architecture

### Workflow: Nextflow

- Quality Control: FastQC
- Trimming: Trim Galore  
- Quantification: Salmon (alignment-free, optimized for 16GB RAM)
- Differential Expression: DESeq2

### Technical Decisions
1. **Salmon over HISAT2**: Memory constraints (16GB RAM vs 30GB required)
2. **External storage**: 1.2TB FASTQ data on USB drive
3. **maxForks 1 for quantification**: Prevent memory thrashing

## System Requirements

- RAM: 16GB minimum
- Storage: 1.5TB (1.2TB FASTQs + 300GB processing)
- Software: Nextflow, pixi/conda, R 4.x

## Usage

When running the pipeline, be sure to provide a `--work-dir` for storing results (will need ~1TB for this) and point the pipeline at your FASTQ files and salmon index.

```bash
nextflow run main.nf \
  -work-dir /path/to/work \
  --reads '/path/to/*_{1,2}.fastq' \
  --salmon_index /path/to/index \
  --outdir /path/to/results
```

## Results
- **19 samples processed** (4 experimental groups)
- **Comparisons**: P301S vs WT, fibril vs untreated (both genotypes)
- **Outputs**: Count matrices, DESeq2 results (CSVs), visualizations (PDFs)

## Biological Insights
- P301S mutation causes profound transcriptional rewiring
- Tau seeding adds stress response
- Analysis validates study's functional genomics findings

## Project Timeline

- Pipeline development: March 2026
- Data processing: 12-18 hours (19 samples)
- Analysis: 15-30 minutes (DESeq2)

### Directory Structure
```
rnaseq-pipeline/
├── main.nf                          # Nextflow pipeline workflow
├── pixi.toml                        # Pixi package dependencies
├── pixi.lock                        # Locked dependency versions
├── README.md                        # This file
│
├── scripts/                         # Analysis and utility scripts
│   ├── deseq2_analysis.R           # DESeq2 differential expression analysis
│   ├── install_packages.R          # R package installation script
│   ├── most_significant_genes.R    # Helper script for result exploration
│   ├── download_SRRs.sh            # SRA data download automation
│   └── SRR_Acc_List.txt           # List of SRR accessions to download
│
├── results/                         # Analysis outputs (generated by pipeline)
│   ├── plots_pca.pdf               # PCA plot showing sample clustering
│   ├── plots_volcano_mutation.pdf  # Volcano plot for P301S vs WT
│   ├── plots_MA.pdf                # MA plot showing fold change distribution
│   ├── plots_heatmap.pdf           # Heatmap of top variable genes
│   ├── results_P301S_vs_WT.csv    # DE results: mutation effect
│   ├── results_fibril_vs_untreated_WT.csv      # DE results: treatment in WT
│   ├── results_fibril_vs_untreated_P301S.csv   # DE results: treatment in P301S
│   └── SraRunTable.csv             # Sample metadata from SRA
│
├── reference/                       # Reference files (not in git, ~2.1 GB)
│   ├── gencode.v49.transcripts.fa.gz              # GENCODE transcriptome
│   ├── gencode.v49.primary_assembly.annotation.gtf # GENCODE annotation
│   └── salmon_index_v49/           # Salmon index (built locally)
│
├── data/                            # Raw sequencing data (not in git, ~1.2 TB)
│   └── fastq/                      # Downloaded FASTQ files
│       ├── SRR27985027_{1,2}.fastq
│       ├── SRR27985028_{1,2}.fastq
│       └── ... (19 samples × 2 files = 38 files)
│
└── work/                            # Nextflow work directory (not in git, ~600 GB)
    └── [temporary pipeline files]   # Trimmed reads, intermediate outputs
```

**Notes:**
- `reference/`, `data/`, and `work/` directories should be excluded from version control (add to `.gitignore`)
- `results/` contains final analysis outputs (can be committed or excluded based on preference)
- Total storage needed: ~1.8 TB (1.2 TB raw data + 600 GB work files + 2 GB references)
- External storage recommended for `data/` and `work/` directories

## References
- [Study Being Analyzed](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1076936)
- Pipeline inspired by: nf-core/rnaseq
