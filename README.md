# RNA-seq Analysis Pipeline: iPSC Tau Pathology Model

Hands-on bioinformatics project applying RNA-seq analysis techniques to real published data, demonstrating end-to-end pipeline development from data acquisition through statistical analysis.

## Project Overview

Differential expression analysis of [PRJNA1076936](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1076936) investigating P301S tau mutation and fibril seeding effects in human iPSC-derived neurons.

The pipeline follows guidance from [an NIH article](https://pmc.ncbi.nlm.nih.gov/articles/PMC12067304/) on basic RNA sequencing data processing.

## Key Findings

- 1,946 genes differentially expressed between P301S and WT
- P301S mutation drives 44% of transcriptional variance
- Tau fibril seeding contributes additional 10% variance
- UFMylation pathway genes show stable expression (functional requirement without transcriptional change)

## Pipeline Architecture

**Workflow:** Nextflow  
**Tools:**
- Quality Control: FastQC
- Trimming: Trim Galore  
- Quantification: Salmon (alignment-free)
- Differential Expression: DESeq2

**Key Technical Decisions:**
1. **Salmon over HISAT2** - Memory constraints (16GB RAM vs 30GB required for HISAT2)
2. **External storage** - 1.2TB FASTQ data requires external drive
3. **Sequential processing** - maxForks 1 prevents memory thrashing on 16GB systems

**System Requirements:**
- RAM: 16GB minimum
- Storage: 1.5TB (1.2TB FASTQs + 300GB processing)
- OS: Linux (tested on Arch Linux)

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

### 5. Verify Installation
```bash
# Check bioinformatics tools
pixi run salmon --version
pixi run fastqc --version
pixi run trim_galore --version
pixi run nextflow -version

# Check R packages
Rscript -e "packageVersion('DESeq2')"
Rscript -e "packageVersion('tximport')"
```

---

## Data Sources & Reference Files

Files needed for the pipeline (FASTQ samples, reference genome, Salmon index) are not in the repository and must be obtained before running.

### Quick Setup

Use the provided script to download and build all reference files:
```bash
./scripts/setup_references.sh
```

This script:
1. Downloads GENCODE v49 transcriptome (~52 MB)
2. Downloads GENCODE v49 annotation (~50 MB)
3. Decompresses GTF file
4. Builds Salmon index (~10-15 minutes)

---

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

**Download:**
```bash
# Using the provided script
./scripts/download_SRRs.sh

# Expected download time: 4-8 hours (bandwidth dependent)
# Expected size: ~1.2 TB (19 samples × 20-40 GB each)
```

**Manual download (if preferred):**
```bash
# Install sra-tools via pixi
pixi add sra-tools

# Download all samples
cat scripts/SRR_Acc_List.txt | xargs -n 1 -P 2 fasterq-dump --progress --outdir data/fastq/
```

---

### Reference Genome & Annotations

**Source:** [GENCODE Human Release 49](https://www.gencodegenes.org/human/release_49.html)  
**Genome build:** GRCh38.p14  
**Release date:** January 2024

**Files needed:**
1. **Transcriptome FASTA** (for Salmon)
   - `gencode.v49.transcripts.fa.gz` (~52 MB)
   - https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.transcripts.fa.gz

2. **Gene Annotation GTF** (for DESeq2)
   - `gencode.v49.primary_assembly.annotation.gtf` (~50 MB uncompressed)
   - https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.primary_assembly.annotation.gtf.gz

**Salmon Index:**
```bash
# Build locally (~10-15 minutes)
pixi run salmon index \
  -t reference/gencode.v49.transcripts.fa.gz \
  -i reference/salmon_index_v49 \
  --gencode \
  -k 31
```

**Parameters:**
- `--gencode`: Handle GENCODE-specific header format
- `-k 31`: K-mer length (default for reads >75bp)

**Output:** `reference/salmon_index_v49/` directory (~2 GB)

**Note:** Salmon indices are platform-specific and should be built locally.

---

### Sample Metadata

**File:** `SraRunTable.txt` (required for DESeq2)  
**Source:** SRA Run Selector  

**Download:**
1. Go to https://www.ncbi.nlm.nih.gov/Traces/study/?acc=PRJNA1076936
2. Click "Metadata" → Download
3. Save as `SraRunTable.txt` in project root

**Key columns:**
- `Run`: SRR accession
- `genotype`: `4R` (WT) or `4R_P301S` (mutant)
- `treatment`: `Vehicle` (untreated) or `K18` (tau fibrils)

---

### Storage Requirements

| Component | Size |
|-----------|------|
| GENCODE files | ~105 MB |
| Salmon index | ~2 GB |
| Raw FASTQ files | ~1.2 TB |
| Pipeline work directory | ~600 GB |
| Final results | ~500 MB |
| **Total** | **~1.8 TB** |

**Recommended:** External drive with 1.5-2 TB free space

---

### Version Information

| Component | Version | Notes |
|-----------|---------|-------|
| GENCODE | v49 | Released January 2024 |
| Genome build | GRCh38.p14 | - |
| Salmon index k-mer | 31 | Default for reads >75bp |
| SRA data | Original upload | Feb 2024 |

**Why versions matter:** Different GENCODE versions have different gene annotations. Using v49 ensures reproducibility.

---

## Usage

### Complete Pipeline Run
```bash
# 1. Download and build references
./scripts/setup_references.sh

# 2. Download sequencing data
./scripts/download_SRRs.sh

# 3. Run Nextflow pipeline
nextflow run main.nf

# 4. Run differential expression analysis
Rscript scripts/deseq2_analysis.R
```

### Pipeline Execution

**Basic usage (with default paths):**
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

**For external storage:**
```bash
nextflow run main.nf \
  -work-dir /path/to/external/work \
  --reads '/path/to/fastq/*_{1,2}.fastq' \
  --salmon_index /path/to/salmon_index_v49 \
  --outdir /path/to/results
```

### Pipeline Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--reads` | `data/fastq/*_{1,2}.fastq` | Input FASTQ files (paired-end) |
| `--salmon_index` | `reference/salmon_index_v49` | Path to Salmon index |
| `--outdir` | `results` | Output directory |

### Expected Runtime

**On 16GB RAM system:**
- FastQC: ~5-10 minutes
- Trimming: ~30-60 minutes
- Salmon quantification: ~5-6 hours (19 samples × 15-20 min each, sequential)
- **Total pipeline: ~6-7 hours**

**DESeq2 analysis:** ~15-30 minutes

### Resuming Failed Runs

Nextflow caches completed steps:
```bash
nextflow run main.nf -resume
```

Only failed or incomplete steps will re-run.

---

## Results

### Analysis Outputs

The pipeline generates:
- **Count matrices** - Gene-level expression quantification
- **Differential expression results** - 3 CSV files (P301S vs WT, treatment effects)
- **Visualizations** - 4 PDFs (PCA, volcano, MA, heatmap)

### Output Structure
```
results/
├── fastqc/          # Quality control reports (HTML/ZIP)
├── trimmed/         # Adapter-trimmed FASTQ files
├── salmon/          # Quantification results
│   ├── SRR27985027/quant.sf
│   ├── SRR27985028/quant.sf
│   └── ...
├── plots_pca.pdf                              # Sample clustering
├── plots_volcano_mutation.pdf                 # P301S vs WT changes
├── plots_MA.pdf                               # Expression vs fold change
├── plots_heatmap.pdf                          # Top variable genes
├── results_P301S_vs_WT.csv                   # Mutation effect (1,946 DEGs)
├── results_fibril_vs_untreated_WT.csv        # Treatment in WT
└── results_fibril_vs_untreated_P301S.csv     # Treatment in mutant
```

### Biological Insights

- **P301S mutation** causes profound transcriptional rewiring (44% variance)
- **Tau seeding** adds stress response (10% variance)
- **UFMylation pathway** genes remain stable (functional requirement, not transcriptional)
- Analysis validates study's findings on tau propagation mechanisms

---

## Directory Structure
```
rnaseq-pipeline/
├── main.nf                          # Nextflow pipeline workflow
├── pixi.toml                        # Pixi dependencies
├── pixi.lock                        # Locked dependency versions
├── README.md                        # Documentation
│
├── scripts/                         # Analysis and utility scripts
│   ├── deseq2_analysis.R           # DESeq2 differential expression
│   ├── install_packages.R          # R package installation
│   ├── most_significant_genes.R    # Result exploration helper
│   ├── setup_references.sh         # Download GENCODE references
│   ├── download_SRRs.sh            # Download SRA data
│   └── SRR_Acc_List.txt           # SRR accessions
│
├── results/                         # Analysis outputs (generated)
│   ├── plots_*.pdf                 # Visualizations
│   ├── results_*.csv              # DE results
│   └── SraRunTable.csv            # Sample metadata
│
├── reference/                       # Reference files (not in git, ~2.1 GB)
│   ├── gencode.v49.transcripts.fa.gz
│   ├── gencode.v49.primary_assembly.annotation.gtf
│   └── salmon_index_v49/
│
├── data/fastq/                      # Raw data (not in git, ~1.2 TB)
│   ├── SRR27985027_{1,2}.fastq
│   └── ...
│
└── work/                            # Nextflow work dir (not in git, ~600 GB)
```

**Notes:**
- `reference/`, `data/`, and `work/` excluded from version control (see `.gitignore`)
- External storage recommended for large directories
- Total storage: ~1.8 TB

---

## Software Versions

| Software | Version | Purpose |
|----------|---------|---------|
| Nextflow | 23.10.0+ | Workflow orchestration |
| FastQC | 0.12.1 | Quality control |
| Trim Galore | 0.6.10+ | Adapter trimming |
| Salmon | 1.10.0+ | Quantification |
| R | 4.3.2+ | Statistical analysis |
| DESeq2 | 1.42.0 | Differential expression |
| tximport | 1.30.0 | Salmon import |
| rtracklayer | 1.62.0 | GTF parsing |

---

## References

- **Study:** [PRJNA1076936](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1076936) - Human iPSC tauopathy model
- **Pipeline design:** nf-core/rnaseq principles
- **Processing guide:** [NIH RNA-seq tutorial](https://pmc.ncbi.nlm.nih.gov/articles/PMC12067304/)

---

## Timeline

- **Pipeline development:** March 2026
- **Data processing:** ~6-7 hours (19 samples)
- **Analysis:** ~30 minutes (DESeq2)
- **Total project:** 4 weeks (including learning, troubleshooting, documentation)
