# deseq2_analysis.R
# RNA-seq differential expression analysis using Salmon + DESeq2

# Load libraries
library(tximport)
library(DESeq2)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)

# ============================================================
# 1. CREATE TRANSCRIPT-TO-GENE MAPPING
# ============================================================

# Read GENCODE GTF to create tx2gene mapping
library(rtracklayer)
gtf <- rtracklayer::import("/home/ap/Grams/Python/Bioinformatics/Reference/gencode.v49.annotation.gtf")
tx2gene <- unique(data.frame(
  TXNAME = gtf$transcript_id,
  GENEID = gtf$gene_id,
  stringsAsFactors = FALSE
))

# Remove version numbers from transcript IDs to match Salmon output
tx2gene$TXNAME <- sub("\\..*", "", tx2gene$TXNAME)

# Remove rows with NA
tx2gene <- tx2gene[!is.na(tx2gene$TXNAME) & !is.na(tx2gene$GENEID), ]

# ============================================================
# 2. IMPORT SALMON QUANTIFICATIONS
# ============================================================

# Get sample directories
salmon_dir <- "/home/ap/usb/nextflow/results/salmon"
samples <- list.files(salmon_dir)
files <- file.path(salmon_dir, samples, "quant.sf")
names(files) <- samples

# Import with tximport
txi <- tximport(files, type = "salmon", tx2gene = tx2gene, 
                countsFromAbundance = "lengthScaledTPM",
                ignoreTxVersion = TRUE)

# ============================================================
# 3. CREATE SAMPLE METADATA
# ============================================================

# Map each SRR to its experimental condition
# Based on PRJNA1076936: WT vs P301S × untreated vs fibril-treated

# Read metadata from SRA
metadata <- read.csv("SraRunTable.csv", sep = ",", stringsAsFactors = FALSE)

# Create sample info dataframe
sample_info <- data.frame(
  sample = metadata$Run,
  genotype = ifelse(metadata$genotype == "4R_P301S", "P301S", "WT"),
  treatment = ifelse(metadata$treatment == "K18", "fibril", "untreated"),
  row.names = metadata$Run,
  stringsAsFactors = FALSE
)

# Create combined condition
sample_info$condition <- paste(sample_info$genotype, sample_info$treatment, sep = "_")

# Check the groups
table(sample_info$condition)
# Should show:
# P301S_fibril: 4 samples
# P301S_untreated: 5 samples
# WT_fibril: 5 samples  
# WT_untreated: 5 samples


# ============================================================
# 4. RUN DESEQ2
# ============================================================

# Create DESeq2 dataset
dds <- DESeqDataSetFromTximport(txi, colData = sample_info, 
                                 design = ~ condition)

# Filter low count genes
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep,]

# Run DESeq2
dds <- DESeq(dds)

# ============================================================
# 5. EXTRACT RESULTS FOR KEY COMPARISONS
# ============================================================

# Comparison 1: P301S vs WT (mutation effect, untreated)
res_mutation <- results(dds, contrast = c("condition", "P301S_untreated", "WT_untreated"))
res_mutation <- res_mutation[order(res_mutation$padj),]
write.csv(as.data.frame(res_mutation), "results_P301S_vs_WT.csv")

# Comparison 2: Fibril vs untreated (treatment effect in WT)
res_treatment_WT <- results(dds, contrast = c("condition", "WT_fibril", "WT_untreated"))
write.csv(as.data.frame(res_treatment_WT), "results_fibril_vs_untreated_WT.csv")

# Comparison 3: Fibril vs untreated (treatment effect in P301S)
res_treatment_P301S <- results(dds, contrast = c("condition", "P301S_fibril", "P301S_untreated"))
write.csv(as.data.frame(res_treatment_P301S), "results_fibril_vs_untreated_P301S.csv")

# ============================================================
# 6. GENERATE PLOTS
# ============================================================

# PCA plot
vsd <- vst(dds, blind = FALSE)
pdf("plots_pca.pdf", width = 8, height = 6)
plotPCA(vsd, intgroup = c("genotype", "treatment"))
dev.off()

# Volcano plot - P301S vs WT
pdf("plots_volcano_mutation.pdf", width = 8, height = 6)
with(res_mutation, plot(log2FoldChange, -log10(pvalue), 
                        pch = 20, main = "P301S vs WT", xlim = c(-3, 3)))
with(subset(res_mutation, padj < 0.05), 
     points(log2FoldChange, -log10(pvalue), pch = 20, col = "red"))
abline(h = -log10(0.05), col = "blue", lty = 2)
dev.off()

# MA plot
pdf("plots_MA.pdf", width = 8, height = 6)
plotMA(res_mutation, main = "P301S vs WT")
dev.off()

# Heatmap of top 50 variable genes
library(genefilter)
topVarGenes <- head(order(rowVars(assay(vsd)), decreasing = TRUE), 50)
mat <- assay(vsd)[topVarGenes, ]
mat <- mat - rowMeans(mat)
df <- as.data.frame(colData(dds)[, c("genotype", "treatment")])
pdf("plots_heatmap.pdf", width = 10, height = 12)
pheatmap(mat, annotation_col = df, clustering_distance_rows = "correlation")
dev.off()

# ============================================================
# 7. SUMMARY STATISTICS
# ============================================================

summary(res_mutation)
sum(res_mutation$padj < 0.05, na.rm = TRUE)  # Number of significant genes

print("Analysis complete! Check output files:")
print("- results_*.csv: Differential expression results")
print("- plots_*.pdf: Visualizations")
