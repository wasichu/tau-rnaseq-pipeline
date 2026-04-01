# Load results
results <- read.csv("results_P301S_vs_WT.csv", row.names = 1)

# Look at top upregulated genes in P301S mutation
head(results[order(-results$log2FoldChange), ], 20)

# Look at top downregulated genes
head(results[order(results$log2FoldChange), ], 20)

# Get only significant genes (padj < 0.05)
sig_genes <- results[!is.na(results$padj) & results$padj < 0.05, ]
nrow(sig_genes)  # How many?

# Most significant genes
head(results[order(results$padj), ], 20)
