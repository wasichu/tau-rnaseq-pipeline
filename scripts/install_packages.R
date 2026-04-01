# install_packages.R
# Install required packages for RNA-seq analysis

# Install BiocManager if not already installed
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

# List of packages to install
packages <- c(
  "tximport",
  "DESeq2", 
  "rtracklayer",
  "genefilter"
)

cran_packages <- c(
  "ggplot2",
  "pheatmap",
  "RColorBrewer"
)

# Install Bioconductor packages
for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cat("Installing", pkg, "...\n")
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  } else {
    cat(pkg, "already installed\n")
  }
}

# Install CRAN packages
for (pkg in cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cat("Installing", pkg, "...\n")
    install.packages(pkg, repos = "https://cloud.r-project.org")
  } else {
    cat(pkg, "already installed\n")
  }
}

cat("\nAll packages installed successfully!\n")
