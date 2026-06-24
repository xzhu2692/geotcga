# ============================================================
# Install R packages for GEO and TCGA joint analysis
# ============================================================

options(repos = c(CRAN = "https://cloud.r-project.org"))

cran_packages <- c(
  "tidyverse",
  "data.table",
  "ggplot2",
  "pheatmap",
  "corrplot",
  "RColorBrewer",
  "viridis",
  "patchwork",
  "ggpubr",
  "survival",
  "survminer",
  "timeROC",
  "glmnet",
  "randomForest",
  "pROC",
  "caret",
  "yaml",
  "WGCNA"
)

bioc_packages <- c(
  "GEOquery",
  "TCGAbiolinks",
  "SummarizedExperiment",
  "DESeq2",
  "edgeR",
  "limma",
  "sva",
  "clusterProfiler",
  "org.Hs.eg.db",
  "AnnotationDbi",
  "biomaRt",
  "GSVA",
  "GSEABase",
  "maftools",
  "ComplexHeatmap",
  "EnhancedVolcano"
)

install_if_missing <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

for (pkg in cran_packages) {
  install_if_missing(pkg)
}

for (pkg in bioc_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

message("Package installation finished.")
