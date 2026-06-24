# ============================================================
# Preprocess GEO expression data
# Supports common microarray GEOquery outputs
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(limma)
})

source("R/utils_geo_tcga.R")

cfg <- read_config("configs/project_config.yaml")
gse_ids <- cfg$geo$gse_ids
download_dir <- cfg$geo$download_dir
outdir <- "results/GEO_preprocessed"
create_dir(outdir)

for (gse_id in gse_ids) {
  gse_dir <- file.path(download_dir, gse_id)
  expr_files <- list.files(gse_dir, pattern = "_expression_raw.csv$", full.names = TRUE)

  for (expr_file in expr_files) {
    message("Preprocessing GEO expression: ", expr_file)

    expr <- read.csv(expr_file, row.names = 1, check.names = FALSE)
    expr <- as.matrix(expr)

    # Log2 transform if values look unlogged.
    qx <- quantile(expr, c(0, 0.25, 0.5, 0.75, 0.99, 1), na.rm = TRUE)
    if (qx[5] > 100) {
      expr <- log2(expr + 1)
    }

    # Quantile normalization for microarray-like data.
    expr_norm <- normalizeBetweenArrays(expr, method = "quantile")

    # Platform annotation.
    ann_file <- sub("_expression_raw.csv$", "_platform_annotation.csv", expr_file)
    if (file.exists(ann_file)) {
      ann <- read.csv(ann_file, check.names = FALSE)
      ann$probe_id <- rownames(expr_norm)

      # Try common gene symbol columns.
      possible_cols <- c("Gene Symbol", "GENE_SYMBOL", "Symbol", "gene_assignment", "Gene.symbol", "gene_symbol")
      symbol_col <- possible_cols[possible_cols %in% colnames(ann)][1]

      if (!is.na(symbol_col)) {
        gene_symbol <- ann[[symbol_col]]
        gene_symbol <- gsub(" ///.*$", "", gene_symbol)
        gene_symbol <- gsub(";.*$", "", gene_symbol)
        out <- data.frame(gene_symbol = gene_symbol, expr_norm, check.names = FALSE)
        out <- collapse_duplicate_genes(out, gene_col = "gene_symbol", method = cfg$geo$collapse_probe_method)
      } else {
        out <- data.frame(probe_id = rownames(expr_norm), expr_norm, check.names = FALSE)
      }
    } else {
      out <- data.frame(probe_id = rownames(expr_norm), expr_norm, check.names = FALSE)
    }

    sample_metadata <- data.frame(
      sample_id = colnames(expr_norm),
      cohort = gse_id,
      group = NA,
      stringsAsFactors = FALSE
    )

    prefix <- tools::file_path_sans_ext(basename(expr_file))
    write.csv(out, file.path(outdir, paste0(prefix, "_processed_expression.csv")), row.names = FALSE)
    write.csv(sample_metadata, file.path(outdir, paste0(prefix, "_sample_metadata_template.csv")), row.names = FALSE)
  }
}

message("GEO preprocessing finished. Please edit group labels in sample metadata templates.")
