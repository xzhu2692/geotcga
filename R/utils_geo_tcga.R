# ============================================================
# Utility functions for GEO and TCGA joint analysis
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(ggplot2)
})

create_dir <- function(path) {
  # Create directory if it does not exist.
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
}

save_plot <- function(p, filename, width = 7, height = 5, dpi = 300) {
  # Save ggplot object.
  ggsave(filename = filename, plot = p, width = width, height = height, dpi = dpi)
}

read_config <- function(path = "configs/project_config.yaml") {
  # Read YAML configuration.
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("Please install yaml package.")
  }
  yaml::read_yaml(path)
}

standardize_expression_matrix <- function(expr) {
  # Ensure genes are rows and samples are columns.
  expr <- as.data.frame(expr, check.names = FALSE)
  expr[, -1] <- lapply(expr[, -1, drop = FALSE], as.numeric)
  return(expr)
}

collapse_duplicate_genes <- function(expr, gene_col = "gene_symbol", method = "max_mean") {
  # Collapse duplicated gene symbols.
  sample_cols <- setdiff(colnames(expr), gene_col)
  expr <- expr %>% filter(!is.na(.data[[gene_col]]), .data[[gene_col]] != "")

  if (method == "max_mean") {
    expr$mean_expression <- rowMeans(expr[, sample_cols, drop = FALSE], na.rm = TRUE)
    expr <- expr %>%
      arrange(desc(mean_expression)) %>%
      group_by(.data[[gene_col]]) %>%
      slice(1) %>%
      ungroup() %>%
      select(-mean_expression)
  } else {
    expr <- expr %>%
      group_by(.data[[gene_col]]) %>%
      summarise(across(all_of(sample_cols), mean, na.rm = TRUE), .groups = "drop")
  }

  return(expr)
}

tcga_barcode_sample_type <- function(barcodes) {
  # Extract TCGA sample type code from barcode.
  code <- substr(barcodes, 14, 15)
  ifelse(code %in% c("01", "02", "03", "05"), "Tumor",
         ifelse(code %in% c("10", "11"), "Normal", "Other"))
}

ensembl_to_symbol_simple <- function(ids) {
  # Remove Ensembl version numbers.
  gsub("\\..*$", "", ids)
}

make_group_metadata <- function(sample_ids, cohort, group) {
  # Create simple metadata table.
  data.frame(
    sample_id = sample_ids,
    cohort = cohort,
    group = group,
    stringsAsFactors = FALSE
  )
}
