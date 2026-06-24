# ============================================================
# Preprocess TCGA expression and clinical data
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
})

source("R/utils_geo_tcga.R")

cfg <- read_config("configs/project_config.yaml")
project <- cfg$tcga$project
tcga_dir <- cfg$tcga$download_dir
outdir <- "results/TCGA_preprocessed"
create_dir(outdir)

count_file <- file.path(tcga_dir, paste0(project, "_RNAseq_counts.csv"))
gene_info_file <- file.path(tcga_dir, paste0(project, "_RNAseq_gene_info.csv"))
sample_info_file <- file.path(tcga_dir, paste0(project, "_RNAseq_sample_info.csv"))
clinical_file <- file.path(tcga_dir, paste0(project, "_clinical.csv"))

counts <- read.csv(count_file, row.names = 1, check.names = FALSE)
gene_info <- if (file.exists(gene_info_file)) read.csv(gene_info_file, check.names = FALSE) else data.frame()
sample_info <- if (file.exists(sample_info_file)) read.csv(sample_info_file, check.names = FALSE) else data.frame()

# Convert Ensembl IDs and prepare gene symbols if available.
gene_id <- rownames(counts)
gene_symbol <- gene_id

if ("gene_name" %in% colnames(gene_info)) {
  gene_symbol <- gene_info$gene_name
} else if ("external_gene_name" %in% colnames(gene_info)) {
  gene_symbol <- gene_info$external_gene_name
} else {
  gene_symbol <- ensembl_to_symbol_simple(gene_id)
}

expr <- data.frame(gene_symbol = gene_symbol, counts, check.names = FALSE)
expr <- collapse_duplicate_genes(expr, gene_col = "gene_symbol", method = "mean")

# Create normalized expression using DESeq2 variance stabilizing transformation.
count_mat <- expr %>% column_to_rownames("gene_symbol") %>% as.matrix()
count_mat <- round(count_mat)

sample_ids <- colnames(count_mat)
group <- tcga_barcode_sample_type(sample_ids)
metadata <- data.frame(
  sample_id = sample_ids,
  short_barcode = substr(sample_ids, 1, 12),
  group = group,
  cohort = project,
  stringsAsFactors = FALSE
)

dds <- DESeqDataSetFromMatrix(
  countData = count_mat,
  colData = metadata,
  design = ~ group
)
dds <- dds[rowSums(counts(dds)) > 10, ]

vsd <- vst(dds, blind = TRUE)
vst_mat <- assay(vsd)

expr_vst <- data.frame(gene_symbol = rownames(vst_mat), vst_mat, check.names = FALSE)
write.csv(expr, file.path(outdir, paste0(project, "_counts_gene_symbol.csv")), row.names = FALSE)
write.csv(expr_vst, file.path(outdir, paste0(project, "_vst_expression.csv")), row.names = FALSE)
write.csv(metadata, file.path(outdir, paste0(project, "_sample_metadata.csv")), row.names = FALSE)

# Clinical processing.
if (file.exists(clinical_file)) {
  clinical <- read.csv(clinical_file, check.names = FALSE)

  # Build simple OS endpoints if common columns exist.
  if (all(c("days_to_death", "days_to_last_follow_up", "vital_status") %in% colnames(clinical))) {
    clinical$OS_time <- ifelse(
      is.na(clinical$days_to_death),
      clinical$days_to_last_follow_up,
      clinical$days_to_death
    )
    clinical$OS_event <- ifelse(tolower(clinical$vital_status) == "dead", 1, 0)
  }

  write.csv(clinical, file.path(outdir, paste0(project, "_clinical_processed.csv")), row.names = FALSE)
}

message("TCGA preprocessing finished.")
