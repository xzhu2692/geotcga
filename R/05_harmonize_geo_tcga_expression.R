# ============================================================
# Harmonize GEO and TCGA expression matrices
# Includes optional ComBat batch correction
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(sva)
  library(limma)
})

source("R/utils_geo_tcga.R")

cfg <- read_config("configs/project_config.yaml")
project <- cfg$tcga$project

geo_dir <- "results/GEO_preprocessed"
tcga_dir <- "results/TCGA_preprocessed"
outdir <- "results/integration"
create_dir(outdir)

# Load GEO processed expression files.
geo_expr_files <- list.files(geo_dir, pattern = "_processed_expression.csv$", full.names = TRUE)
geo_meta_files <- list.files(geo_dir, pattern = "_sample_metadata_template.csv$", full.names = TRUE)

expr_list <- list()
meta_list <- list()

for (f in geo_expr_files) {
  x <- read.csv(f, check.names = FALSE)
  gene_col <- if ("gene_symbol" %in% colnames(x)) "gene_symbol" else colnames(x)[1]
  colnames(x)[colnames(x) == gene_col] <- "gene_symbol"
  expr_list[[basename(f)]] <- x
}

for (f in geo_meta_files) {
  m <- read.csv(f, check.names = FALSE)
  meta_list[[basename(f)]] <- m
}

# Load TCGA VST expression.
tcga_expr_file <- file.path(tcga_dir, paste0(project, "_vst_expression.csv"))
tcga_meta_file <- file.path(tcga_dir, paste0(project, "_sample_metadata.csv"))

if (file.exists(tcga_expr_file)) {
  tcga_expr <- read.csv(tcga_expr_file, check.names = FALSE)
  colnames(tcga_expr)[1] <- "gene_symbol"
  expr_list[["TCGA"]] <- tcga_expr

  tcga_meta <- read.csv(tcga_meta_file, check.names = FALSE)
  meta_list[["TCGA"]] <- tcga_meta
}

if (length(expr_list) < 2) {
  warning("Only one cohort was found. Harmonization will still export the available matrix.")
}

# Keep common genes.
common_genes <- Reduce(intersect, lapply(expr_list, function(x) x$gene_symbol))
expr_list <- lapply(expr_list, function(x) x %>% filter(gene_symbol %in% common_genes) %>% arrange(gene_symbol))

combined <- expr_list[[1]][, "gene_symbol", drop = FALSE]
for (nm in names(expr_list)) {
  x <- expr_list[[nm]]
  sample_cols <- setdiff(colnames(x), "gene_symbol")
  colnames(x)[match(sample_cols, colnames(x))] <- paste(nm, sample_cols, sep = "__")
  combined <- bind_cols(combined, x[, paste(nm, sample_cols, sep = "__"), drop = FALSE])
}

# Metadata.
meta_combined <- bind_rows(meta_list, .id = "source_file")
if ("sample_id" %in% colnames(meta_combined)) {
  # Add prefixed sample IDs to match combined expression columns where possible.
  meta_combined$sample_id_original <- meta_combined$sample_id
}

write.csv(combined, file.path(outdir, "geo_tcga_merged_common_gene_expression.csv"), row.names = FALSE)
write.csv(meta_combined, file.path(outdir, "geo_tcga_sample_metadata_raw.csv"), row.names = FALSE)

# ComBat batch correction.
mat <- combined %>% column_to_rownames("gene_symbol") %>% as.matrix()
batch <- sapply(strsplit(colnames(mat), "__"), `[`, 1)
group <- rep(NA, length(batch))

combat_mat <- tryCatch({
  ComBat(dat = mat, batch = batch, par.prior = TRUE, prior.plots = FALSE)
}, error = function(e) {
  message("ComBat failed; exporting uncorrected matrix. Error: ", e$message)
  mat
})

combat_out <- data.frame(gene_symbol = rownames(combat_mat), combat_mat, check.names = FALSE)
write.csv(combat_out, file.path(outdir, "geo_tcga_batch_corrected_expression.csv"), row.names = FALSE)

# Create simple metadata matching expression columns.
sample_metadata <- data.frame(
  sample_id = colnames(mat),
  cohort = batch,
  group = ifelse(grepl("TCGA", colnames(mat)) & tcga_barcode_sample_type(sub("^TCGA__", "", colnames(mat))) == "Tumor", "Tumor",
                 ifelse(grepl("TCGA", colnames(mat)) & tcga_barcode_sample_type(sub("^TCGA__", "", colnames(mat))) == "Normal", "Normal", NA)),
  stringsAsFactors = FALSE
)

write.csv(sample_metadata, file.path(outdir, "geo_tcga_sample_metadata.csv"), row.names = FALSE)

message("GEO and TCGA harmonization finished. Please manually check group labels for GEO samples.")
