# ============================================================
# TCGA mutation, CNV, methylation, and expression integration template
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(maftools)
})

source("R/utils_geo_tcga.R")

cfg <- read_config("configs/project_config.yaml")
project <- cfg$tcga$project
tcga_dir <- cfg$tcga$download_dir
outdir <- "results/tcga_multiomics"
create_dir(outdir)

# ---------------------------
# Mutation summary
# ---------------------------

maf_file <- file.path(tcga_dir, paste0(project, "_mutation_maf.csv"))
if (file.exists(maf_file)) {
  maf_df <- read.csv(maf_file, check.names = FALSE)
  write.csv(maf_df, file.path(outdir, "tcga_mutation_maf_table.csv"), row.names = FALSE)

  if (all(c("Hugo_Symbol", "Tumor_Sample_Barcode") %in% colnames(maf_df))) {
    mut_burden <- maf_df %>%
      group_by(Tumor_Sample_Barcode) %>%
      summarise(n_mutations = n(), .groups = "drop")
    write.csv(mut_burden, file.path(outdir, "tcga_mutation_burden.csv"), row.names = FALSE)

    top_mut_genes <- maf_df %>%
      count(Hugo_Symbol, sort = TRUE) %>%
      head(50)
    write.csv(top_mut_genes, file.path(outdir, "top_mutated_genes.csv"), row.names = FALSE)
  }
}

# ---------------------------
# Expression + mutation burden integration
# ---------------------------

expr_file <- file.path("results/TCGA_preprocessed", paste0(project, "_vst_expression.csv"))
if (file.exists(expr_file) && file.exists(file.path(outdir, "tcga_mutation_burden.csv"))) {
  expr <- read.csv(expr_file, check.names = FALSE)
  mut_burden <- read.csv(file.path(outdir, "tcga_mutation_burden.csv"), check.names = FALSE)

  sample_ids <- colnames(expr)[-1]
  patient_ids <- substr(sample_ids, 1, 12)

  burden_vec <- mut_burden$n_mutations[match(patient_ids, substr(mut_burden$Tumor_Sample_Barcode, 1, 12))]

  burden_df <- data.frame(
    sample_id = sample_ids,
    patient_id = patient_ids,
    mutation_burden = burden_vec
  )

  write.csv(burden_df, file.path(outdir, "expression_sample_mutation_burden.csv"), row.names = FALSE)
}

message("TCGA multiomics integration template finished.")
