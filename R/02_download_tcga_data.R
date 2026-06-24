# ============================================================
# Download TCGA data using TCGAbiolinks
# ============================================================

suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(tidyverse)
})

source("R/utils_geo_tcga.R")

cfg <- read_config("configs/project_config.yaml")
project <- cfg$tcga$project
download_dir <- cfg$tcga$download_dir
create_dir(download_dir)

# ---------------------------
# RNA-seq expression
# ---------------------------

message("Querying TCGA RNA-seq expression: ", project)

query_exp <- GDCquery(
  project = project,
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = cfg$tcga$expression_workflow_type
)

GDCdownload(query_exp, directory = download_dir)
exp_se <- GDCprepare(query_exp, directory = download_dir)

saveRDS(exp_se, file.path(download_dir, paste0(project, "_RNAseq_SummarizedExperiment.rds")))

expr <- assay(exp_se)
gene_info <- as.data.frame(rowData(exp_se))
sample_info <- as.data.frame(colData(exp_se))

write.csv(expr, file.path(download_dir, paste0(project, "_RNAseq_counts.csv")))
write.csv(gene_info, file.path(download_dir, paste0(project, "_RNAseq_gene_info.csv")), row.names = FALSE)
write.csv(sample_info, file.path(download_dir, paste0(project, "_RNAseq_sample_info.csv")), row.names = FALSE)

# ---------------------------
# Clinical data
# ---------------------------

message("Downloading TCGA clinical data: ", project)
clinical <- GDCquery_clinic(project = project, type = cfg$tcga$clinical_type)
write.csv(clinical, file.path(download_dir, paste0(project, "_clinical.csv")), row.names = FALSE)

# ---------------------------
# Mutation data
# ---------------------------

message("Downloading TCGA mutation data if available.")
maf <- tryCatch({
  GDCquery_Maf(tumor = gsub("TCGA-", "", project), pipelines = "mutect2")
}, error = function(e) NULL)

if (!is.null(maf)) {
  write.csv(maf, file.path(download_dir, paste0(project, "_mutation_maf.csv")), row.names = FALSE)
}

message("TCGA download finished.")
