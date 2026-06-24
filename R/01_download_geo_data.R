# ============================================================
# Download GEO expression data using GEOquery
# ============================================================

suppressPackageStartupMessages({
  library(GEOquery)
  library(tidyverse)
})

source("R/utils_geo_tcga.R")

cfg <- read_config("configs/project_config.yaml")
gse_ids <- cfg$geo$gse_ids
download_dir <- cfg$geo$download_dir
create_dir(download_dir)

for (gse_id in gse_ids) {
  message("Downloading GEO dataset: ", gse_id)

  outdir <- file.path(download_dir, gse_id)
  create_dir(outdir)

  gset <- getGEO(gse_id, GSEMatrix = TRUE, getGPL = TRUE, destdir = outdir)

  saveRDS(gset, file.path(outdir, paste0(gse_id, "_GEOquery_object.rds")))

  for (i in seq_along(gset)) {
    expr <- exprs(gset[[i]])
    pheno <- pData(gset[[i]])
    feature <- fData(gset[[i]])

    write.csv(expr, file.path(outdir, paste0(gse_id, "_series_", i, "_expression_raw.csv")))
    write.csv(pheno, file.path(outdir, paste0(gse_id, "_series_", i, "_phenotype.csv")), row.names = FALSE)
    write.csv(feature, file.path(outdir, paste0(gse_id, "_series_", i, "_platform_annotation.csv")), row.names = FALSE)
  }
}

message("GEO download finished.")
