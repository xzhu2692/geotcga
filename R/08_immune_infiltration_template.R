# ============================================================
# Immune infiltration estimation template
# Uses ssGSEA-style scoring if immune marker GMT file is available
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(GSVA)
  library(GSEABase)
  library(pheatmap)
})

source("R/utils_geo_tcga.R")

cfg <- read_config("configs/project_config.yaml")
outdir <- "results/immune_infiltration"
create_dir(outdir)

expr_file <- "results/integration/geo_tcga_batch_corrected_expression.csv"
gmt_file <- cfg$immune$ssGSEA_gene_sets

expr <- read.csv(expr_file, check.names = FALSE)
mat <- expr %>% column_to_rownames("gene_symbol") %>% as.matrix()

if (!file.exists(gmt_file)) {
  message("Immune marker GMT file not found. Creating example immune marker file.")
  create_dir(dirname(gmt_file))
  writeLines(c(
    "T_cells\tNA\tCD3D\tCD3E\tCD2",
    "B_cells\tNA\tMS4A1\tCD79A\tCD79B",
    "Macrophages\tNA\tCD68\tLYZ\tCSF1R",
    "NK_cells\tNA\tNKG7\tGNLY\tKLRD1"
  ), gmt_file)
}

gene_sets <- getGmt(gmt_file)
scores <- gsva(mat, gene_sets, method = "ssgsea", kcdf = "Gaussian", verbose = FALSE)

scores_df <- data.frame(immune_cell_type = rownames(scores), scores, check.names = FALSE)
write.csv(scores_df, file.path(outdir, "ssgsea_immune_scores.csv"), row.names = FALSE)

png(file.path(outdir, "immune_score_heatmap.png"), width = 1000, height = 700)
pheatmap(scores, scale = "row", main = "ssGSEA immune infiltration scores")
dev.off()

message("Immune infiltration template finished.")
