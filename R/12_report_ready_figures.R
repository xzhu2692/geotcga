# ============================================================
# Report-ready figures for GEO and TCGA joint analysis
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(ggplot2)
  library(pheatmap)
  library(patchwork)
})

source("R/utils_geo_tcga.R")

outdir <- "results/report_figures"
create_dir(outdir)

de_file <- "results/differential_expression/merged_geo_tcga_limma_differential_expression.csv"
meta_file <- "results/integration/geo_tcga_sample_metadata.csv"
expr_file <- "results/integration/geo_tcga_batch_corrected_expression.csv"

if (file.exists(meta_file)) {
  meta <- read.csv(meta_file, check.names = FALSE)

  p1 <- ggplot(meta, aes(x = cohort, fill = group)) +
    geom_bar() +
    theme_classic() +
    labs(title = "Cohort and group composition", x = "Cohort", y = "Number of samples") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  save_plot(p1, file.path(outdir, "cohort_group_composition.png"), width = 7, height = 5)
}

if (file.exists(de_file) && file.exists(expr_file)) {
  de <- read.csv(de_file, check.names = FALSE)
  expr <- read.csv(expr_file, check.names = FALSE)
  mat <- expr %>% column_to_rownames("gene_symbol") %>% as.matrix()

  top_genes <- de %>% arrange(fdr) %>% head(30) %>% pull(gene_symbol)
  top_genes <- intersect(top_genes, rownames(mat))

  png(file.path(outdir, "top30_de_gene_heatmap.png"), width = 1000, height = 900)
  pheatmap(mat[top_genes, , drop = FALSE], scale = "row", show_colnames = FALSE, main = "Top 30 differential genes")
  dev.off()
}

message("Report-ready figures created.")
