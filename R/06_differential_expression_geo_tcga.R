# ============================================================
# Differential expression analysis for GEO, TCGA, and merged cohorts
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(limma)
  library(DESeq2)
})

source("R/utils_geo_tcga.R")

cfg <- read_config("configs/project_config.yaml")
outdir <- "results/differential_expression"
create_dir(outdir)

expr_file <- "results/integration/geo_tcga_batch_corrected_expression.csv"
meta_file <- "results/integration/geo_tcga_sample_metadata.csv"

expr <- read.csv(expr_file, check.names = FALSE)
metadata <- read.csv(meta_file, check.names = FALSE)

mat <- expr %>% column_to_rownames("gene_symbol") %>% as.matrix()

# Keep samples with known group.
metadata <- metadata %>% filter(!is.na(group), group %in% c(cfg$analysis$case_group, cfg$analysis$control_group))
sample_keep <- intersect(metadata$sample_id, colnames(mat))
metadata <- metadata[match(sample_keep, metadata$sample_id), ]
mat <- mat[, sample_keep, drop = FALSE]

group <- factor(metadata$group, levels = c(cfg$analysis$control_group, cfg$analysis$case_group))

design <- model.matrix(~ group)
fit <- lmFit(mat, design)
fit <- eBayes(fit)

res <- topTable(fit, coef = 2, number = Inf, sort.by = "P")
res <- res %>%
  rownames_to_column("gene_symbol") %>%
  rename(log2FC = logFC, p_value = P.Value, fdr = adj.P.Val)

write.csv(res, file.path(outdir, "merged_geo_tcga_limma_differential_expression.csv"), row.names = FALSE)

# Volcano plot.
res$significant <- res$fdr < 0.05 & abs(res$log2FC) > 1

p <- ggplot(res, aes(x = log2FC, y = -log10(fdr + 1e-300), color = significant)) +
  geom_point(alpha = 0.7) +
  theme_classic() +
  labs(title = "Merged GEO-TCGA differential expression", x = "log2 fold change", y = "-log10 FDR")

save_plot(p, file.path(outdir, "merged_geo_tcga_volcano.png"), width = 7, height = 6)

# Heatmap for top genes.
top_genes <- res %>% arrange(fdr) %>% head(50) %>% pull(gene_symbol)
top_genes <- intersect(top_genes, rownames(mat))

png(file.path(outdir, "merged_geo_tcga_top_de_gene_heatmap.png"), width = 1000, height = 900)
pheatmap::pheatmap(mat[top_genes, , drop = FALSE], scale = "row", show_colnames = FALSE, main = "Top DE genes")
dev.off()

message("Differential expression analysis finished.")
