# ============================================================
# WGCNA-style co-expression module analysis template
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(WGCNA)
})

source("R/utils_geo_tcga.R")

options(stringsAsFactors = FALSE)
allowWGCNAThreads()

expr_file <- "results/integration/geo_tcga_batch_corrected_expression.csv"
meta_file <- "results/integration/geo_tcga_sample_metadata.csv"
outdir <- "results/wgcna"
create_dir(outdir)

expr <- read.csv(expr_file, check.names = FALSE)
metadata <- read.csv(meta_file, check.names = FALSE)

mat <- expr %>% column_to_rownames("gene_symbol") %>% as.matrix()

# Keep top variable genes to reduce memory.
gene_var <- apply(mat, 1, var, na.rm = TRUE)
top_genes <- names(sort(gene_var, decreasing = TRUE))[1:min(5000, length(gene_var))]
datExpr <- t(mat[top_genes, ])

gsg <- goodSamplesGenes(datExpr, verbose = 3)
datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]

powers <- c(1:10, seq(12, 20, 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers, verbose = 5)

softPower <- ifelse(is.na(sft$powerEstimate), 6, sft$powerEstimate)

net <- blockwiseModules(
  datExpr,
  power = softPower,
  TOMType = "unsigned",
  minModuleSize = 30,
  reassignThreshold = 0,
  mergeCutHeight = 0.25,
  numericLabels = TRUE,
  pamRespectsDendro = FALSE,
  verbose = 3
)

moduleColors <- labels2colors(net$colors)

module_table <- data.frame(
  gene_symbol = colnames(datExpr),
  module = moduleColors
)

write.csv(module_table, file.path(outdir, "wgcna_gene_modules.csv"), row.names = FALSE)

MEs <- net$MEs
write.csv(MEs, file.path(outdir, "wgcna_module_eigengenes.csv"), row.names = TRUE)

message("WGCNA template finished.")
