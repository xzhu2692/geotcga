# ============================================================
# Pathway enrichment for differential genes
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

source("R/utils_geo_tcga.R")

de_file <- "results/differential_expression/merged_geo_tcga_limma_differential_expression.csv"
outdir <- "results/pathway_enrichment"
create_dir(outdir)

de <- read.csv(de_file, check.names = FALSE)

sig <- de %>%
  filter(!is.na(fdr), fdr < 0.05, abs(log2FC) > 1)

genes <- sig$gene_symbol

entrez <- bitr(
  genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

ego <- enrichGO(
  gene = entrez$ENTREZID,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05
)

if (!is.null(ego)) {
  write.csv(as.data.frame(ego), file.path(outdir, "GO_BP_enrichment.csv"), row.names = FALSE)
  png(file.path(outdir, "GO_BP_dotplot.png"), width = 900, height = 700)
  print(dotplot(ego, showCategory = 20))
  dev.off()
}

kegg <- enrichKEGG(
  gene = entrez$ENTREZID,
  organism = "hsa",
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05
)

if (!is.null(kegg)) {
  write.csv(as.data.frame(kegg), file.path(outdir, "KEGG_enrichment.csv"), row.names = FALSE)
}

message("Pathway enrichment finished.")
