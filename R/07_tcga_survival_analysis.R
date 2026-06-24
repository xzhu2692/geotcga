# ============================================================
# TCGA survival analysis for candidate genes or DE genes
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(survival)
  library(survminer)
})

source("R/utils_geo_tcga.R")

cfg <- read_config("configs/project_config.yaml")
project <- cfg$tcga$project
outdir <- "results/survival"
create_dir(outdir)

expr_file <- file.path("results/TCGA_preprocessed", paste0(project, "_vst_expression.csv"))
clinical_file <- file.path("results/TCGA_preprocessed", paste0(project, "_clinical_processed.csv"))
de_file <- "results/differential_expression/merged_geo_tcga_limma_differential_expression.csv"

expr <- read.csv(expr_file, check.names = FALSE)
mat <- expr %>% column_to_rownames("gene_symbol") %>% as.matrix()

clinical <- read.csv(clinical_file, check.names = FALSE)
if (!all(c("OS_time", "OS_event") %in% colnames(clinical))) {
  stop("Clinical file must contain OS_time and OS_event columns.")
}

# Match by TCGA patient barcode.
sample_ids <- colnames(mat)
patient_ids <- substr(sample_ids, 1, 12)

clinical$patient_id <- if ("submitter_id" %in% colnames(clinical)) clinical$submitter_id else clinical$bcr_patient_barcode
matched <- match(patient_ids, clinical$patient_id)

clinical_matched <- clinical[matched, ]
valid <- !is.na(clinical_matched$OS_time) & !is.na(clinical_matched$OS_event)
mat <- mat[, valid, drop = FALSE]
clinical_matched <- clinical_matched[valid, ]

# Choose candidate genes from top DE genes.
de <- read.csv(de_file, check.names = FALSE)
candidate_genes <- de %>% arrange(fdr) %>% head(50) %>% pull(gene_symbol)
candidate_genes <- intersect(candidate_genes, rownames(mat))

records <- list()

for (gene in candidate_genes) {
  gene_expr <- as.numeric(mat[gene, ])
  cutoff <- median(gene_expr, na.rm = TRUE)
  group <- ifelse(gene_expr >= cutoff, "High", "Low")

  df <- data.frame(
    OS_time = clinical_matched$OS_time,
    OS_event = clinical_matched$OS_event,
    expression = gene_expr,
    expression_group = group
  )

  fit <- coxph(Surv(OS_time, OS_event) ~ expression, data = df)
  s <- summary(fit)

  records[[gene]] <- data.frame(
    gene_symbol = gene,
    HR = s$coefficients[1, "exp(coef)"],
    p_value = s$coefficients[1, "Pr(>|z|)"],
    lower95 = s$conf.int[1, "lower .95"],
    upper95 = s$conf.int[1, "upper .95"]
  )

  if (gene == candidate_genes[1]) {
    km <- survfit(Surv(OS_time, OS_event) ~ expression_group, data = df)
    p <- ggsurvplot(km, data = df, pval = TRUE, risk.table = TRUE, title = paste("Survival by", gene))
    png(file.path(outdir, paste0(gene, "_KM_curve.png")), width = 900, height = 800)
    print(p)
    dev.off()
  }
}

cox_res <- bind_rows(records) %>%
  mutate(fdr = p.adjust(p_value, method = "BH")) %>%
  arrange(fdr)

write.csv(cox_res, file.path(outdir, "candidate_gene_univariate_cox.csv"), row.names = FALSE)

message("TCGA survival analysis finished.")
