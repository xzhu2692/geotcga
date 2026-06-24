#!/usr/bin/env bash
# Example commands for GEO and TCGA joint analysis.

Rscript R/01_download_geo_data.R
Rscript R/02_download_tcga_data.R
Rscript R/03_preprocess_geo_expression.R
Rscript R/04_preprocess_tcga_expression_clinical.R
Rscript R/05_harmonize_geo_tcga_expression.R
Rscript R/06_differential_expression_geo_tcga.R
Rscript R/07_tcga_survival_analysis.R
Rscript R/08_immune_infiltration_template.R
Rscript R/09_tcga_multiomics_integration.R
Rscript R/10_pathway_enrichment.R
Rscript R/12_report_ready_figures.R

python Python/01_expression_qc_summary.py \
  --expression results/integration/geo_tcga_batch_corrected_expression.csv \
  --metadata results/integration/geo_tcga_sample_metadata.csv \
  --output-dir results/expression_qc

python Python/05_ml_signature_validation.py \
  --expression results/integration/geo_tcga_batch_corrected_expression.csv \
  --metadata results/integration/geo_tcga_sample_metadata.csv \
  --target-col group \
  --case Tumor \
  --control Normal \
  --output-dir results/ml_signature
