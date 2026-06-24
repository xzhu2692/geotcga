#!/usr/bin/env bash
# ============================================================
# Run the full R-based GEO and TCGA pipeline
# ============================================================

set -euo pipefail

Rscript R/00_install_packages.R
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
Rscript R/11_wgcna_template.R
Rscript R/12_report_ready_figures.R

echo "Full GEO and TCGA R pipeline finished."
