#!/usr/bin/env bash
# ============================================================
# Create Python environment for GEO and TCGA joint analysis
# ============================================================

set -euo pipefail

conda create -n geo_tcga_env python=3.10 -y
conda activate geo_tcga_env

conda install -c conda-forge \
  numpy pandas scipy scikit-learn matplotlib seaborn pyyaml joblib statsmodels lifelines openpyxl tqdm \
  -y

echo "Environment geo_tcga_env is ready."
