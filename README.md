# GEO and TCGA Joint Analysis Full Pipeline

This repository provides a complete template for joint analysis of GEO and TCGA datasets.

It supports:

- GEO microarray analysis
- GEO RNA-seq expression analysis
- TCGA RNA-seq expression analysis
- TCGA clinical data analysis
- TCGA mutation analysis
- TCGA copy-number variation analysis
- TCGA DNA methylation analysis
- GEO + TCGA cross-cohort validation
- batch correction
- differential expression
- survival analysis
- immune infiltration estimation
- gene signature construction
- diagnostic and prognostic machine learning
- pathway enrichment
- WGCNA-style module analysis template
- publication-ready tables and figures

All code comments are written in English.

## Recommended project structure

```text
project/
├── data/
│   ├── GEO/
│   │   ├── GSEXXXXX/
│   │   └── geo_metadata.csv
│   ├── TCGA/
│   │   ├── expression/
│   │   ├── clinical/
│   │   ├── mutation/
│   │   ├── methylation/
│   │   └── cnv/
│   ├── reference/
│   │   ├── gene_annotation.csv
│   │   └── gene_sets.gmt
│   └── metadata/
│       └── project_metadata.csv
├── results/
├── R/
├── Python/
├── Bash/
├── configs/
└── docs/
```

## Main workflow

### 1. Install packages

```r
source("R/00_install_packages.R")
```

### 2. Download GEO data

```r
source("R/01_download_geo_data.R")
```

### 3. Download TCGA data

```r
source("R/02_download_tcga_data.R")
```

### 4. Preprocess GEO expression

```r
source("R/03_preprocess_geo_expression.R")
```

### 5. Preprocess TCGA expression and clinical data

```r
source("R/04_preprocess_tcga_expression_clinical.R")
```

### 6. Harmonize GEO and TCGA

```r
source("R/05_harmonize_geo_tcga_expression.R")
```

### 7. Differential expression

```r
source("R/06_differential_expression_geo_tcga.R")
```

### 8. Survival analysis

```r
source("R/07_tcga_survival_analysis.R")
```

### 9. Immune infiltration

```r
source("R/08_immune_infiltration_template.R")
```

### 10. Mutation/CNV/methylation integration

```r
source("R/09_tcga_multiomics_integration.R")
```

### 11. Machine-learning validation

```bash
python Python/05_ml_signature_validation.py \
  --expression results/integration/geo_tcga_batch_corrected_expression.csv \
  --metadata results/integration/geo_tcga_sample_metadata.csv \
  --target-col group \
  --case Tumor \
  --control Normal \
  --output-dir results/ml_signature
```

### 12. Report-ready figures

```r
source("R/12_report_ready_figures.R")
```

## Configuration

Edit:

- `configs/project_config.yaml`
- `configs/analysis_config.yaml`

Typical fields:

```yaml
geo:
  gse_ids:
    - GSEXXXXX
tcga:
  project: TCGA-BRCA
  data_category: Transcriptome Profiling
analysis:
  case_group: Tumor
  control_group: Normal
```

## Important scientific notes

1. GEO and TCGA may use different platforms, protocols, normalization scales, and sample types.
2. Batch correction should be performed only after careful sample harmonization.
3. Do not remove true biological differences by overcorrecting batch effects.
4. GEO microarray probes must be mapped to gene symbols carefully.
5. TCGA tumor and normal sample types must be defined using barcode rules or metadata.
6. Survival analysis should use clinical endpoints consistently.
7. External validation should be independent of model training.
8. Mutation, CNV, methylation, and expression data often have different sample overlap.
9. Report all dataset IDs, preprocessing steps, software versions, filtering thresholds, and validation strategy.
