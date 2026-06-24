# Workflow overview

## 1. Data acquisition

### GEO
- Use GEOquery to download expression matrices and phenotype metadata.
- For microarray datasets, download platform annotations.
- For RNA-seq datasets, use count matrices when available.

### TCGA
- Use TCGAbiolinks to download RNA-seq counts, clinical data, mutation MAF, methylation, or CNV data.
- Define tumor and normal samples based on TCGA barcode or sample metadata.

## 2. Preprocessing

### GEO
- Log2 transform if needed.
- Quantile normalize microarray data.
- Map probes to gene symbols.
- Collapse duplicated probes.

### TCGA
- Use raw counts for DESeq2.
- Use VST/TPM/log2 expression for visualization, survival, and machine learning.
- Match clinical data by patient barcode.

## 3. Harmonization

- Keep common genes.
- Merge expression matrices.
- Add cohort labels.
- Apply ComBat or other batch correction carefully.
- Check PCA before and after correction.

## 4. Analysis

- Differential expression
- Survival analysis
- Immune infiltration
- Mutation burden
- CNV/methylation integration
- Pathway enrichment
- WGCNA module analysis
- Machine-learning signature construction
- External validation across GEO and TCGA

## 5. Reporting

- Dataset ID
- Platform
- Number of samples
- Preprocessing method
- Batch correction method
- Statistical model
- Multiple-testing correction
- Validation strategy
