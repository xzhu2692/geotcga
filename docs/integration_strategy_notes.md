# GEO and TCGA integration strategy notes

## Common use cases

1. Discover genes in TCGA and validate in GEO.
2. Discover genes in GEO and validate in TCGA.
3. Merge GEO and TCGA after batch correction for exploratory analysis.
4. Use TCGA clinical survival endpoints and GEO as expression validation.
5. Integrate TCGA mutation/CNV/methylation with expression and validate expression signatures in GEO.

## Recommended strategy

- Use TCGA for discovery when clinical and multi-omics endpoints are needed.
- Use GEO as external validation when the platform is comparable.
- For microarray + RNA-seq integration, prefer validation of gene-level signatures rather than direct raw merging.
- If merging cohorts, use common genes and batch correction, then inspect PCA.
- Perform sensitivity analyses by cohort.
