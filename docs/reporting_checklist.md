# GEO and TCGA joint analysis reporting checklist

## Dataset information

- GEO accession numbers
- TCGA project ID
- Platform or sequencing technology
- Sample inclusion criteria
- Number of tumor and normal samples
- Clinical endpoints used
- Download date

## Preprocessing

- GEO normalization method
- Probe-to-gene mapping method
- TCGA expression workflow type
- Gene filtering threshold
- Batch correction method
- Genome annotation version

## Differential expression

- Statistical method
- Design matrix
- Covariates
- FDR method
- log2FC threshold
- Number of significant genes

## Survival analysis

- Endpoint definition
- Time and event columns
- Cutoff method
- Cox model covariates
- Kaplan-Meier method

## Multi-omics integration

- Mutation caller or MAF source
- CNV source
- Methylation platform
- Sample overlap
- Integration method

## Validation

- Training dataset
- Validation dataset
- Model type
- Feature selection method
- Cross-validation strategy
- External validation results
