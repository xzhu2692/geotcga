/*
Nextflow template for GEO and TCGA joint analysis.
*/

nextflow.enable.dsl=2

process RUN_DIFFERENTIAL {
    output:
    path "merged_geo_tcga_limma_differential_expression.csv"

    script:
    """
    Rscript R/06_differential_expression_geo_tcga.R
    cp results/differential_expression/merged_geo_tcga_limma_differential_expression.csv .
    """
}

workflow {
    RUN_DIFFERENTIAL()
}
