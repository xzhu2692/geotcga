#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Generate expression matrix QC summary for GEO/TCGA combined expression data.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA

from utils_geo_tcga import read_matrix, create_dir


def parse_args():
    parser = argparse.ArgumentParser(description="Expression QC summary.")
    parser.add_argument("--expression", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--output-dir", required=True)
    return parser.parse_args()


def main():
    args = parse_args()
    outdir = Path(args.output_dir)
    create_dir(outdir)

    mat = read_matrix(args.expression)
    metadata = pd.read_csv(args.metadata)

    sample_cols = [s for s in metadata["sample_id"].astype(str) if s in mat.columns]
    mat = mat[sample_cols]
    metadata = metadata.set_index("sample_id").loc[sample_cols].reset_index()

    sample_stats = pd.DataFrame({
        "sample_id": mat.columns,
        "mean_expression": mat.mean(axis=0).values,
        "median_expression": mat.median(axis=0).values,
        "detected_genes": (mat > 0).sum(axis=0).values,
    })
    sample_stats = sample_stats.merge(metadata, on="sample_id", how="left")
    sample_stats.to_csv(outdir / "expression_sample_qc.csv", index=False)

    pca = PCA(n_components=2)
    scores = pca.fit_transform(mat.T.values)
    pca_df = metadata.copy()
    pca_df["PC1"] = scores[:, 0]
    pca_df["PC2"] = scores[:, 1]
    pca_df.to_csv(outdir / "expression_pca_scores.csv", index=False)

    plt.figure(figsize=(7, 6))
    groups = pca_df["cohort"].astype(str) if "cohort" in pca_df.columns else pd.Series(["All"] * len(pca_df))
    for g in sorted(groups.unique()):
        idx = groups == g
        plt.scatter(scores[idx, 0], scores[idx, 1], label=g)
    plt.xlabel("PC1")
    plt.ylabel("PC2")
    plt.title("Expression PCA by cohort")
    plt.legend()
    plt.tight_layout()
    plt.savefig(outdir / "expression_pca_by_cohort.png", dpi=300)
    plt.close()

    print(f"Expression QC summary written to: {outdir}")


if __name__ == "__main__":
    main()
