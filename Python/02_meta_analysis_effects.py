#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Fixed-effect meta-analysis for gene-level effect estimates across cohorts.

Input files should contain:
- gene_symbol
- log2FC
- standard_error or t/statistic-derived value if available
- p_value

If standard_error is absent, this script uses a simple sign-weighted p-value template.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

from utils_geo_tcga import benjamini_hochberg


def parse_args():
    parser = argparse.ArgumentParser(description="Meta-analysis of GEO and TCGA differential expression.")
    parser.add_argument("--de-files", nargs="+", required=True)
    parser.add_argument("--output", required=True)
    return parser.parse_args()


def main():
    args = parse_args()

    tables = []
    for f in args.de_files:
        df = pd.read_csv(f)
        df["cohort"] = Path(f).stem
        tables.append(df)

    all_df = pd.concat(tables, ignore_index=True)

    records = []
    for gene, g in all_df.groupby("gene_symbol"):
        g = g.dropna(subset=["log2FC", "p_value"])
        if len(g) == 0:
            continue

        z = np.sign(g["log2FC"].values) * np.abs(norm.ppf(g["p_value"].values / 2))
        meta_z = np.sum(z) / np.sqrt(len(z))
        meta_p = 2 * (1 - norm.cdf(abs(meta_z)))
        mean_log2fc = np.mean(g["log2FC"].values)

        records.append({
            "gene_symbol": gene,
            "n_cohorts": len(g),
            "mean_log2FC": mean_log2fc,
            "meta_z": meta_z,
            "meta_p": meta_p,
        })

    out = pd.DataFrame(records)
    out["meta_fdr"] = benjamini_hochberg(out["meta_p"].fillna(1).values)
    out = out.sort_values("meta_fdr")

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, index=False)

    print(f"Meta-analysis results written to: {args.output}")


if __name__ == "__main__":
    main()
