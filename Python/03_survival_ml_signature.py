#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Build prognostic gene signature using Cox elastic-net style template.

This script uses lifelines CoxPHFitter on selected top genes.
For high-dimensional modeling, use nested cross-validation and penalization.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from sklearn.preprocessing import StandardScaler

from utils_geo_tcga import read_matrix


def parse_args():
    parser = argparse.ArgumentParser(description="Build survival gene signature.")
    parser.add_argument("--expression", required=True)
    parser.add_argument("--clinical", required=True)
    parser.add_argument("--candidate-genes", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--time-col", default="OS_time")
    parser.add_argument("--event-col", default="OS_event")
    parser.add_argument("--sample-id-col", default="sample_id")
    parser.add_argument("--top-n", type=int, default=20)
    return parser.parse_args()


def main():
    args = parse_args()
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    mat = read_matrix(args.expression)
    clinical = pd.read_csv(args.clinical)
    candidates = pd.read_csv(args.candidate_genes)

    genes = candidates["gene_symbol"].dropna().astype(str).head(args.top_n).tolist()
    genes = [g for g in genes if g in mat.index]

    samples = [s for s in clinical[args.sample_id_col].astype(str) if s in mat.columns]
    X = mat.loc[genes, samples].T
    y = clinical.set_index(args.sample_id_col).loc[samples, [args.time_col, args.event_col]]

    scaler = StandardScaler()
    X_scaled = pd.DataFrame(scaler.fit_transform(X), index=X.index, columns=X.columns)

    df = pd.concat([y, X_scaled], axis=1).dropna()

    cph = CoxPHFitter(penalizer=0.1)
    cph.fit(df, duration_col=args.time_col, event_col=args.event_col)

    summary = cph.summary.reset_index().rename(columns={"covariate": "gene_symbol"})
    summary.to_csv(outdir / "cox_signature_coefficients.csv", index=False)

    risk = cph.predict_partial_hazard(df).reset_index()
    risk.columns = [args.sample_id_col, "risk_score"]
    risk.to_csv(outdir / "cox_signature_risk_scores.csv", index=False)

    pd.DataFrame([{"concordance_index": cph.concordance_index_}]).to_csv(outdir / "cox_signature_metrics.csv", index=False)

    print(f"Survival signature results written to: {outdir}")


if __name__ == "__main__":
    main()
