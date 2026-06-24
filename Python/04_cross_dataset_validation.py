#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Train a diagnostic model in one cohort and validate in another cohort.

Input:
- combined expression matrix
- metadata with cohort and group
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import joblib
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, accuracy_score

from utils_geo_tcga import read_matrix


def parse_args():
    parser = argparse.ArgumentParser(description="Cross-dataset validation.")
    parser.add_argument("--expression", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--train-cohort", required=True)
    parser.add_argument("--test-cohort", required=True)
    parser.add_argument("--case", default="Tumor")
    parser.add_argument("--control", default="Normal")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--top-genes", default=None, help="Optional CSV with gene_symbol column.")
    parser.add_argument("--top-n", type=int, default=50)
    return parser.parse_args()


def main():
    args = parse_args()
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    mat = read_matrix(args.expression)
    meta = pd.read_csv(args.metadata)

    meta = meta[meta["group"].isin([args.case, args.control])].copy()

    if args.top_genes:
        genes = pd.read_csv(args.top_genes)["gene_symbol"].dropna().astype(str).head(args.top_n).tolist()
        genes = [g for g in genes if g in mat.index]
    else:
        genes = mat.var(axis=1).sort_values(ascending=False).head(args.top_n).index.tolist()

    train_samples = meta.loc[meta["cohort"] == args.train_cohort, "sample_id"].astype(str).tolist()
    test_samples = meta.loc[meta["cohort"] == args.test_cohort, "sample_id"].astype(str).tolist()
    train_samples = [s for s in train_samples if s in mat.columns]
    test_samples = [s for s in test_samples if s in mat.columns]

    X_train = mat.loc[genes, train_samples].T
    X_test = mat.loc[genes, test_samples].T

    y_train = (meta.set_index("sample_id").loc[train_samples, "group"] == args.case).astype(int).values
    y_test = (meta.set_index("sample_id").loc[test_samples, "group"] == args.case).astype(int).values

    model = Pipeline([
        ("scaler", StandardScaler()),
        ("clf", LogisticRegression(penalty="elasticnet", solver="saga", l1_ratio=0.5, max_iter=5000, class_weight="balanced")),
    ])

    model.fit(X_train, y_train)
    score = model.predict_proba(X_test)[:, 1]
    pred = (score >= 0.5).astype(int)

    metrics = {
        "train_cohort": args.train_cohort,
        "test_cohort": args.test_cohort,
        "n_genes": len(genes),
        "n_train": len(train_samples),
        "n_test": len(test_samples),
        "AUC": roc_auc_score(y_test, score) if len(set(y_test)) == 2 else np.nan,
        "Accuracy": accuracy_score(y_test, pred),
    }

    pd.DataFrame([metrics]).to_csv(outdir / "cross_dataset_validation_metrics.csv", index=False)
    pd.DataFrame({
        "sample_id": test_samples,
        "y_true": y_test,
        "y_score": score,
        "y_pred": pred,
    }).to_csv(outdir / "cross_dataset_validation_predictions.csv", index=False)

    joblib.dump(model, outdir / "cross_dataset_model.joblib")
    pd.DataFrame({"gene_symbol": genes}).to_csv(outdir / "model_genes.csv", index=False)

    print(f"Cross-dataset validation results written to: {outdir}")


if __name__ == "__main__":
    main()
