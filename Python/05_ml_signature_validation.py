#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Machine-learning diagnostic signature validation for GEO + TCGA expression data.

Models:
- Elastic-net logistic regression
- Random forest
- SVM-RBF
"""

import argparse
from pathlib import Path
import json

import numpy as np
import pandas as pd
import joblib
import matplotlib.pyplot as plt

from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import Pipeline
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.svm import SVC
from sklearn.metrics import roc_auc_score, accuracy_score, precision_recall_fscore_support, roc_curve

from utils_geo_tcga import read_matrix


def parse_args():
    parser = argparse.ArgumentParser(description="ML signature validation.")
    parser.add_argument("--expression", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--target-col", default="group")
    parser.add_argument("--case", required=True)
    parser.add_argument("--control", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--top-genes", default=None)
    parser.add_argument("--top-n", type=int, default=50)
    parser.add_argument("--random-state", type=int, default=42)
    return parser.parse_args()


def plot_roc(y_true, y_score, output_file, title):
    """Save ROC curve."""
    fpr, tpr, _ = roc_curve(y_true, y_score)
    auc = roc_auc_score(y_true, y_score)
    plt.figure(figsize=(6, 6))
    plt.plot(fpr, tpr, label=f"AUC={auc:.3f}")
    plt.plot([0, 1], [0, 1], linestyle="--")
    plt.xlabel("False positive rate")
    plt.ylabel("True positive rate")
    plt.title(title)
    plt.legend()
    plt.tight_layout()
    plt.savefig(output_file, dpi=300)
    plt.close()


def main():
    args = parse_args()
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    mat = read_matrix(args.expression)
    meta = pd.read_csv(args.metadata)
    meta = meta[meta[args.target_col].isin([args.case, args.control])].copy()

    samples = [s for s in meta["sample_id"].astype(str) if s in mat.columns]
    meta = meta.set_index("sample_id").loc[samples].reset_index()

    if args.top_genes and Path(args.top_genes).exists():
        genes = pd.read_csv(args.top_genes)["gene_symbol"].dropna().astype(str).head(args.top_n).tolist()
        genes = [g for g in genes if g in mat.index]
    else:
        genes = mat[samples].var(axis=1).sort_values(ascending=False).head(args.top_n).index.tolist()

    X = mat.loc[genes, samples].T
    y = (meta[args.target_col].astype(str).values == args.case).astype(int)

    X_train, X_test, y_train, y_test, s_train, s_test = train_test_split(
        X, y, samples, test_size=0.2, random_state=args.random_state, stratify=y
    )

    models = {
        "elastic_net": Pipeline([
            ("scaler", StandardScaler()),
            ("model", LogisticRegression(penalty="elasticnet", solver="saga", l1_ratio=0.5, max_iter=5000, class_weight="balanced"))
        ]),
        "random_forest": RandomForestClassifier(n_estimators=500, class_weight="balanced", random_state=args.random_state, n_jobs=-1),
        "svm_rbf": Pipeline([
            ("scaler", StandardScaler()),
            ("model", SVC(kernel="rbf", probability=True, class_weight="balanced", random_state=args.random_state))
        ])
    }

    metrics = []

    for name, model in models.items():
        model.fit(X_train, y_train)
        score = model.predict_proba(X_test)[:, 1]
        pred = (score >= 0.5).astype(int)

        precision, recall, f1, _ = precision_recall_fscore_support(y_test, pred, average="binary", zero_division=0)

        metrics.append({
            "model": name,
            "AUC": roc_auc_score(y_test, score),
            "Accuracy": accuracy_score(y_test, pred),
            "Precision": precision,
            "Recall": recall,
            "F1": f1,
            "n_genes": len(genes),
        })

        pd.DataFrame({
            "sample_id": s_test,
            "y_true": y_test,
            "y_score": score,
            "y_pred": pred
        }).to_csv(outdir / f"{name}_predictions.csv", index=False)

        plot_roc(y_test, score, outdir / f"{name}_roc.png", f"{name} ROC")
        joblib.dump(model, outdir / f"{name}_model.joblib")

        if name == "random_forest":
            imp = pd.DataFrame({"gene_symbol": genes, "importance": model.feature_importances_}).sort_values("importance", ascending=False)
            imp.to_csv(outdir / "random_forest_gene_importance.csv", index=False)

    pd.DataFrame(metrics).to_csv(outdir / "ml_model_metrics.csv", index=False)
    pd.DataFrame({"gene_symbol": genes}).to_csv(outdir / "signature_genes.csv", index=False)

    print(f"ML signature validation results written to: {outdir}")


if __name__ == "__main__":
    main()
