#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Common utility functions for GEO and TCGA joint analysis.
"""

from pathlib import Path
import json
import numpy as np
import pandas as pd


def create_dir(path):
    """Create directory if it does not exist."""
    Path(path).mkdir(parents=True, exist_ok=True)


def read_matrix(path, feature_col=None):
    """Read feature-by-sample matrix."""
    df = pd.read_csv(path)
    if feature_col is None:
        feature_col = df.columns[0]
    mat = df.drop(columns=[feature_col]).apply(pd.to_numeric, errors="coerce").fillna(0)
    mat.index = df[feature_col].astype(str)
    return mat


def benjamini_hochberg(pvalues):
    """Apply Benjamini-Hochberg FDR correction."""
    pvalues = np.asarray(pvalues, dtype=float)
    n = len(pvalues)
    order = np.argsort(pvalues)
    ranked = pvalues[order]
    q = ranked * n / (np.arange(n) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.minimum(q, 1.0)
    out = np.empty(n)
    out[order] = q
    return out


def save_json(obj, path):
    """Save JSON object."""
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2)
