"""Library-level QC, filtering and normalisation helpers."""
from __future__ import annotations

import numpy as np
import pandas as pd


def cpm(counts: pd.DataFrame) -> pd.DataFrame:
    return counts / counts.sum(axis=0) * 1e6


def filter_low_expression(counts: pd.DataFrame, min_cpm: float = 1.0, min_samples: int = 3) -> pd.DataFrame:
    """Keep genes with CPM >= min_cpm in at least `min_samples` libraries (edgeR-style rule)."""
    keep = (cpm(counts) >= min_cpm).sum(axis=1) >= min_samples
    return counts.loc[keep]


def library_summary(counts: pd.DataFrame) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "total_counts": counts.sum(axis=0),
            "genes_detected": (counts > 0).sum(axis=0),
            "pct_counts_top100_genes": counts.apply(lambda c: c.nlargest(100).sum() / c.sum() * 100),
        }
    )


def median_of_ratios_size_factors(counts: pd.DataFrame) -> pd.Series:
    """DESeq2 median-of-ratios size factors (computed independently for a sanity check)."""
    pos = counts[(counts > 0).all(axis=1)]
    log_geo_mean = np.log(pos).mean(axis=1)
    ratios = np.log(pos).sub(log_geo_mean, axis=0)
    return np.exp(ratios.median(axis=0))


def pca(matrix: pd.DataFrame, n_top: int = 500, n_components: int = 2) -> tuple[pd.DataFrame, np.ndarray]:
    """PCA on the `n_top` most variable genes of a genes x samples matrix (as in DESeq2 plotPCA)."""
    top = matrix.loc[matrix.var(axis=1).nlargest(n_top).index]
    x = top.T.values - top.T.values.mean(axis=0)
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    var_explained = s**2 / np.sum(s**2)
    scores = pd.DataFrame(u[:, :n_components] * s[:n_components], index=matrix.columns,
                          columns=[f"PC{i+1}" for i in range(n_components)])
    return scores, var_explained[:n_components]
