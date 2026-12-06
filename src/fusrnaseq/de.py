"""Differential expression with PyDESeq2."""
from __future__ import annotations

import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


def run_deseq2(counts: pd.DataFrame, meta: pd.DataFrame, design: str = "~experiment + genotype",
               alpha: float = 0.05, shrink: bool = True, n_cpus: int = 4):
    """Fit DESeq2 (genes x samples input) and return (results table, fitted DeseqDataSet)."""
    dds = DeseqDataSet(counts=counts.T.astype(int), metadata=meta,
                       design=design, quiet=True, n_cpus=n_cpus)
    dds.deseq2()
    stats = DeseqStats(dds, contrast=["genotype", "P525L", "WT"], alpha=alpha, quiet=True, n_cpus=n_cpus)
    stats.summary()
    res = stats.results_df.copy()
    res = res.rename(columns={"log2FoldChange": "log2FC_mle"})
    if shrink:
        coeffs = [c for c in dds.obsm["design_matrix"].columns if "genotype" in c]
        assert len(coeffs) == 1 and "P525L" in coeffs[0], coeffs  # WT must be the reference level
        coeff = coeffs[0]
        stats.lfc_shrink(coeff=coeff)
        res["log2FC_shrunk"] = stats.results_df["log2FoldChange"]
    return res, dds


def classify(res: pd.DataFrame, padj: float = 0.05, lfc: float = 1.0, lfc_col: str = "log2FC_mle") -> pd.Series:
    up = (res["padj"] < padj) & (res[lfc_col] >= lfc)
    down = (res["padj"] < padj) & (res[lfc_col] <= -lfc)
    out = pd.Series("ns", index=res.index)
    out[up] = "up"
    out[down] = "down"
    return out
