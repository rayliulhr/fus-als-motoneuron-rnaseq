import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from fusrnaseq import data, de, qc  # noqa: E402


def test_cpm_columns_sum_to_one_million():
    c = pd.DataFrame({"a": [10, 90, 0], "b": [5, 5, 990]})
    assert np.allclose(qc.cpm(c).sum(), 1e6)


def test_filter_low_expression():
    c = pd.DataFrame({"s1": [1000, 0, 5], "s2": [1000, 0, 5], "s3": [1000, 1, 5]}, index=list("xyz"))
    kept = qc.filter_low_expression(c, min_cpm=1, min_samples=3)
    assert list(kept.index) == ["x", "z"]


def test_size_factors_recover_known_depth():
    rng = np.random.default_rng(0)
    base = rng.integers(50, 500, size=200)
    c = pd.DataFrame({"a": base, "b": base * 2, "c": base * 4})
    sf = qc.median_of_ratios_size_factors(c)
    assert np.allclose(sf / sf.iloc[0], [1, 2, 4])


def test_pca_separates_two_groups():
    rng = np.random.default_rng(1)
    m = pd.DataFrame(rng.normal(size=(300, 6)), columns=list("abcdef"))
    m.iloc[:50, 3:] += 5
    scores, ve = qc.pca(m, n_top=100)
    assert np.sign(scores.loc[["a", "b", "c"], "PC1"]).nunique() == 1
    assert scores.loc["a", "PC1"] * scores.loc["d", "PC1"] < 0
    assert ve[0] > ve[1]


def test_classify():
    r = pd.DataFrame({"padj": [0.01, 0.01, 0.2, 0.01], "log2FC_mle": [2, -3, 5, 0.2]})
    assert de.classify(r).tolist() == ["up", "down", "ns", "ns"]


def test_deseq2_recovers_planted_effect():
    rng = np.random.default_rng(42)
    n_genes = 400
    mu = rng.uniform(50, 2000, n_genes)
    meta = pd.DataFrame({"genotype": pd.Categorical(["WT"] * 3 + ["P525L"] * 3, categories=["WT", "P525L"]),
                         "experiment": ["e1", "e2", "e3"] * 2}, index=[f"s{i}" for i in range(6)])
    fc = np.ones(n_genes); fc[:20] = 4.0
    counts = np.empty((n_genes, 6), dtype=int)
    for j in range(6):
        m = mu * (fc if j >= 3 else 1)
        counts[:, j] = rng.negative_binomial(n=20, p=20 / (20 + m))
    counts = pd.DataFrame(counts, index=[f"g{i}" for i in range(n_genes)], columns=meta.index)
    res, _ = de.run_deseq2(counts, meta, n_cpus=1)
    hits = set(res.index[res.padj < 0.05])
    planted = {f"g{i}" for i in range(20)}
    assert len(planted & hits) >= 18
    assert len(hits - planted) <= 3
    assert (res.loc[list(planted), "log2FC_mle"] > 1.5).all()


@pytest.mark.skipif(not (ROOT / "data/raw/GSE94888_series_matrix.txt.gz").exists(), reason="data not downloaded")
def test_series_matrix_labels_match_study_design():
    sm = data.parse_series_matrix(ROOT / "data/raw/GSE94888_series_matrix.txt.gz")
    for gsm, (title, genotype, _) in data.STUDY_SAMPLES.items():
        assert sm.loc[gsm, "title"] == title
        assert ("P525L" in sm.loc[gsm, "char_genotype"]) == (genotype == "P525L")
