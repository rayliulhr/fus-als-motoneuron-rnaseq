"""Pathway analysis: pre-ranked GSEA and over-representation analysis with gseapy."""
from __future__ import annotations

from pathlib import Path

import gseapy as gp
import pandas as pd

LIBRARIES = ["MSigDB_Hallmark_2020", "GO_Biological_Process_2023", "KEGG_2021_Human"]


def load_gene_sets(cache_dir: Path, libraries=LIBRARIES) -> dict[str, dict[str, list[str]]]:
    """Fetch Enrichr gene-set libraries once and cache them as GMT for reproducibility."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    out = {}
    for lib in libraries:
        gmt = cache_dir / f"{lib}.gmt"
        if not gmt.exists():
            sets = gp.get_library(name=lib, organism="Human")
            with open(gmt, "w") as fh:
                for name, genes in sets.items():
                    fh.write("\t".join([name, lib, *genes]) + "\n")
        sets = {}
        for line in gmt.read_text().splitlines():
            name, _, *genes = line.split("\t")
            sets[name] = genes
        out[lib] = sets
    return out


def prerank(rank: pd.Series, gene_sets: dict[str, list[str]], seed: int = 7, permutations: int = 1000) -> pd.DataFrame:
    rnk = rank.dropna().groupby(level=0).mean().sort_values(ascending=False)
    pre = gp.prerank(rnk=rnk, gene_sets=gene_sets, min_size=15, max_size=500,
                     permutation_num=permutations, seed=seed, threads=4, outdir=None, verbose=False)
    res = pre.res2d.copy()
    for c in ["ES", "NES", "NOM p-val", "FDR q-val", "FWER p-val"]:
        res[c] = pd.to_numeric(res[c])
    return res.sort_values("NES", ascending=False)


def ora(genes: list[str], background: list[str], gene_sets: dict[str, list[str]]) -> pd.DataFrame:
    enr = gp.enrich(gene_list=list(genes), gene_sets=gene_sets, background=list(background), outdir=None)
    return enr.results.sort_values("Adjusted P-value")
