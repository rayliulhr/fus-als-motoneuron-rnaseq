#!/usr/bin/env python
"""End-to-end analysis: GEO counts -> QC -> DESeq2 -> figures -> GSEA/ORA.

Usage:  python scripts/run_analysis.py            (writes results/ and figures/)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from fusrnaseq import data, de, enrich, qc  # noqa: E402

RAW, RES, FIG, GS = ROOT / "data/raw", ROOT / "results", ROOT / "figures", ROOT / "data/genesets"
PADJ, LFC = 0.05, 1.0
PALETTE = {"WT": "#4C72B0", "P525L": "#C44E52"}


def main() -> dict:
    RES.mkdir(exist_ok=True)
    FIG.mkdir(exist_ok=True)
    sns.set_theme(style="ticks", context="talk", font_scale=0.8)

    # 1. Data ---------------------------------------------------------------
    counts, meta, genes = data.build_study(RAW)
    meta.to_csv(RES / "sample_sheet.csv")
    symbol = genes["Symbol"].reindex(counts.index).fillna(counts.index.to_series())

    # 2. QC -----------------------------------------------------------------
    lib = qc.library_summary(counts).join(meta)
    lib.to_csv(RES / "qc_library_summary.csv")
    filt = qc.filter_low_expression(counts, min_cpm=1.0, min_samples=3)
    logcpm = np.log2(qc.cpm(filt) + 1)

    fig, axes = plt.subplots(1, 3, figsize=(16, 4.5))
    lib["total_counts"].div(1e6).plot.bar(ax=axes[0], color=[PALETTE[g] for g in meta.genotype])
    axes[0].set_ylabel("Assigned reads (millions)"); axes[0].set_title("Library size")
    axes[0].set_xticklabels(meta.title, rotation=45, ha="right")
    for s in counts.columns:
        sns.kdeplot(np.log2(qc.cpm(counts)[s][counts[s] > 0] + 1), ax=axes[1], color=PALETTE[meta.loc[s, "genotype"]], lw=1.2)
    axes[1].axvline(1, ls="--", c="grey"); axes[1].set_xlabel("log2(CPM+1)"); axes[1].set_title("Expression density (pre-filter)")
    corr = logcpm.corr(method="pearson")
    corr.index = corr.columns = meta.title
    sns.heatmap(corr, ax=axes[2], cmap="mako", annot=True, fmt=".3f", annot_kws={"size": 7}, cbar=False)
    axes[2].set_title("Sample correlation (log2 CPM)")
    fig.tight_layout(); fig.savefig(FIG / "01_qc.png", dpi=160); plt.close(fig)

    # 3. Differential expression (DESeq2, paired by differentiation batch) ---
    res, dds = de.run_deseq2(filt, meta, design="~experiment + genotype")
    res_unpaired, _ = de.run_deseq2(filt, meta, design="~genotype", shrink=False)
    res.insert(0, "symbol", symbol.reindex(res.index))
    res["call"] = de.classify(res, PADJ, LFC)
    res.sort_values("pvalue").to_csv(RES / "deseq2_P525L_vs_WT.csv", index_label="entrez_id")

    sf_ours = qc.median_of_ratios_size_factors(filt)
    sf_pydeseq = pd.Series(dds.obs["size_factors"].values if "size_factors" in dds.obs else dds.obsm["size_factors"], index=filt.columns)
    dds.vst(use_design=False); vst_mat = pd.DataFrame(dds.layers["vst_counts"].T, index=filt.index, columns=filt.columns)

    scores, ve = qc.pca(vst_mat, n_top=500)
    scores = scores.join(meta)
    fig, ax = plt.subplots(figsize=(5.5, 4.5))
    sns.scatterplot(data=scores, x="PC1", y="PC2", hue="genotype", style="experiment", s=160, palette=PALETTE, ax=ax)
    ax.set_xlabel(f"PC1 ({ve[0]*100:.0f}%)"); ax.set_ylabel(f"PC2 ({ve[1]*100:.0f}%)"); ax.set_title("PCA, VST, top 500 genes")
    ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=8)
    fig.tight_layout(); fig.savefig(FIG / "02_pca.png", dpi=160); plt.close(fig)

    # Volcano
    r = res.dropna(subset=["padj"]).copy()
    r["mlog10p"] = -np.log10(r["pvalue"].clip(lower=1e-300))
    colors = r["call"].map({"up": "#C44E52", "down": "#4C72B0", "ns": "#BBBBBB"})
    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    ax.scatter(r["log2FC_shrunk"], r["mlog10p"], c=colors, s=6, alpha=0.7, lw=0)
    for _, row in r[r.call != "ns"].nsmallest(15, "padj").iterrows():
        ax.annotate(row["symbol"], (row["log2FC_shrunk"], row["mlog10p"]), fontsize=7, xytext=(3, 2), textcoords="offset points")
    ax.axvline(-LFC, ls="--", c="grey", lw=0.8); ax.axvline(LFC, ls="--", c="grey", lw=0.8)
    ax.set_xlabel("log2 fold change, P525L vs WT (apeGLM-shrunk)"); ax.set_ylabel("-log10 p")
    n_up, n_down = (res.call == "up").sum(), (res.call == "down").sum()
    ax.set_title(f"Volcano: {n_up} up, {n_down} down (padj<{PADJ}, |MLE LFC|>={LFC:g})", fontsize=10)
    fig.tight_layout(); fig.savefig(FIG / "03_volcano.png", dpi=160); plt.close(fig)

    # MA
    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    ax.scatter(np.log10(r["baseMean"]), r["log2FC_mle"], c=colors, s=5, alpha=0.6, lw=0, label="MLE")
    ax.axhline(0, c="k", lw=0.8); ax.set_xlabel("log10 mean normalised count"); ax.set_ylabel("log2 FC (MLE)"); ax.set_title("MA plot")
    fig.tight_layout(); fig.savefig(FIG / "04_ma.png", dpi=160); plt.close(fig)

    # Heatmap of top 40 DEGs (row z-scored VST)
    top = res[res.call != "ns"].nsmallest(40, "padj").index
    hm = vst_mat.loc[top]
    hm = hm.sub(hm.mean(axis=1), axis=0).div(hm.std(axis=1), axis=0)
    hm.index = symbol.reindex(top).values; hm.columns = meta.title
    g = sns.clustermap(hm, cmap="vlag", center=0, figsize=(6.5, 10), col_cluster=True, yticklabels=True,
                       col_colors=[PALETTE[x] for x in meta.genotype], cbar_kws={"label": "row z-score"})
    g.ax_heatmap.tick_params(axis="y", labelsize=7)
    g.fig.suptitle("Top 40 DEGs by padj (VST, z-scored)", y=1.01, fontsize=11)
    g.savefig(FIG / "05_heatmap_top40.png", dpi=160); plt.close(g.fig)

    # 4. Pathways --------------------------------------------------------------
    gsets = enrich.load_gene_sets(GS)
    rank = res.dropna(subset=["stat"]).set_index("symbol")["stat"]
    gsea_tables, ora_tables = {}, {}
    background = res["symbol"].dropna().unique().tolist()
    for lib_name, sets in gsets.items():
        g_res = enrich.prerank(rank, sets)
        g_res.to_csv(RES / f"gsea_prerank_{lib_name}.csv", index=False)
        gsea_tables[lib_name] = g_res
        for direction in ["up", "down"]:
            genes_dir = res.loc[res.call == direction, "symbol"].dropna().tolist()
            if len(genes_dir) >= 5:
                o = enrich.ora(genes_dir, background, sets)
                o.to_csv(RES / f"ora_{direction}_{lib_name}.csv", index=False)
                ora_tables[(lib_name, direction)] = o

    hall = gsea_tables["MSigDB_Hallmark_2020"]
    sig = hall[hall["FDR q-val"] < 0.05].copy()
    show = pd.concat([sig[sig.NES > 0].nlargest(8, "NES"), sig[sig.NES < 0].nsmallest(8, "NES")]).drop_duplicates("Term").sort_values("NES")
    fig, ax = plt.subplots(figsize=(7, 0.35 * max(len(show), 4) + 1.2))
    ax.barh(show["Term"], show["NES"], color=["#C44E52" if v > 0 else "#4C72B0" for v in show["NES"]])
    ax.set_xlabel("Normalised enrichment score (P525L vs WT)"); ax.set_title("GSEA prerank, MSigDB Hallmark (FDR<0.05)", fontsize=10)
    fig.tight_layout(); fig.savefig(FIG / "06_gsea_hallmark.png", dpi=160); plt.close(fig)

    gobp = gsea_tables["GO_Biological_Process_2023"]
    sig = gobp[gobp["FDR q-val"] < 0.05]
    show = pd.concat([sig[sig.NES > 0].nlargest(10, "NES"), sig[sig.NES < 0].nsmallest(10, "NES")]).drop_duplicates("Term").sort_values("NES")
    fig, ax = plt.subplots(figsize=(8.5, 0.32 * max(len(show), 4) + 1.2))
    ax.barh([t[:60] for t in show["Term"]], show["NES"], color=["#C44E52" if v > 0 else "#4C72B0" for v in show["NES"]])
    ax.tick_params(axis="y", labelsize=8)
    ax.set_xlabel("NES (P525L vs WT)"); ax.set_title("GSEA prerank, GO Biological Process 2023 (FDR<0.05)", fontsize=10)
    fig.tight_layout(); fig.savefig(FIG / "07_gsea_gobp.png", dpi=160); plt.close(fig)

    # 5. Summary -----------------------------------------------------------------
    def row(sym):
        hit = res[res.symbol == sym]
        if hit.empty:
            return None
        h = hit.iloc[0]
        return {k: (None if pd.isna(h[k]) else round(float(h[k]), 4)) for k in ["baseMean", "log2FC_mle", "log2FC_shrunk", "pvalue", "padj"]}

    both = res.join(res_unpaired[["padj"]].rename(columns={"padj": "padj_unpaired"}))
    summary = {
        "dataset": "GSE94888 (De Santis et al., Stem Cell Reports 2017)",
        "samples": meta.reset_index().to_dict(orient="records"),
        "genes_in_ncbi_matrix": int(counts.shape[0]),
        "genes_after_filter_cpm1_in3": int(filt.shape[0]),
        "size_factor_check_max_abs_diff": float(np.max(np.abs(sf_ours.values - sf_pydeseq.values))),
        "pca_var_explained_pc1_pc2": [round(float(v), 3) for v in ve],
        "deg_padj_lt_0.05_any_lfc": int((res.padj < PADJ).sum()),
        "deg_up": int(n_up), "deg_down": int(n_down),
        "deg_padj_lt_0.05_unpaired_design": int((res_unpaired.padj < PADJ).sum()),
        "overlap_paired_unpaired": int(((both.padj < PADJ) & (both.padj_unpaired < PADJ)).sum()),
        "genes_of_interest": {s: row(s) for s in ["FUS", "ELAVL4", "TP53", "MNX1", "ISL1", "CHAT"]},
        "hallmark_fdr_lt_0.05": hall.loc[hall["FDR q-val"] < 0.05, ["Term", "NES", "FDR q-val"]].round(4).to_dict(orient="records"),
        "gobp_fdr_lt_0.05_count": int((gobp["FDR q-val"] < 0.05).sum()),
        "gobp_top_up": gobp[(gobp["FDR q-val"] < 0.05) & (gobp.NES > 0)].nlargest(5, "NES")["Term"].tolist(),
        "gobp_top_down": gobp[(gobp["FDR q-val"] < 0.05) & (gobp.NES < 0)].nsmallest(5, "NES")["Term"].tolist(),
        "ora_top": {f"{k[0]}|{k[1]}": v.head(5)[["Term", "Adjusted P-value", "Overlap"]].to_dict(orient="records") for k, v in ora_tables.items()},
    }
    (RES / "summary.json").write_text(json.dumps(summary, indent=2, default=str))
    return summary


if __name__ == "__main__":
    s = main()
    print(json.dumps({k: v for k, v in s.items() if k not in ("samples", "ora_top")}, indent=1, default=str)[:4000])
