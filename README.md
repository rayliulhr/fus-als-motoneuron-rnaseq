# Transcriptome of FUS-P525L ALS motor neurons: differential expression and pathway analysis

A reproducible counts-to-results RNA-seq analysis of human iPSC-derived motor neurons carrying the ALS-causing **FUS P525L** mutation versus isogenic **FUS wild-type** controls, using public data from GEO **GSE94888**.

![Volcano plot](figures/03_volcano.png)

## Question

FUS is an RNA-binding protein that phase-separates into condensates; the P525L mutation disrupts its nuclear localisation signal, causes cytoplasmic mislocalisation and is linked to aggressive juvenile ALS. **Which genes and pathways change in human motor neurons when FUS carries the P525L mutation, once batch effects between independent differentiations are controlled for?**

## Data

| Item | Detail |
|---|---|
| Study | De Santis R, Santini L, Colantoni A, Peruzzi G, de Turris V, Alfano V, Bozzoni I, Rosa A. *FUS mutant human motoneurons display altered transcriptome and microRNA pathways with implications for ALS pathogenesis.* **Stem Cell Reports** 9(5):1450-1462 (2017). [doi:10.1016/j.stemcr.2017.09.004](https://doi.org/10.1016/j.stemcr.2017.09.004), PMID 28988989 |
| Accession | [GEO GSE94888](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE94888) (total RNA-seq, TruSeq Stranded Total RNA + Ribo-Zero, Illumina HiSeq 2500) |
| Samples used | 6 libraries: day 12+7 motor neurons, FUS-WT (GSM2490554-56) and FUS-P525L/P525L (GSM2490557-59), from 3 independent differentiations |
| Counts | NCBI GEO RNA-seq pipeline raw gene counts (GRCh38.p13, NCBI gene IDs), `GSE94888_raw_counts_GRCh38.p13_NCBI.tsv.gz` |
| Annotation | NCBI `Homo_sapiens.gene_info` (gene symbols) |
| Gene sets | Enrichr libraries MSigDB Hallmark 2020, GO Biological Process 2023, KEGG 2021 Human (cached in `data/genesets/`) |

**Starting point.** The analysis starts from the uniformly processed NCBI count matrix (reads aligned by NCBI to GRCh38 with HISAT2 and counted per gene with featureCounts), not from FASTQ. Re-aligning the raw SRA reads was not needed to answer the question above, and using the NCBI matrix makes the analysis fully reproducible in minutes on a laptop.

## Methods

1. **Sample sheet** built from the GEO series matrix; genotype labels are asserted against GEO's own `characteristics` fields.
2. **QC**: library size, detected genes, share of reads in the top 100 genes, expression density, pairwise Pearson correlation of log2 CPM.
3. **Filtering**: keep genes with CPM >= 1 in at least 3 libraries (size of the smallest group), 39,376 -> 15,851 genes.
4. **Normalisation**: DESeq2 median-of-ratios size factors (independently re-implemented and checked against PyDESeq2; maximum difference 0.0); variance-stabilising transform for PCA and heatmaps.
5. **Differential expression**: PyDESeq2 negative-binomial GLM with design `~ experiment + genotype`, so each mutant culture is compared against the WT culture from the same differentiation (the same additive blocking used by the original authors with edgeR). Wald test, Benjamini-Hochberg FDR, Cook's outlier filtering, independent filtering, and apeGLM log fold-change shrinkage. Sensitivity analysis: the unblocked design `~ genotype`.
6. **Pathways**: pre-ranked GSEA (gseapy, Wald statistic as ranking metric, 1,000 gene-set permutations, seed 7, set sizes 15-500) and over-representation analysis of up- and down-regulated DEG lists against the tested-gene background.
7. **Tests**: unit tests for CPM, filtering, size factors and PCA, plus a simulation test that plants 20 four-fold changes in negative-binomial counts and checks that the DESeq2 wrapper recovers them with few false positives.

## Results

**QC.** All six libraries have 12-17.5 M assigned reads and 23.7-25.3 k detected genes, with sample-to-sample correlations of 0.983-0.991 and no outlier library ([figures/01_qc.png](figures/01_qc.png)). On PCA, PC1 (54% of variance) separates WT from P525L ([figures/02_pca.png](figures/02_pca.png)).

**Differential expression.** 236 genes change at FDR < 0.05; 100 of them change at least two-fold (65 up, 35 down in P525L). 204 of the 236 are also called by the unblocked model, so the calls are robust to how batch is handled. Full table: [results/deseq2_P525L_vs_WT.csv](results/deseq2_P525L_vs_WT.csv).

| Gene | Mean count | log2FC (MLE) | log2FC (shrunk) | padj |
|---|---:|---:|---:|---:|
| PCDHB5 | 489 | +4.02 | +4.01 | < 1e-90 |
| PIEZO2 | 339 | -3.48 | -3.46 | < 1e-65 |
| ZNF578 | 159 | +6.16 | +6.09 | < 1e-35 |
| SLC17A8 | 486 | -1.88 | -1.85 | < 1e-28 |
| TSPYL5 | 551 | +1.75 | +1.73 | < 1e-27 |
| NNAT | 3,504 | +1.20 | +1.18 | < 1e-20 |
| CHL1 | 8,172 | +1.00 | +0.98 | < 1e-19 |

![Heatmap of top DEGs](figures/05_heatmap_top40.png)

**Consistency with the original study.** The neural RNA-binding protein **ELAVL4 (HuD)**, which De Santis et al. reported as increased in FUS-mutant motor neurons, is up-regulated here as well (log2FC +0.70, padj = 1.6e-7). FUS mRNA itself is unchanged (padj = 1), as expected for a point-mutant knock-in, and the motor-neuron markers MNX1, ISL1 and CHAT do not differ, so the signal is not explained by a difference in motor-neuron yield.

**Pathways.** Pre-ranked GSEA finds cholesterol/sterol biosynthesis enriched among genes up-regulated in P525L neurons (GO:0006695, NES 2.35, FDR < 0.001; KEGG *Steroid biosynthesis*, NES 2.00, FDR 0.04), together with anterior/posterior pattern specification (HOX genes). The Hallmark *Epithelial-Mesenchymal Transition* set is depleted (NES -1.85, FDR 0.024). Tables: `results/gsea_prerank_*.csv`, `results/ora_*.csv`.

![GSEA GO BP](figures/07_gsea_gobp.png)

**Interpretation and caveats.** With n = 3 pairs, the analysis has power mainly for large or consistent effects. Several of the strongest hits (clustered protocadherins, imprinted *NNAT*, chromosome-19 KRAB zinc-finger genes) are genes whose expression often varies between independently derived iPSC clones, so some of the signal may reflect clone-specific epigenetic differences between the edited and parental lines rather than FUS biology. Separating the two would need additional independent mutant clones or a rescue line.

## Repository layout

```
src/fusrnaseq/   data.py (download + sample sheet), qc.py, de.py (PyDESeq2), enrich.py (gseapy)
scripts/run_analysis.py               end-to-end pipeline, writes results/ and figures/
notebooks/FUS_P525L_motoneuron_DE.ipynb   executed walkthrough of the analysis
tests/test_pipeline.py                unit + simulation tests
data/raw/        GEO count matrix and series matrix (gene_info is downloaded on first run)
results/         DE table, QC table, GSEA/ORA tables, summary.json
figures/         QC, PCA, volcano, MA, heatmap, GSEA plots
```

## Reproduce

```bash
conda env create -f environment.yml && conda activate fus-als-rnaseq   # or: pip install -r requirements.txt
python scripts/run_analysis.py      # ~1 min on 4 cores
pytest -q                           # 7 tests
jupyter nbconvert --to notebook --execute --inplace notebooks/FUS_P525L_motoneuron_DE.ipynb
```

If NCBI's download page asks for a captcha, download `GSE94888_raw_counts_GRCh38.p13_NCBI.tsv.gz` from the GEO page in a browser and place it in `data/raw/` (a copy is already committed).

## License and citation

Code: MIT. Data belong to the original authors and are redistributed from NCBI GEO for reproducibility; please cite De Santis et al. (2017) if you use them.

Author: Hongrui Liu ([LinkedIn](https://www.linkedin.com/in/hiddenstoriesatthebench/))
