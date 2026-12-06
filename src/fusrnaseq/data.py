"""Download and assemble the GSE94888 count matrix, sample sheet and gene annotation."""
from __future__ import annotations

import gzip
import io
import urllib.request
from pathlib import Path

import pandas as pd

GSE = "GSE94888"
COUNTS_URL = (
    "https://www.ncbi.nlm.nih.gov/geo/download/?type=rnaseq_counts&acc=GSE94888"
    "&format=file&file=GSE94888_raw_counts_GRCh38.p13_NCBI.tsv.gz"
)
SERIES_MATRIX_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE94nnn/GSE94888/matrix/GSE94888_series_matrix.txt.gz"
)
GENE_INFO_URL = (
    "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz"
)

# The WT vs P525L comparison: day 12+7 motor neurons from three independent differentiations.
STUDY_SAMPLES = {
    "GSM2490554": ("FUS_WT_1", "WT", "exp1"),
    "GSM2490555": ("FUS_WT_2", "WT", "exp2"),
    "GSM2490556": ("FUS_WT_3", "WT", "exp3"),
    "GSM2490557": ("FUS_P525L_1", "P525L", "exp1"),
    "GSM2490558": ("FUS_P525L_2", "P525L", "exp2"),
    "GSM2490559": ("FUS_P525L_3", "P525L", "exp3"),
}


def _fetch(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists():
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (research script)"})
        with urllib.request.urlopen(req, timeout=120) as r:
            payload = r.read()
        if payload[:2] != b"\x1f\x8b":
            raise RuntimeError(f"{url} did not return a gzip file; download it manually to {dest}")
        dest.write_bytes(payload)
    return dest


def download_all(raw_dir: Path) -> dict[str, Path]:
    return {
        "counts": _fetch(COUNTS_URL, raw_dir / "GSE94888_raw_counts_GRCh38.p13_NCBI.tsv.gz"),
        "series": _fetch(SERIES_MATRIX_URL, raw_dir / "GSE94888_series_matrix.txt.gz"),
        "gene_info": _fetch(GENE_INFO_URL, raw_dir / "Homo_sapiens.gene_info.gz"),
    }


def parse_series_matrix(path: Path) -> pd.DataFrame:
    """Return one row per GSM with title, source and characteristics from the GEO series matrix."""
    rows: dict[str, list[str]] = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if not line.startswith("!Sample_"):
                continue
            key, *vals = line.rstrip("\n").split("\t")
            vals = [v.strip('"') for v in vals]
            k = key[len("!Sample_"):]
            if k == "characteristics_ch1":
                tag = vals[0].split(":")[0].strip().replace(" ", "_") if vals and ":" in vals[0] else k
                k = f"char_{tag}"
                vals = [v.split(":", 1)[1].strip() if ":" in v else v for v in vals]
            if k in rows:
                continue
            rows[k] = vals
    df = pd.DataFrame(rows)
    return df.set_index("geo_accession")


def load_counts(counts_path: Path) -> pd.DataFrame:
    df = pd.read_csv(counts_path, sep="\t", index_col=0)
    df.index = df.index.astype(str)
    return df


def load_gene_info(path: Path) -> pd.DataFrame:
    cols = ["GeneID", "Symbol", "type_of_gene", "description"]
    gi = pd.read_csv(path, sep="\t", usecols=cols, dtype=str)
    return gi.set_index("GeneID")


def build_study(raw_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Return (counts genes x samples, sample sheet, gene annotation) for WT vs P525L."""
    paths = download_all(raw_dir)
    counts = load_counts(paths["counts"])
    series = parse_series_matrix(paths["series"])
    genes = load_gene_info(paths["gene_info"])
    gsms = list(STUDY_SAMPLES)
    missing = set(gsms) - set(counts.columns)
    if missing:
        raise ValueError(f"samples missing from NCBI count matrix: {missing}")
    counts = counts[gsms]
    meta = pd.DataFrame(
        [(g, *STUDY_SAMPLES[g]) for g in gsms], columns=["gsm", "title", "genotype", "experiment"]
    ).set_index("gsm")
    # Cross-check our labels against GEO's own annotations.
    for g in gsms:
        assert series.loc[g, "title"] == meta.loc[g, "title"], g
        geo_genotype = series.loc[g, "char_genotype"]
        assert ("P525L" in geo_genotype) == (meta.loc[g, "genotype"] == "P525L"), g
    meta["genotype"] = pd.Categorical(meta["genotype"], categories=["WT", "P525L"])
    return counts, meta, genes
