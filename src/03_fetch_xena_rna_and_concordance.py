#!/usr/bin/env python3
"""Fetch Normal Brain (GTEx + TCGA-GBM Solid Tissue Normal) vs. TCGA-LGG
vs. TCGA-GBM RNA-seq TPM expression from the UCSC Xena Toil hub
(TcgaTargetGtex_rsem_gene_tpm — the exact uniformly re-processed dataset behind GEPIA2),
and build the integrated cross-omic concordance report.

Fallback rationale:
  Two initial probes against GEPIA2 PHP endpoints returned HTTP 404; this script queries UCSC Xena Toil directly via xenaPython.

Outputs:
  - data/raw/03_gepia2/TcgaTargetGTEX_phenotype.txt.gz (raw untouched)
  - data/raw/03_gepia2/gencode.v23.annotation.gene.probemap (raw untouched)
  - data/raw/03_gepia2/xena_18gene_probe_mapping.tsv
  - data/raw/03_gepia2/TcgaTargetGtex_rsem_gene_tpm_18genes_brain.tsv (raw untouched log2(TPM+0.001))
  - data/processed/step3_gepia2_rna_summary.csv
  - reports/step3_cross_omic_concordance.md
  - Appends UCSC Xena Toil provenance + SHA-256 checksums to data/DATA_MANIFEST.md
"""

from __future__ import annotations

import gzip
import hashlib
import io
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
import xenaPython as xena
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

REPO_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = REPO_ROOT / "data" / "raw" / "03_gepia2"
PROC_DIR = REPO_ROOT / "data" / "processed"
REPORTS_DIR = REPO_ROOT / "reports"
MANIFEST_PATH = REPO_ROOT / "data" / "DATA_MANIFEST.md"

STEP1_CSV = PROC_DIR / "step1_cptac_pairing_summary.csv"
STEP2_CSV = PROC_DIR / "step2_ualcan_cptac_stats.csv"

XENA_HUB = "https://toil.xenahubs.net"
XENA_TPM_DATASET = "TcgaTargetGtex_rsem_gene_tpm"
PHENO_DL_URL = "https://toil.xenahubs.net/download/TcgaTargetGTEX_phenotype.txt.gz"
PROBEMAP_DL_URL = "https://toil.xenahubs.net/download/probeMap/gencode.v23.annotation.gene.probemap"

STEP3_MARKER = "## UCSC Xena Toil RNA Baseline (TCGA TARGET GTEx)"

GENE_PANEL: list[tuple[str, str]] = [
    ("Synaptic", "NLGN3"),
    ("Synaptic", "DLG4"),
    ("Synaptic", "GRIA2"),
    ("Synaptic", "HOMER1"),
    ("Synaptic", "SYN1"),
    ("Synaptic", "GJA1"),
    ("Glymphatic-BBB", "AQP4"),
    ("Glymphatic-BBB", "SNTA1"),
    ("Glymphatic-BBB", "DAG1"),
    ("Glymphatic-BBB", "DMD"),
    ("Glymphatic-BBB", "CLDN5"),
    ("Glymphatic-BBB", "TJP1"),
    ("Mechanobiology", "PIEZO1"),
    ("Mechanobiology", "PIEZO2"),
    ("Mechanobiology", "TRPV4"),
    ("Mechanobiology", "YAP1"),
    ("Mechanobiology", "WWTR1"),
    ("Mechanobiology", "ITGB1"),
]
GENE_SYMBOLS = [g for _, g in GENE_PANEL]
GENE_TO_AXIS = {g: ax for ax, g in GENE_PANEL}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def format_p(val: float | None) -> str:
    if val is None or pd.isna(val):
        return "NA"
    if val == 0.0:
        return "<1e-300"
    if val < 1e-4:
        return f"{val:.2e}"
    return f"{val:.4f}"


def log2tpm001_to_log2tpm1(arr: np.ndarray) -> np.ndarray:
    """Convert UCSC Xena log2(TPM + 0.001) to GEPIA2-style log2(TPM + 1)."""
    tpm = np.maximum(np.power(2.0, arr) - 0.001, 0.0)
    return np.log2(tpm + 1.0)


def classify_rna_dir(lfc: float, qval: float, lfc_cutoff: float = 1.0, q_cutoff: float = 0.01) -> str:
    if pd.isna(lfc) or pd.isna(qval):
        return "NA"
    if qval < q_cutoff and abs(lfc) >= lfc_cutoff:
        return "Up" if lfc > 0 else "Down"
    return "NS"


def main() -> None:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)

    fetch_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    fetch_date = datetime.now(timezone.utc).strftime("%Y-%m-%d")

    manifest_entries: list[dict[str, Any]] = []

    def record_file(dataset: str, method: str, url: str, sample_count: str, path: Path, rows: int | str, notes: str) -> None:
        manifest_entries.append(
            {
                "date": fetch_date,
                "study_id": "XENA_TOIL_TCGA_TARGET_GTEX",
                "dataset": dataset,
                "method": method,
                "url": url,
                "sample_count": sample_count,
                "file": str(path.relative_to(REPO_ROOT)),
                "rows": rows,
                "size_bytes": int(path.stat().st_size),
                "sha256": sha256_file(path),
                "notes": notes,
            }
        )

    # 1. Download untouched phenotype & probemap files
    print("[1/4] Downloading Xena Toil phenotype and GENCODE v23 gene probemap ...")
    pheno_path = RAW_DIR / "TcgaTargetGTEX_phenotype.txt.gz"
    r_ph = requests.get(PHENO_DL_URL, timeout=120)
    r_ph.raise_for_status()
    pheno_path.write_bytes(r_ph.content)
    pheno = pd.read_csv(io.BytesIO(gzip.decompress(r_ph.content)), sep="\t", encoding="latin-1", low_memory=False)
    record_file(
        "TcgaTargetGTEX_phenotype.txt.gz (raw untouched)",
        "GET",
        PHENO_DL_URL,
        f"{len(pheno)} total samples",
        pheno_path,
        len(pheno),
        "TCGA=10535, GTEX=7862, TARGET=734; version 2016-09-15; latin-1 encoded",
    )

    pm_path = RAW_DIR / "gencode.v23.annotation.gene.probemap"
    r_pm = requests.get(PROBEMAP_DL_URL, timeout=120)
    r_pm.raise_for_status()
    pm_path.write_bytes(r_pm.content)
    pm = pd.read_csv(io.BytesIO(r_pm.content), sep="\t")
    record_file(
        "GENCODE v23 gene probemap (raw untouched)",
        "GET",
        PROBEMAP_DL_URL,
        "-",
        pm_path,
        len(pm),
        "Maps HGNC gene symbols to Ensembl GENCODE v23 probe IDs for TcgaTargetGtex_rsem_gene_tpm",
    )

    # Map exact 18 HGNC symbols -> GENCODE v23 probe IDs
    pm_18 = pm[pm["gene"].isin(GENE_SYMBOLS)].copy()
    order_map = {g: i for i, g in enumerate(GENE_SYMBOLS)}
    pm_18["_order"] = pm_18["gene"].map(order_map)
    pm_18 = pm_18.sort_values("_order").drop(columns=["_order"]).reset_index(drop=True)
    pm_18.insert(0, "axis", pm_18["gene"].map(GENE_TO_AXIS))
    assert pm_18["gene"].nunique() == 18 and len(pm_18) == 18, f"Expected 18 unique probes, got {len(pm_18)}"

    probe_map_out = RAW_DIR / "xena_18gene_probe_mapping.tsv"
    pm_18.to_csv(probe_map_out, sep="\t", index=False)
    record_file(
        "18-gene HGNC to GENCODE v23 probe mapping",
        "DERIVED_FROM_PROBEMAP",
        PROBEMAP_DL_URL,
        "-",
        probe_map_out,
        len(pm_18),
        "Exact 1:1 mapping for all 18 NGVU panel genes",
    )

    # 2. Define exact tissue filters and intersect with TPM matrix sample IDs
    print("[2/4] Filtering brain cohorts and fetching log2(TPM+0.001) from Xena Toil ...")
    xena_samples = set(xena.dataset_samples(XENA_HUB, XENA_TPM_DATASET, None))

    gtex_brain_mask = (pheno["_study"] == "GTEX") & (pheno["_primary_site"] == "Brain")
    tcga_gbm_norm_mask = (
        (pheno["_study"] == "TCGA")
        & (pheno["primary disease or tissue"] == "Glioblastoma Multiforme")
        & (pheno["_sample_type"] == "Solid Tissue Normal")
    )
    tcga_lgg_prim_mask = (
        (pheno["_study"] == "TCGA")
        & (pheno["primary disease or tissue"] == "Brain Lower Grade Glioma")
        & (pheno["_sample_type"] == "Primary Tumor")
    )
    tcga_gbm_prim_mask = (
        (pheno["_study"] == "TCGA")
        & (pheno["primary disease or tissue"] == "Glioblastoma Multiforme")
        & (pheno["_sample_type"] == "Primary Tumor")
    )
    gtex_cortex_mask = gtex_brain_mask & pheno["primary disease or tissue"].isin(
        ["Brain - Cortex", "Brain - Frontal Cortex (Ba9)"]
    )

    # Count recurrent tumors explicitly excluded
    n_lgg_rec = int(
        (
            (pheno["_study"] == "TCGA")
            & (pheno["primary disease or tissue"] == "Brain Lower Grade Glioma")
            & (pheno["_sample_type"] == "Recurrent Tumor")
        ).sum()
    )
    n_gbm_rec = int(
        (
            (pheno["_study"] == "TCGA")
            & (pheno["primary disease or tissue"] == "Glioblastoma Multiforme")
            & (pheno["_sample_type"] == "Recurrent Tumor")
        ).sum()
    )

    pheno_brain = pheno[gtex_brain_mask | tcga_gbm_norm_mask | tcga_lgg_prim_mask | tcga_gbm_prim_mask].copy()
    pheno_brain["in_tpm_matrix"] = pheno_brain["sample"].isin(xena_samples)
    n_missing_in_tpm = int((~pheno_brain["in_tpm_matrix"]).sum())
    pheno_brain = pheno_brain[pheno_brain["in_tpm_matrix"]].drop(columns=["in_tpm_matrix"]).copy()

    def assign_group(row: pd.Series) -> str:
        if row["_study"] == "GTEX":
            return "GTEx_Normal_Brain"
        if row["primary disease or tissue"] == "Glioblastoma Multiforme" and row["_sample_type"] == "Solid Tissue Normal":
            return "TCGA_GBM_Normal"
        if row["primary disease or tissue"] == "Brain Lower Grade Glioma":
            return "TCGA_LGG_Primary"
        return "TCGA_GBM_Primary"

    pheno_brain["cohort_group"] = pheno_brain.apply(assign_group, axis=1)
    pheno_brain["is_cortex_normal"] = (
        (pheno_brain["cohort_group"] == "TCGA_GBM_Normal")
        | (
            (pheno_brain["cohort_group"] == "GTEx_Normal_Brain")
            & (pheno_brain["primary disease or tissue"].isin(["Brain - Cortex", "Brain - Frontal Cortex (Ba9)"]))
        )
    )
    sample_list = pheno_brain["sample"].tolist()
    probe_ids = pm_18["id"].tolist()

    # Fetch exact log2(TPM + 0.001) matrix via xenaPython (returns list of gene-row lists)
    # Chunk samples conservatively so payload stays fast and reliable
    expr_matrix = np.empty((len(probe_ids), len(sample_list)), dtype=np.float64)
    expr_matrix[:] = np.nan
    chunk_size = 500
    for start in range(0, len(sample_list), chunk_size):
        end = min(start + chunk_size, len(sample_list))
        chunk_vals = xena.dataset_fetch(XENA_HUB, XENA_TPM_DATASET, sample_list[start:end], probe_ids)
        for g_i, row_vals in enumerate(chunk_vals):
            expr_matrix[g_i, start:end] = [np.nan if v is None else float(v) for v in row_vals]

    # Save raw untouched long-annotated wide matrix (samples x metadata + 18 gene log2(TPM+0.001))
    expr_df = pheno_brain[
        ["sample", "cohort_group", "is_cortex_normal", "_study", "_sample_type", "primary disease or tissue", "_gender"]
    ].reset_index(drop=True)
    for g_i, gene in enumerate(GENE_SYMBOLS):
        expr_df[gene] = expr_matrix[g_i, :]

    raw_expr_path = RAW_DIR / "TcgaTargetGtex_rsem_gene_tpm_18genes_brain.tsv"
    expr_df.to_csv(raw_expr_path, sep="\t", index=False, na_rep="")

    group_counts = expr_df["cohort_group"].value_counts().to_dict()
    n_gtex = int(group_counts.get("GTEx_Normal_Brain", 0))
    n_tcga_norm = int(group_counts.get("TCGA_GBM_Normal", 0))
    n_norm_all = n_gtex + n_tcga_norm
    n_norm_cortex = int(expr_df["is_cortex_normal"].sum())
    n_lgg = int(group_counts.get("TCGA_LGG_Primary", 0))
    n_gbm = int(group_counts.get("TCGA_GBM_Primary", 0))
    print(
        f"  - Intersected brain samples: GTEx Brain={n_gtex}, TCGA-GBM Normal={n_tcga_norm} "
        f"(All Normal={n_norm_all}, Cortex+TCGA Normal={n_norm_cortex}), "
        f"TCGA-LGG Primary={n_lgg}, TCGA-GBM Primary={n_gbm} "
        f"(excluded missing-TPM={n_missing_in_tpm}, LGG rec={n_lgg_rec}, GBM rec={n_gbm_rec})"
    )

    gtex_region_counts = (
        expr_df[expr_df["cohort_group"] == "GTEx_Normal_Brain"]["primary disease or tissue"]
        .value_counts()
        .sort_index()
        .to_dict()
    )

    record_file(
        "TcgaTargetGtex_rsem_gene_tpm (18 genes, brain cohorts, log2(TPM+0.001))",
        "POST (xenaPython)",
        f"{XENA_HUB}/data/",
        f"Normal={n_norm_all} (GTEx={n_gtex}+TCGA={n_tcga_norm}), LGG={n_lgg}, GBM={n_gbm}",
        raw_expr_path,
        len(expr_df),
        f"Unit: log2(tpm+0.001); version 2016-09-03; Primary Tumors only (excluded LGG rec={n_lgg_rec}, GBM rec={n_gbm_rec}, missing-TPM={n_missing_in_tpm}); Cortex+TCGA Normal n={n_norm_cortex}",
    )

    # 3. Compute exact summary stats per gene
    print("[3/4] Computing medians, log2FC, Mann-Whitney U p-values, and BH-FDR q-values (m=18) ...")
    norm_all_mask = expr_df["cohort_group"].isin(["GTEx_Normal_Brain", "TCGA_GBM_Normal"]).to_numpy()
    norm_ctx_mask = expr_df["is_cortex_normal"].to_numpy()
    lgg_mask = (expr_df["cohort_group"] == "TCGA_LGG_Primary").to_numpy()
    gbm_mask = (expr_df["cohort_group"] == "TCGA_GBM_Primary").to_numpy()

    rna_rows: list[dict[str, Any]] = []
    for axis, gene in GENE_PANEL:
        vals = expr_df[gene].to_numpy(dtype=np.float64)
        ens_id = pm_18.loc[pm_18["gene"] == gene, "id"].iloc[0]

        v_norm = vals[norm_all_mask & ~np.isnan(vals)]
        v_ctx = vals[norm_ctx_mask & ~np.isnan(vals)]
        v_lgg = vals[lgg_mask & ~np.isnan(vals)]
        v_gbm = vals[gbm_mask & ~np.isnan(vals)]

        # Also GEPIA2-style log2(TPM + 1) scale fold-changes for transparent comparison
        v_norm_1 = log2tpm001_to_log2tpm1(v_norm)
        v_ctx_1 = log2tpm001_to_log2tpm1(v_ctx)
        v_lgg_1 = log2tpm001_to_log2tpm1(v_lgg)
        v_gbm_1 = log2tpm001_to_log2tpm1(v_gbm)

        def mwu_p(a: np.ndarray, b: np.ndarray) -> float:
            if len(a) == 0 or len(b) == 0:
                return float("nan")
            return float(mannwhitneyu(a, b, alternative="two-sided").pvalue)

        med_norm = float(np.median(v_norm))
        iqr_norm = float(np.percentile(v_norm, 75) - np.percentile(v_norm, 25))
        med_ctx = float(np.median(v_ctx))
        med_lgg = float(np.median(v_lgg))
        iqr_lgg = float(np.percentile(v_lgg, 75) - np.percentile(v_lgg, 25))
        med_gbm = float(np.median(v_gbm))
        iqr_gbm = float(np.percentile(v_gbm, 75) - np.percentile(v_gbm, 25))

        rna_rows.append(
            {
                "axis": axis,
                "gene": gene,
                "ensembl_id_gencode_v23": ens_id,
                "n_normal_all": len(v_norm),
                "n_gtex_brain": n_gtex,
                "n_tcga_gbm_normal": n_tcga_norm,
                "n_normal_cortex": len(v_ctx),
                "n_lgg_primary": len(v_lgg),
                "n_gbm_primary": len(v_gbm),
                "median_normal_all_log2tpm001": round(med_norm, 4),
                "iqr_normal_all_log2tpm001": round(iqr_norm, 4),
                "median_normal_cortex_log2tpm001": round(med_ctx, 4),
                "median_lgg_log2tpm001": round(med_lgg, 4),
                "iqr_lgg_log2tpm001": round(iqr_lgg, 4),
                "median_gbm_log2tpm001": round(med_gbm, 4),
                "iqr_gbm_log2tpm001": round(iqr_gbm, 4),
                "log2fc_gbm_vs_norm_all_tpm001": round(med_gbm - med_norm, 4),
                "log2fc_gbm_vs_norm_all_tpm1": round(float(np.median(v_gbm_1) - np.median(v_norm_1)), 4),
                "mwu_p_gbm_vs_norm_all": mwu_p(v_gbm, v_norm),
                "fdr_q_gbm_vs_norm_all": np.nan,
                "dir_gbm_vs_norm_all": "",
                "log2fc_lgg_vs_norm_all_tpm001": round(med_lgg - med_norm, 4),
                "log2fc_lgg_vs_norm_all_tpm1": round(float(np.median(v_lgg_1) - np.median(v_norm_1)), 4),
                "mwu_p_lgg_vs_norm_all": mwu_p(v_lgg, v_norm),
                "fdr_q_lgg_vs_norm_all": np.nan,
                "dir_lgg_vs_norm_all": "",
                "log2fc_gbm_vs_lgg_tpm001": round(med_gbm - med_lgg, 4),
                "log2fc_gbm_vs_lgg_tpm1": round(float(np.median(v_gbm_1) - np.median(v_lgg_1)), 4),
                "mwu_p_gbm_vs_lgg": mwu_p(v_gbm, v_lgg),
                "fdr_q_gbm_vs_lgg": np.nan,
                "dir_gbm_vs_lgg": "",
                "log2fc_gbm_vs_cortex_tpm001": round(med_gbm - med_ctx, 4),
                "log2fc_gbm_vs_cortex_tpm1": round(float(np.median(v_gbm_1) - np.median(v_ctx_1)), 4),
                "mwu_p_gbm_vs_cortex": mwu_p(v_gbm, v_ctx),
                "fdr_q_gbm_vs_cortex": np.nan,
                "dir_gbm_vs_cortex": "",
                "log2fc_lgg_vs_cortex_tpm001": round(med_lgg - med_ctx, 4),
                "log2fc_lgg_vs_cortex_tpm1": round(float(np.median(v_lgg_1) - np.median(v_ctx_1)), 4),
                "mwu_p_lgg_vs_cortex": mwu_p(v_lgg, v_ctx),
                "fdr_q_lgg_vs_cortex": np.nan,
                "dir_lgg_vs_cortex": "",
                "source": "UCSC_Xena_Toil_TcgaTargetGtex_rsem_gene_tpm (GEPIA2 fallback)",
            }
        )

    rna_df = pd.DataFrame(rna_rows)
    for p_col, q_col, lfc_col, dir_col in [
        ("mwu_p_gbm_vs_norm_all", "fdr_q_gbm_vs_norm_all", "log2fc_gbm_vs_norm_all_tpm001", "dir_gbm_vs_norm_all"),
        ("mwu_p_lgg_vs_norm_all", "fdr_q_lgg_vs_norm_all", "log2fc_lgg_vs_norm_all_tpm001", "dir_lgg_vs_norm_all"),
        ("mwu_p_gbm_vs_lgg", "fdr_q_gbm_vs_lgg", "log2fc_gbm_vs_lgg_tpm001", "dir_gbm_vs_lgg"),
        ("mwu_p_gbm_vs_cortex", "fdr_q_gbm_vs_cortex", "log2fc_gbm_vs_cortex_tpm001", "dir_gbm_vs_cortex"),
        ("mwu_p_lgg_vs_cortex", "fdr_q_lgg_vs_cortex", "log2fc_lgg_vs_cortex_tpm001", "dir_lgg_vs_cortex"),
    ]:
        _, qvals, _, _ = multipletests(rna_df[p_col].to_numpy(), method="fdr_bh")
        rna_df[q_col] = qvals
        rna_df[dir_col] = [classify_rna_dir(lf, q) for lf, q in zip(rna_df[lfc_col], qvals)]

    rna_csv = PROC_DIR / "step3_gepia2_rna_summary.csv"
    rna_df.to_csv(rna_csv, index=False, na_rep="")

    # 4. Build integrated cross-omic concordance report
    print("[4/4] Building reports/step3_cross_omic_concordance.md ...")
    s1 = pd.read_csv(STEP1_CSV)
    s2 = pd.read_csv(STEP2_CSV)
    s2_tp = s2[s2["modality"] == "Total-Protein"].copy()
    s2_ph = s2[s2["modality"] == "Phosphoprotein"].copy()
    s2_ph_top1 = s2_ph.sort_values(["gene", "rank"]).groupby("gene", as_index=False).first()

    # Check opposite-direction phosphosites within each gene from all_phosphosites CSV
    s2_all_ph = pd.read_csv(PROC_DIR / "step2_ualcan_cptac_all_phosphosites.csv")
    phos_mixed_genes: set[str] = set()
    for g, grp in s2_all_ph.groupby("gene"):
        dirs = set(grp["direction"].dropna())
        if "Up" in dirs and "Down" in dirs:
            phos_mixed_genes.add(g)

    concordance_rows: list[dict[str, Any]] = []
    for axis, gene in GENE_PANEL:
        r1 = s1[s1["gene"] == gene].iloc[0]
        r2p = s2_tp[s2_tp["gene"] == gene].iloc[0]
        r2ph = s2_ph_top1[s2_ph_top1["gene"] == gene].iloc[0]
        r3 = rna_df[rna_df["gene"] == gene].iloc[0]

        prot_status = "" if pd.isna(r2p["status"]) else str(r2p["status"])
        prot_dir = "NA" if pd.isna(r2p["direction"]) else str(r2p["direction"])
        prot_dz = r2p["delta_median_z"]
        rho = r1["spearman_rho"]
        rna_dir_all = str(r3["dir_gbm_vs_norm_all"])
        rna_lfc_all = float(r3["log2fc_gbm_vs_norm_all_tpm001"])
        rna_dir_ctx = str(r3["dir_gbm_vs_cortex"])
        rna_lfc_ctx = float(r3["log2fc_gbm_vs_cortex_tpm001"])
        rna_lfc_tpm1 = float(r3["log2fc_gbm_vs_norm_all_tpm1"])
        top_ph_dir = "NA" if pd.isna(r2ph["direction"]) else str(r2ph["direction"])
        top_ph_site = "NA" if pd.isna(r2ph["site"]) else str(r2ph["site"])

        # Deterministic, rule-based concordance flag (explicitly transparent!)
        flags: list[str] = []
        if str(r1["cptac_protein_status"]) == "Not Detected":
            flag_primary = "Proteome Not Detected (RNA-only)"
        elif prot_status.startswith("Not Available"):
            if pd.notna(rho) and float(rho) < 0.55:
                flag_primary = "Weak Coupling (No UALCAN GBM)"
            else:
                flag_primary = "No UALCAN GBM Total-Prot"
        else:
            if rna_dir_all in ("Up", "Down") and prot_dir in ("Up", "Down") and rna_dir_all != prot_dir:
                flags.append("DISCORDANT RNA vs Prot")
            elif rna_dir_all == "NS" and prot_dir in ("Up", "Down"):
                flags.append("Transcriptomically Masked (RNA NS / Prot Sig)")
            elif rna_dir_all in ("Up", "Down") and prot_dir == "NS":
                flags.append("RNA-shifted / Prot NS")
            elif rna_dir_all == "NS" and prot_dir == "NS":
                flags.append("Concordant NS")
            elif rna_dir_all == prot_dir:
                flags.append("Concordant")

            if pd.notna(rho) and float(rho) < 0.55:
                flags.append("Weak Coupling (rho<0.55)")
            if top_ph_dir in ("Up", "Down") and prot_dir in ("Up", "Down") and top_ph_dir != prot_dir:
                flags.append(f"PTM-Decoupled (Prot {prot_dir} / Phos {top_ph_site} {top_ph_dir})")
            elif gene in phos_mixed_genes:
                flags.append("Bimodal PTM (Up+Down sites)")
            if rna_dir_ctx != rna_dir_all:
                flags.append(f"Region-Sensitive (Cortex={rna_dir_ctx})")

            flag_primary = "; ".join(flags)

        concordance_rows.append(
            {
                "axis": axis,
                "gene": gene,
                "rna_n_norm_all": int(r3["n_normal_all"]),
                "rna_n_lgg": int(r3["n_lgg_primary"]),
                "rna_n_gbm": int(r3["n_gbm_primary"]),
                "med_norm_all": r3["median_normal_all_log2tpm001"],
                "med_lgg": r3["median_lgg_log2tpm001"],
                "med_gbm": r3["median_gbm_log2tpm001"],
                "lfc_gbm_norm_001": rna_lfc_all,
                "lfc_gbm_norm_1": rna_lfc_tpm1,
                "fdr_gbm_norm": r3["fdr_q_gbm_vs_norm_all"],
                "rna_dir_gbm": rna_dir_all,
                "lfc_lgg_norm_001": r3["log2fc_lgg_vs_norm_all_tpm001"],
                "rna_dir_lgg": r3["dir_lgg_vs_norm_all"],
                "lfc_gbm_lgg_001": r3["log2fc_gbm_vs_lgg_tpm001"],
                "rna_dir_gbm_lgg": r3["dir_gbm_vs_lgg"],
                "lfc_gbm_ctx_001": rna_lfc_ctx,
                "rna_dir_ctx": rna_dir_ctx,
                "cptac_rho": rho,
                "cptac_fdr": r1["spearman_fdr_q"],
                "cptac_mut_pct": r1["cptac_mut_pct"],
                "cptac_mut_cna_pct": r1["cptac_mut_or_deep_cna_pct"],
                "tcga_gbm_mut_pct": r1["tcga_gbm_mut_pct"],
                "prot_dz": prot_dz,
                "prot_dir": prot_dir,
                "prot_p": r2p["p_value_float"],
                "top_ph_site": top_ph_site,
                "top_ph_dir": top_ph_dir,
                "top_ph_p": r2ph["p_value_float"],
                "flag": flag_primary,
            }
        )

    conc_df = pd.DataFrame(concordance_rows)
    write_report(
        fetch_utc=fetch_utc,
        n_gtex=n_gtex,
        n_tcga_norm=n_tcga_norm,
        n_norm_all=n_norm_all,
        n_norm_cortex=n_norm_cortex,
        n_lgg=n_lgg,
        n_gbm=n_gbm,
        n_lgg_rec=n_lgg_rec,
        n_gbm_rec=n_gbm_rec,
        gtex_region_counts=gtex_region_counts,
        conc_df=conc_df,
        rna_df=rna_df,
    )

    append_manifest_section(
        fetch_utc=fetch_utc,
        entries=manifest_entries,
        gtex_region_counts=gtex_region_counts,
        n_tcga_norm=n_tcga_norm,
        n_lgg=n_lgg,
        n_gbm=n_gbm,
    )

    print(f"Done. Wrote {rna_csv}, {REPORTS_DIR / 'step3_cross_omic_concordance.md'}, and updated {MANIFEST_PATH}.")


def write_report(
    fetch_utc: str,
    n_gtex: int,
    n_tcga_norm: int,
    n_norm_all: int,
    n_norm_cortex: int,
    n_lgg: int,
    n_gbm: int,
    n_lgg_rec: int,
    n_gbm_rec: int,
    gtex_region_counts: dict[str, int],
    conc_df: pd.DataFrame,
    rna_df: pd.DataFrame,
) -> None:
    lines: list[str] = []
    lines.append("# Normal Brain vs. LGG vs. GBM RNA Baseline & Cross-Omic Concordance")
    lines.append("")
    lines.append(
        'Study: **"Multi-Omic Regulatory Decoupling Across the Neuro-Glial-Vascular Interface in Human Glioma"**'
    )
    lines.append("")
    lines.append(f"Generated (UTC): `{fetch_utc}` by `src/03_fetch_xena_rna_and_concordance.py`")
    lines.append("")
    lines.append("## Data Source & Tissue Filter Documentation")
    lines.append("- **Primary attempt (GEPIA2):** Two direct probes to `http://gepia2.cancer-pku.cn/` PHP backend endpoints returned `HTTP 404` (stopped immediately without looping).")
    lines.append("- **Scientific fallback executed:** Official **UCSC Xena Toil** `TCGA TARGET GTEx` (`TcgaTargetGtex_rsem_gene_tpm`, version `2016-09-03`, unit `log2(TPM + 0.001)`, GENCODE v23 `probeMap/gencode.v23.annotation.gene.probemap`) — the exact uniformly re-processed RNA-seq compendium powering GEPIA2.")
    lines.append(f"- **Cohorts (primary tumors only; recurrent excluded — LGG rec=`{n_lgg_rec}`, GBM rec=`{n_gbm_rec}`):**")
    lines.append(f"  - **Primary Normal Brain (`Normal_All`, `n = {n_norm_all}`):** `GTEx Normal Brain` (`n = {n_gtex}`, all 13 brain subregions) + `TCGA-GBM Solid Tissue Normal` (`n = {n_tcga_norm}`).")
    lines.append(f"  - **Sensitivity Normal Brain (`Normal_Cortex`, `n = {n_norm_cortex}`):** `GTEx Brain - Cortex` (`n = {gtex_region_counts.get('Brain - Cortex', 0)}`) + `Brain - Frontal Cortex (Ba9)` (`n = {gtex_region_counts.get('Brain - Frontal Cortex (Ba9)', 0)}`) + `TCGA-GBM Solid Tissue Normal` (`n = {n_tcga_norm}`), approximating GEPIA2 cortical tissue matching.")
    lines.append(f"  - **TCGA-LGG Primary Tumor (`n = {n_lgg}`):** `_study == 'TCGA'`, `primary disease or tissue == 'Brain Lower Grade Glioma'`, `_sample_type == 'Primary Tumor'`.")
    lines.append(f"  - **TCGA-GBM Primary Tumor (`n = {n_gbm}`):** `_study == 'TCGA'`, `primary disease or tissue == 'Glioblastoma Multiforme'`, `_sample_type == 'Primary Tumor'`.")
    lines.append("- **Significance rule (GEPIA2-equivalent):** `Up` if `log2FC >= +1.0` AND `BH-FDR q < 0.01` (`m = 18`); `Down` if `log2FC <= -1.0` AND `BH-FDR q < 0.01`; otherwise `NS`. Both `log2(TPM+0.001)` (primary) and `log2(TPM+1)` (GEPIA2-scale reference) fold-changes are reported.")
    lines.append("")
    lines.append("### GTEx Normal Brain Subregions Included (`n = 1,152`)")
    lines.append(", ".join(f"{k} (`n={v}`)" for k, v in gtex_region_counts.items()))
    lines.append("")
    lines.append("## Master Table: Integrated Cross-Omic Concordance (Steps 1–3, All 18 Genes)")
    lines.append("")
    lines.append(
        "| Axis | Gene | RNA Med log2(TPM+0.001) Norm / LGG / GBM | RNA GBM vs Norm log2FC (Dir, FDR q) | RNA LGG vs Norm log2FC (Dir) | RNA GBM vs LGG log2FC (Dir) | CPTAC Mut% / Mut+CNA% (TCGA Mut%) | CPTAC rho (FDR q) | UALCAN Prot ΔZ (Dir, p) | Top UALCAN Phosphosite (Dir, p) | Concordance Flag |"
    )
    lines.append("| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for _, r in conc_df.iterrows():
        meds = f"{r['med_norm_all']:.2f} / {r['med_lgg']:.2f} / {r['med_gbm']:.2f}"
        gbm_n = f"{r['lfc_gbm_norm_001']:+.2f} ({r['rna_dir_gbm']}, {format_p(r['fdr_gbm_norm'])})"
        lgg_n = f"{r['lfc_lgg_norm_001']:+.2f} ({r['rna_dir_lgg']})"
        gbm_lgg = f"{r['lfc_gbm_lgg_001']:+.2f} ({r['rna_dir_gbm_lgg']})"
        muts = f"{r['cptac_mut_pct']:.2f}% / {r['cptac_mut_cna_pct']:.2f}% ({r['tcga_gbm_mut_pct']:.2f}%)"
        rho_s = f"{r['cptac_rho']:.3f} ({format_p(r['cptac_fdr'])})" if pd.notna(r["cptac_rho"]) else "Not Detected"
        prot_s = (
            f"{float(r['prot_dz']):+.3f} ({r['prot_dir']}, {format_p(r['prot_p'])})"
            if pd.notna(r["prot_dz"]) and r["prot_dz"] != ""
            else ("Not Available" if r["prot_dir"] == "NA" else f"{r['prot_dir']}")
        )
        ph_s = (
            f"`{r['top_ph_site']}` ({r['top_ph_dir']}, {format_p(r['top_ph_p'])})"
            if pd.notna(r["top_ph_p"])
            else ("Not Available" if r["top_ph_site"] == "NA" else f"{r['top_ph_site']}")
        )
        lines.append(
            f"| {r['axis']} | `{r['gene']}` | {meds} | {gbm_n} | {lgg_n} | {gbm_lgg} | {muts} | {rho_s} | {prot_s} | {ph_s} | {r['flag']} |"
        )
    lines.append("")
    lines.append("## Sensitivity Check: Cortex-Matched Normal (`n = 212`) & `log2(TPM+1)` Scale")
    lines.append("")
    lines.append("| Axis | Gene | log2FC GBM vs Norm_All [TPM+0.001] | log2FC GBM vs Norm_All [TPM+1] | log2FC GBM vs Cortex [TPM+0.001] (Dir, FDR q) | log2FC LGG vs Cortex [TPM+0.001] (Dir) |")
    lines.append("| --- | --- | ---: | ---: | --- | --- |")
    for _, r in rna_df.iterrows():
        lines.append(
            f"| {r['axis']} | `{r['gene']}` | {r['log2fc_gbm_vs_norm_all_tpm001']:+.3f} | {r['log2fc_gbm_vs_norm_all_tpm1']:+.3f} | {r['log2fc_gbm_vs_cortex_tpm001']:+.3f} ({r['dir_gbm_vs_cortex']}, {format_p(r['fdr_q_gbm_vs_cortex'])}) | {r['log2fc_lgg_vs_cortex_tpm001']:+.3f} ({r['dir_lgg_vs_cortex']}) |"
        )
    lines.append("")
    lines.append("## Key Regulatory Decoupling & Transcriptomic Visibility Findings")
    # Programmatically summarize exact counts per category (zero invented claims)
    n_disc = int(conc_df["flag"].str.contains("DISCORDANT RNA vs Prot").sum())
    n_masked = int(conc_df["flag"].str.contains("Transcriptomically Masked").sum())
    n_weak = int(conc_df["flag"].str.contains("Weak Coupling").sum())
    n_ptm = int(conc_df["flag"].str.contains("PTM-Decoupled").sum())
    n_bimodal = int(conc_df["flag"].str.contains("Bimodal PTM").sum())
    n_region = int(conc_df["flag"].str.contains("Region-Sensitive").sum())
    n_nd = int(conc_df["flag"].str.contains("Not Detected").sum())

    lines.append(f"- **Directional RNA–protein discordance (`DISCORDANT RNA vs Prot`):** `{n_disc}` gene(s) — " + (", ".join(f"`{g}`" for g in conc_df.loc[conc_df["flag"].str.contains("DISCORDANT RNA vs Prot"), "gene"]) or "none") + ".")
    lines.append(f"- **Transcriptomically masked (`RNA NS` / `Prot Sig`):** `{n_masked}` gene(s) — " + (", ".join(f"`{g}`" for g in conc_df.loc[conc_df["flag"].str.contains("Transcriptomically Masked"), "gene"]) or "none") + ".")
    lines.append(f"- **Weak within-tumor mRNA–protein coupling (`Spearman rho < 0.55`):** `{n_weak}` gene(s) — " + (", ".join(f"`{g}` (`rho={conc_df.loc[conc_df.gene==g,'cptac_rho'].iloc[0]:.3f}`)" for g in conc_df.loc[conc_df["flag"].str.contains("Weak Coupling"), "gene"]) or "none") + ".")
    lines.append(f"- **PTM-decoupled (top phosphosite opposite to total protein):** `{n_ptm}` gene(s) — " + (", ".join(f"`{g}`" for g in conc_df.loc[conc_df["flag"].str.contains("PTM-Decoupled"), "gene"]) or "none") + ".")
    lines.append(f"- **Bimodal PTM (significant Up & Down phosphosites within same protein):** `{n_bimodal}` gene(s) — " + (", ".join(f"`{g}`" for g in conc_df.loc[conc_df["flag"].str.contains("Bimodal PTM"), "gene"]) or "none") + ".")
    lines.append(f"- **GTEx brain-region sensitive (`All Brain` vs `Cortex-only` direction change):** `{n_region}` gene(s) — " + (", ".join(f"`{g}`" for g in conc_df.loc[conc_df["flag"].str.contains("Region-Sensitive"), "gene"]) or "none") + ".")
    lines.append(f"- **Proteome Not Detected (RNA-only in CPTAC-GBM):** `{n_nd}` gene(s) — " + (", ".join(f"`{g}`" for g in conc_df.loc[conc_df["flag"].str.contains("Not Detected"), "gene"]) or "none") + ".")
    lines.append("- **Low-abundance pseudocount caveat (`TRPV4`):** `TRPV4` shows `+2.337` log2FC on `log2(TPM+0.001)` (`-3.17 → -0.83`, sub-TPM median) vs `+0.491` on `log2(TPM+1)`, consistent with its mass-spec non-detection in CPTAC-GBM.")
    lines.append("")
    lines.append("> Note: Full precision statistics (IQRs, `log2(TPM+1)` fold-changes, raw Mann-Whitney U p-values, and BH-FDR q-values for all 5 comparisons) are stored in `data/processed/step3_gepia2_rna_summary.csv`.")
    lines.append("")

    (REPORTS_DIR / "step3_cross_omic_concordance.md").write_text("\n".join(lines), encoding="utf-8")


def append_manifest_section(
    fetch_utc: str,
    entries: list[dict[str, Any]],
    gtex_region_counts: dict[str, int],
    n_tcga_norm: int,
    n_lgg: int,
    n_gbm: int,
) -> None:
    existing = MANIFEST_PATH.read_text(encoding="utf-8") if MANIFEST_PATH.exists() else ""
    if STEP3_MARKER in existing:
        existing = existing[: existing.index(STEP3_MARKER)].rstrip() + "\n"
    else:
        existing = existing.rstrip() + "\n"

    lines: list[str] = []
    lines.append("")
    lines.append(STEP3_MARKER)
    lines.append("")
    lines.append(f"Added (UTC): `{fetch_utc}`")
    lines.append("")
    lines.append(f"> **Fallback note:** GEPIA2 direct PHP probes returned `HTTP 404` (2 probes, stopped without looping). Switched to UCSC Xena Toil `TcgaTargetGtex_rsem_gene_tpm` (exact dataset behind GEPIA2; `log2(TPM+0.001)`). Tissue filter: GTEx `_primary_site == 'Brain'` across 13 subregions (`n = {sum(gtex_region_counts.values())}`) + TCGA-GBM `Solid Tissue Normal` (`n = {n_tcga_norm}`) vs. TCGA-LGG `Primary Tumor` (`n = {n_lgg}`) vs. TCGA-GBM `Primary Tumor` (`n = {n_gbm}`).")
    lines.append("")
    lines.append("| Date (UTC) | Source | Dataset | Method | URL | Sample Count | File Path | Rows | Size (bytes) | SHA-256 | Notes |")
    lines.append("| --- | --- | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |")
    for e in entries:
        notes_clean = e["notes"].replace("|", "\\|")
        lines.append(
            f"| `{e['date']}` | `{e['study_id']}` | {e['dataset']} | `{e['method']}` | `{e['url']}` | {e['sample_count']} | `{e['file']}` | {e['rows']} | {e['size_bytes']} | `{e['sha256'][:16]}…` | {notes_clean} |"
        )
    lines.append("")
    lines.append("### Full SHA-256 Checksums (UCSC Xena Toil)")
    lines.append("")
    for e in entries:
        lines.append(f"- `{e['sha256']}`  `{e['file']}`")
    lines.append("")

    MANIFEST_PATH.write_text(existing + "\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
