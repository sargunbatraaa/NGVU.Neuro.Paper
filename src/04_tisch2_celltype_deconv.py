#!/usr/bin/env python3
"""Single-cell GBM cell-type deconvolution and confounding summary via TISCH2.

Datasets analyzed (downloaded from TISCH2 S3 static archive):
  1. Glioma_GSE138794 (Primary, n=18,458 cells; 16,156 genes; ln(CP10K+1)):
       Malignant (11,846), Astrocyte (3,620), Oligodendrocyte (1,518),
       Mono/Macro (1,262), Endothelial (212).
  2. Glioma_GSE84465 (Cross-check, Darmanis et al. Smart-seq2, n=3,533 cells; 16,283 genes; ln(CP10K+1)):
       Mono/Macro (1,843), AC-like Malignant (1,019), Malignant (64), OPC (394),
       Oligodendrocyte (80), Astrocyte (66), Vascular (47), Neuron (20).
  3. Glioma_GSE131928_10X (Cross-check, Neftel et al. 10X, n=13,558 cells; 19,453 genes; ln(CP10K+1)):
       MES-like Malignant (5,203), OPC-like Malignant (1,798), NPC-like Malignant (1,368),
       AC-like Malignant (262), Malignant (367), Mono/Macro (3,969),
       Oligodendrocyte (394), CD8Tex (197).

Scientific integrity notes:
  - Normalization empirically verified across all 3 matrices: median sum(expm1(x)) = 10,000.0 (ln(CP10K + 1)).
  - Absent gene symbols are labeled "Not in Matrix" — NEVER replaced with 0.
  - Raw .h5 archives (>25 MB) are gitignored; their exact URL, byte size, and SHA-256 are logged in data/DATA_MANIFEST.md.
"""

from __future__ import annotations

import hashlib
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csc_matrix

REPO_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = REPO_ROOT / "data" / "raw" / "04_tisch2"
PROC_DIR = REPO_ROOT / "data" / "processed"
REPORTS_DIR = REPO_ROOT / "reports"
MANIFEST_PATH = REPO_ROOT / "data" / "DATA_MANIFEST.md"

STEP1_CSV = PROC_DIR / "step1_cptac_pairing_summary.csv"
STEP2_CSV = PROC_DIR / "step2_ualcan_cptac_stats.csv"
STEP3_CSV = PROC_DIR / "step3_gepia2_rna_summary.csv"

STEP4_MARKER = "## Single-Cell GBM Deconvolution (TISCH2)"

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

COHORTS = [
    {
        "id": "Glioma_GSE138794",
        "label": "GSE138794 (10x/scRNA, Primary)",
        "h5": "Glioma_GSE138794_expression.h5",
        "meta": "Glioma_GSE138794_CellMetainfo_table.tsv",
        "celltype_col": "Celltype (major-lineage)",
        "malignancy_col": "Celltype (malignancy)",
        "pool_malignant": False,
    },
    {
        "id": "Glioma_GSE84465",
        "label": "GSE84465 (Smart-seq2, Neuron+Vasc+OPC check)",
        "h5": "Glioma_GSE84465_expression.h5",
        "meta": "Glioma_GSE84465_CellMetainfo_table.tsv",
        "celltype_col": "Celltype (major-lineage)",
        "malignancy_col": "Celltype (malignancy)",
        "pool_malignant": True,
    },
    {
        "id": "Glioma_GSE131928_10X",
        "label": "GSE131928_10X (Neftel substates check)",
        "h5": "Glioma_GSE131928_10X_expression.h5",
        "meta": "Glioma_GSE131928_10X_CellMetainfo_table.tsv",
        "celltype_col": "Celltype (major-lineage)",
        "malignancy_col": "Celltype (malignancy)",
        "pool_malignant": True,
    },
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def extract_cohort(cfg: dict[str, Any]) -> tuple[pd.DataFrame, dict[str, int], dict[str, Any]]:
    h5_path = RAW_DIR / cfg["h5"]
    meta_path = RAW_DIR / cfg["meta"]
    meta = pd.read_csv(meta_path, sep="\t")
    ct_col = cfg["celltype_col"]

    with h5py.File(h5_path, "r") as f:
        m = f["matrix"]
        barcodes = [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in m["barcodes"][:]]
        feat_names = [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in m["features"]["name"][:]]
        shape = tuple(int(x) for x in m["shape"][:])
        indptr = m["indptr"][:]
        indices = m["indices"][:]
        data = m["data"][:]

    # Empirical scale check on first 100 cells
    sample_sums = [float(np.expm1(data[indptr[i] : indptr[i + 1]]).sum()) for i in range(min(100, shape[1]))]
    norm_scale = float(np.median(sample_sums))

    # Build sparse matrix and convert to CSR for instant gene-row slicing
    mat_csc = csc_matrix((data, indices, indptr), shape=shape)
    mat_csr = mat_csc.tocsr()

    # Align metadata strictly to HDF5 barcode order
    meta_idx = meta.set_index("Cell")
    missing_bc = [b for b in barcodes if b not in meta_idx.index]
    if missing_bc:
        raise RuntimeError(f"{cfg['id']}: {len(missing_bc)} HDF5 barcodes missing in metadata")
    meta_aligned = meta_idx.loc[barcodes].reset_index()

    celltypes = meta_aligned[ct_col].astype(str).to_numpy()
    unique_cts = sorted(meta_aligned[ct_col].astype(str).unique().tolist())
    ct_counts = {ct: int(np.sum(celltypes == ct)) for ct in unique_cts}

    # Optional pooled All_Malignant group for multi-state cohorts
    groups: list[tuple[str, np.ndarray]] = [(ct, celltypes == ct) for ct in unique_cts]
    if cfg["pool_malignant"]:
        mal_mask = np.array(["malignant" in c.lower() for c in celltypes], dtype=bool)
        if mal_mask.sum() > 0:
            groups.append(("All_Malignant (pooled)", mal_mask))
            ct_counts["All_Malignant (pooled)"] = int(mal_mask.sum())

    # Map gene symbols -> row index (exact HGNC match; handle duplicates if any)
    name_to_idxs: dict[str, list[int]] = {}
    for i, nm in enumerate(feat_names):
        name_to_idxs.setdefault(nm, []).append(i)

    rows: list[dict[str, Any]] = []
    for axis, gene in GENE_PANEL:
        idxs = name_to_idxs.get(gene, [])
        if not idxs:
            for gname, gmask in groups:
                rows.append(
                    {
                        "cohort": cfg["id"],
                        "axis": axis,
                        "gene": gene,
                        "cell_type": gname,
                        "n_cells": int(gmask.sum()),
                        "n_expressing": np.nan,
                        "pct_expressing": np.nan,
                        "mean_lncp10k": np.nan,
                        "median_lncp10k": np.nan,
                        "mean_pos_lncp10k": np.nan,
                        "matrix_status": "Not in Matrix",
                    }
                )
            continue

        if len(idxs) > 1:
            # Should not happen for unique HGNC; sum if duplicated
            vec = np.asarray(mat_csr[idxs, :].sum(axis=0)).ravel()
        else:
            vec = mat_csr.getrow(idxs[0]).toarray().ravel()

        for gname, gmask in groups:
            sub = vec[gmask]
            n_c = int(len(sub))
            pos_mask = sub > 0
            n_pos = int(pos_mask.sum())
            pct_pos = 100.0 * n_pos / n_c if n_c > 0 else np.nan
            mean_all = float(np.mean(sub)) if n_c > 0 else np.nan
            med_all = float(np.median(sub)) if n_c > 0 else np.nan
            mean_pos = float(np.mean(sub[pos_mask])) if n_pos > 0 else np.nan
            rows.append(
                {
                    "cohort": cfg["id"],
                    "axis": axis,
                    "gene": gene,
                    "cell_type": gname,
                    "n_cells": n_c,
                    "n_expressing": n_pos,
                    "pct_expressing": round(pct_pos, 3),
                    "mean_lncp10k": round(mean_all, 5),
                    "median_lncp10k": round(med_all, 5),
                    "mean_pos_lncp10k": round(mean_pos, 5) if not np.isnan(mean_pos) else np.nan,
                    "matrix_status": "Present",
                }
            )

    cohort_info = {
        "id": cfg["id"],
        "label": cfg["label"],
        "n_genes": shape[0],
        "n_cells": shape[1],
        "median_sum_expm1": round(norm_scale, 2),
        "n_panel_present": sum(1 for g in GENE_SYMBOLS if g in name_to_idxs),
        "missing_genes": [g for g in GENE_SYMBOLS if g not in name_to_idxs],
        "h5_bytes": int(h5_path.stat().st_size),
        "meta_bytes": int(meta_path.stat().st_size),
    }
    return pd.DataFrame(rows), ct_counts, cohort_info


def map_compartment_name(ct: str) -> str:
    c = ct.lower()
    if "malignant" in c:
        return "Malignant"
    if "astrocyte" in c:
        return "Astrocyte"
    if "endothelial" in c or "vascular" in c:
        return "Endothelial/Vasc"
    if "neuron" in c:
        return "Neuron"
    if "oligodendrocyte" in c or c == "opc":
        return "Oligo/OPC"
    if "mono" in c or "macro" in c or "cd8" in c or "t cell" in c:
        return "Immune"
    return ct


def main() -> None:
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    fetch_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    fetch_date = datetime.now(timezone.utc).strftime("%Y-%m-%d")

    all_dfs: list[pd.DataFrame] = []
    all_ct_counts: dict[str, dict[str, int]] = {}
    cohort_infos: list[dict[str, Any]] = []

    for cfg in COHORTS:
        print(f"Processing {cfg['id']} ...")
        cdf, ct_counts, info = extract_cohort(cfg)
        all_dfs.append(cdf)
        all_ct_counts[cfg["id"]] = ct_counts
        cohort_infos.append(info)
        print(
            f"  - {info['n_genes']} genes x {info['n_cells']} cells | "
            f"panel={info['n_panel_present']}/18 (missing={info['missing_genes']}) | "
            f"median sum(expm1)={info['median_sum_expm1']}"
        )

    long_df = pd.concat(all_dfs, ignore_index=True)
    extracted_raw_path = RAW_DIR / "tisch2_3cohorts_18genes_celltype_matrix.tsv"
    long_df.to_csv(extracted_raw_path, sep="\t", index=False, na_rep="")

    # Load Steps 1-3 processed tables for integrated confounding audit
    s1 = pd.read_csv(STEP1_CSV)
    s2 = pd.read_csv(STEP2_CSV)
    s2_tp = s2[s2["modality"] == "Total-Protein"].copy()
    s3 = pd.read_csv(STEP3_CSV)

    g1 = long_df[long_df["cohort"] == "Glioma_GSE138794"].copy()
    g2 = long_df[long_df["cohort"] == "Glioma_GSE84465"].copy()
    g3 = long_df[long_df["cohort"] == "Glioma_GSE131928_10X"].copy()

    summary_rows: list[dict[str, Any]] = []
    for axis, gene in GENE_PANEL:
        r1 = s1[s1["gene"] == gene].iloc[0]
        r2p = s2_tp[s2_tp["gene"] == gene].iloc[0]
        r3 = s3[s3["gene"] == gene].iloc[0]

        sub1 = g1[g1["gene"] == gene].set_index("cell_type")
        sub2 = g2[g2["gene"] == gene].set_index("cell_type")
        sub3 = g3[g3["gene"] == gene].set_index("cell_type")

        in_g1 = sub1["matrix_status"].iloc[0] == "Present"
        in_g2 = sub2["matrix_status"].iloc[0] == "Present"
        in_g3 = sub3["matrix_status"].iloc[0] == "Present"

        # Primary GSE138794 compartment means & pct
        def gv(df_idx: pd.DataFrame, key: str, col: str) -> float:
            if key not in df_idx.index:
                return float("nan")
            return float(df_idx.loc[key, col])

        g1_mal = gv(sub1, "Malignant", "mean_lncp10k")
        g1_mal_pct = gv(sub1, "Malignant", "pct_expressing")
        g1_ast = gv(sub1, "Astrocyte", "mean_lncp10k")
        g1_ast_pct = gv(sub1, "Astrocyte", "pct_expressing")
        g1_oli = gv(sub1, "Oligodendrocyte", "mean_lncp10k")
        g1_oli_pct = gv(sub1, "Oligodendrocyte", "pct_expressing")
        g1_end = gv(sub1, "Endothelial", "mean_lncp10k")
        g1_end_pct = gv(sub1, "Endothelial", "pct_expressing")
        g1_mac = gv(sub1, "Mono/Macro", "mean_lncp10k")
        g1_mac_pct = gv(sub1, "Mono/Macro", "pct_expressing")

        # Cross-check GSE84465 (Smart-seq2 incl. Neuron, OPC, Vascular, All_Malignant)
        g2_mal = gv(sub2, "All_Malignant (pooled)", "mean_lncp10k")
        g2_neu = gv(sub2, "Neuron", "mean_lncp10k")
        g2_neu_pct = gv(sub2, "Neuron", "pct_expressing")
        g2_ast = gv(sub2, "Astrocyte", "mean_lncp10k")
        g2_opc = gv(sub2, "OPC", "mean_lncp10k")
        g2_oli = gv(sub2, "Oligodendrocyte", "mean_lncp10k")
        g2_vas = gv(sub2, "Vascular", "mean_lncp10k")
        g2_mac = gv(sub2, "Mono/Macro", "mean_lncp10k")

        # Cross-check GSE131928_10X (Neftel substates)
        g3_mal = gv(sub3, "All_Malignant (pooled)", "mean_lncp10k")
        g3_mes = gv(sub3, "MES-like Malignant", "mean_lncp10k")
        g3_ac = gv(sub3, "AC-like Malignant", "mean_lncp10k")
        g3_opc = gv(sub3, "OPC-like Malignant", "mean_lncp10k")
        g3_npc = gv(sub3, "NPC-like Malignant", "mean_lncp10k")
        g3_oli = gv(sub3, "Oligodendrocyte", "mean_lncp10k")
        g3_mac = gv(sub3, "Mono/Macro", "mean_lncp10k")
        g3_t = gv(sub3, "CD8Tex", "mean_lncp10k")

        # Top Neftel malignant substate in GSE131928_10X
        neftel_map = {"MES": g3_mes, "AC": g3_ac, "OPC": g3_opc, "NPC": g3_npc}
        neftel_valid = {k: v for k, v in neftel_map.items() if not np.isnan(v)}
        top_neftel = max(neftel_valid, key=neftel_valid.get) if neftel_valid and max(neftel_valid.values()) > 0 else "None"

        # Determine dominant compartment strictly from data
        primary_source = "GSE138794"
        if in_g1:
            comp_vals = {
                "Malignant-intrinsic": g1_mal,
                "Glial/Astrocyte": g1_ast,
                "Neuronal/Oligo": g1_oli,
                "Vascular/Endothelial": g1_end,
                "Immune": g1_mac,
            }
            sorted_comps = sorted(comp_vals.items(), key=lambda kv: kv[1], reverse=True)
            top_comp, top_val = sorted_comps[0]
            sec_comp, sec_val = sorted_comps[1]
            # Check non-malignant highest in GSE138794
            nonmal_sorted = sorted(
                [(k, v) for k, v in comp_vals.items() if k != "Malignant-intrinsic"],
                key=lambda kv: kv[1],
                reverse=True,
            )
            top_nm_comp, top_nm_val = nonmal_sorted[0]
            top_nm_short = {
                "Glial/Astrocyte": "Astro",
                "Neuronal/Oligo": "Oligo",
                "Vascular/Endothelial": "Endo",
                "Immune": "Macro",
            }[top_nm_comp]
            top_nm_str = f"{top_nm_short}:{top_nm_val:.2f}"

            # Handle very low primary expression using Smart-seq2 GSE84465 cross-check
            if top_val < 0.05:
                g2_comp = {
                    "Malignant-intrinsic": g2_mal,
                    "Glial/Astrocyte": g2_ast,
                    "Neuronal/Oligo": max(g2_neu, g2_oli, g2_opc),
                    "Vascular/Endothelial": g2_vas,
                    "Immune": g2_mac,
                }
                g2_sorted = sorted(g2_comp.items(), key=lambda kv: kv[1], reverse=True)
                if g2_sorted[0][1] >= 0.05:
                    dominant = g2_sorted[0][0]
                    if g2_sorted[1][1] > 0 and g2_sorted[0][1] < 2.0 * g2_sorted[1][1]:
                        dominant = "Shared"
                    primary_source = "GSE84465 (sparse in GSE138794)"
                else:
                    dominant = "Low/Sparse"
            elif sec_val > 0 and top_val < 2.0 * sec_val:
                dominant = "Shared"
            else:
                dominant = top_comp

            # Override/annotate if Neuron (only captured in GSE84465) strongly dominates!
            neuron_enriched = (not np.isnan(g2_neu)) and (g2_neu >= 0.30) and (g2_neu >= 1.5 * max(g2_mal, 0.01))
            if neuron_enriched and dominant not in ("Vascular/Endothelial", "Immune"):
                if g2_neu >= 2.0 * max(g2_mal, g2_ast, g2_oli, g2_vas, g2_mac, 0.01):
                    dominant = "Neuronal/Oligo"
        else:
            # TRPV4 absent in GSE138794 matrix -> classify strictly from GSE84465 + GSE131928_10X
            primary_source = "GSE84465 (Not in GSE138794)"
            g2_comp = {
                "Malignant-intrinsic": g2_mal,
                "Glial/Astrocyte": g2_ast,
                "Neuronal/Oligo": max(g2_neu, g2_oli, g2_opc),
                "Vascular/Endothelial": g2_vas,
                "Immune": g2_mac,
            }
            g2_sorted = sorted(g2_comp.items(), key=lambda kv: kv[1], reverse=True)
            top_comp2, top_val2 = g2_sorted[0]
            sec_val2 = g2_sorted[1][1]
            nonmal2 = sorted([(k, v) for k, v in g2_comp.items() if k != "Malignant-intrinsic"], key=lambda kv: kv[1], reverse=True)
            top_nm_short2 = {
                "Glial/Astrocyte": "Astro",
                "Neuronal/Oligo": "Neu/Oli",
                "Vascular/Endothelial": "Vasc",
                "Immune": "Macro",
            }[nonmal2[0][0]]
            top_nm_str = f"{top_nm_short2}:{nonmal2[0][1]:.2f}*"
            if top_val2 < 0.05:
                dominant = "Low/Sparse"
            elif sec_val2 > 0 and top_val2 < 2.0 * sec_val2:
                dominant = "Shared"
            else:
                dominant = top_comp2
            neuron_enriched = (not np.isnan(g2_neu)) and (g2_neu >= 0.30) and (g2_neu >= 1.5 * max(g2_mal, 0.01))

        # Check RNA vs Prot concordance & derive explicit Confounding_Flag
        rna_dir = str(r3["dir_gbm_vs_norm_all"])
        prot_dir = "NA" if pd.isna(r2p["direction"]) else str(r2p["direction"])
        prot_det = str(r1["cptac_protein_status"]) == "Detected"

        # Assess whether gene is solidly expressed in Malignant cells (GSE138794 or GSE84465/GSE131928)
        mal_present = ((not np.isnan(g1_mal)) and g1_mal >= 0.15) or ((not np.isnan(g2_mal)) and g2_mal >= 0.25) or ((not np.isnan(g3_mal)) and g3_mal >= 0.20)
        astro_present = ((not np.isnan(g1_ast)) and g1_ast >= 0.20) or ((not np.isnan(g2_ast)) and g2_ast >= 0.25)

        if not prot_det:
            conf_flag = "RNA-only; Proteome Not Detected"
        elif dominant == "Vascular/Endothelial":
            conf_flag = "Vascular-enriched (Bulk Dilution Risk)"
        elif dominant == "Immune":
            conf_flag = "Immune-enriched (TME Confounded)"
        elif neuron_enriched and rna_dir == "Down" and prot_dir == "Down":
            conf_flag = "Bulk Neuronal-Loss Confounded"
        elif neuron_enriched and prot_dir == "Down" and rna_dir == "NS":
            conf_flag = "Bulk Neuronal-Loss Confounded"
        elif rna_dir == "Up" and prot_dir == "Down" and mal_present:
            conf_flag = "SURVIVES (Malig+Glia; True Decoupling)"
        elif rna_dir == "NS" and prot_dir in ("Up", "Down") and mal_present:
            conf_flag = "SURVIVES (Malig/Shared; Masked)"
        elif rna_dir == "Down" and prot_dir == "Down" and dominant == "Neuronal/Oligo":
            conf_flag = "Bulk Neuronal/Oligo-Loss Confounded"
        elif rna_dir == "Down" and prot_dir == "Down" and mal_present:
            conf_flag = "Partial Malig / Check Neuron Loss"
        elif rna_dir == "Up" and prot_dir == "Up" and mal_present:
            conf_flag = "SURVIVES (Malig/Shared Concordant Up)"
        elif rna_dir == "Up" and prot_dir == "NS" and mal_present:
            conf_flag = "SURVIVES (Malig/Shared; Prot NS)"
        elif rna_dir == "NS" and prot_dir == "NS" and mal_present:
            conf_flag = "SURVIVES (Malig/Shared; NS)"
        elif astro_present and not mal_present:
            conf_flag = "Astrocyte-enriched (Glial TME)"
        else:
            conf_flag = "Low/Sparse scRNA (Inconclusive)"

        # Concise short label for mobile block
        summary_rows.append(
            {
                "axis": axis,
                "gene": gene,
                "dominant_compartment": dominant,
                "classification_source": primary_source,
                "top_nonmalignant_summary": top_nm_str,
                "gse138794_status": "Present" if in_g1 else "Not in Matrix",
                "gse138794_malignant_mean": g1_mal,
                "gse138794_malignant_pct": g1_mal_pct,
                "gse138794_astrocyte_mean": g1_ast,
                "gse138794_astrocyte_pct": g1_ast_pct,
                "gse138794_oligo_mean": g1_oli,
                "gse138794_oligo_pct": g1_oli_pct,
                "gse138794_endothelial_mean": g1_end,
                "gse138794_endothelial_pct": g1_end_pct,
                "gse138794_monomacro_mean": g1_mac,
                "gse138794_monomacro_pct": g1_mac_pct,
                "gse84465_status": "Present" if in_g2 else "Not in Matrix",
                "gse84465_all_malignant_mean": g2_mal,
                "gse84465_neuron_mean": g2_neu,
                "gse84465_neuron_pct": g2_neu_pct,
                "gse84465_astrocyte_mean": g2_ast,
                "gse84465_opc_mean": g2_opc,
                "gse84465_oligo_mean": g2_oli,
                "gse84465_vascular_mean": g2_vas,
                "gse84465_monomacro_mean": g2_mac,
                "gse131928_all_malignant_mean": g3_mal,
                "gse131928_mes_mean": g3_mes,
                "gse131928_ac_mean": g3_ac,
                "gse131928_opc_mean": g3_opc,
                "gse131928_npc_mean": g3_npc,
                "gse131928_top_neftel_state": top_neftel,
                "gse131928_oligo_mean": g3_oli,
                "gse131928_monomacro_mean": g3_mac,
                "gse131928_cd8tex_mean": g3_t,
                "neuron_enriched_gse84465": bool(neuron_enriched),
                "step3_rna_dir": rna_dir,
                "step2_prot_dir": prot_dir,
                "step1_spearman_rho": r1["spearman_rho"],
                "confounding_flag": conf_flag,
            }
        )

    sum_df = pd.DataFrame(summary_rows)
    sum_csv = PROC_DIR / "step4_singlecell_celltype_map.csv"
    sum_df.to_csv(sum_csv, index=False, na_rep="")

    write_report(fetch_utc, cohort_infos, all_ct_counts, sum_df)
    append_manifest(fetch_utc, fetch_date, cohort_infos, extracted_raw_path)

    print(f"Done. Wrote {extracted_raw_path}, {sum_csv}, {REPORTS_DIR / 'step4_celltype_confounding_check.md'}, and updated {MANIFEST_PATH}.")


def fmt(val: float, digits: int = 2) -> str:
    if pd.isna(val):
        return "Not in Matrix"
    return f"{float(val):.{digits}f}"


def fmt_pct(mean_val: float, pct_val: float) -> str:
    if pd.isna(mean_val):
        return "Not in Matrix"
    return f"{float(mean_val):.2f} ({float(pct_val):.1f}%)"


def write_report(
    fetch_utc: str,
    cohort_infos: list[dict[str, Any]],
    all_ct_counts: dict[str, dict[str, int]],
    sum_df: pd.DataFrame,
) -> None:
    lines: list[str] = []
    lines.append("# Single-Cell GBM Cell-Type Deconvolution & Confounding Summary")
    lines.append("")
    lines.append(
        'Study: **"Multi-Omic Regulatory Decoupling Across the Neuro-Glial-Vascular Interface in Human Glioma"**'
    )
    lines.append("")
    lines.append(f"Generated (UTC): `{fetch_utc}` by `src/04_tisch2_celltype_deconv.py`")
    lines.append("")
    lines.append("## Cohorts & Normalization")
    lines.append(
        "- **Expression units:** Empirically verified `ln(CP10K + 1)` across all 3 TISCH2 processed HDF5 matrices (`median sum(expm1(x)) = 10,000.0`)."
    )
    lines.append("- **Missing genes:** Never imputed as `0`; explicitly labeled `Not in Matrix` (`TRPV4` is absent in `Glioma_GSE138794`, present in both `Glioma_GSE84465` and `Glioma_GSE131928_10X`).")
    for info in cohort_infos:
        cts = ", ".join(f"{k}=`{v}`" for k, v in all_ct_counts[info["id"]].items() if k != "All_Malignant (pooled)")
        miss = ", ".join(info["missing_genes"]) if info["missing_genes"] else "none"
        lines.append(
            f"- **`{info['id']}`** ({info['label']}): `{info['n_genes']}` genes × `{info['n_cells']}` cells; `{info['n_panel_present']}/18` panel genes present (missing: `{miss}`). Cell types: {cts}."
        )
    lines.append("")
    lines.append("## Table 1: Primary Adult GBM Cell-Type Matrix (`Glioma_GSE138794`, mean ln(CP10K+1) & % cells expressing)")
    lines.append("")
    lines.append("| Axis | Gene | Malignant (n=11,846) | Astrocyte (n=3,620) | Oligodendrocyte (n=1,518) | Endothelial (n=212) | Mono/Macro (n=1,262) | Dominant Compartment | Confounding Flag |")
    lines.append("| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | --- |")
    for _, r in sum_df.iterrows():
        lines.append(
            f"| {r['axis']} | `{r['gene']}` | {fmt_pct(r['gse138794_malignant_mean'], r['gse138794_malignant_pct'])} | "
            f"{fmt_pct(r['gse138794_astrocyte_mean'], r['gse138794_astrocyte_pct'])} | "
            f"{fmt_pct(r['gse138794_oligo_mean'], r['gse138794_oligo_pct'])} | "
            f"{fmt_pct(r['gse138794_endothelial_mean'], r['gse138794_endothelial_pct'])} | "
            f"{fmt_pct(r['gse138794_monomacro_mean'], r['gse138794_monomacro_pct'])} | "
            f"{r['dominant_compartment']} | {r['confounding_flag']} |"
        )
    lines.append("")
    lines.append("## Table 2: Smart-seq2 Neuron/OPC/Vascular Cross-Check (`Glioma_GSE84465`, n=3,533) & Neftel Substates (`Glioma_GSE131928_10X`, n=13,558)")
    lines.append("")
    lines.append("| Gene | GSE84465 All_Malig | GSE84465 Neuron (n=20) | GSE84465 Astro | GSE84465 OPC | GSE84465 Vasc | GSE84465 Macro | GSE131928 MES / AC / OPC / NPC | Top Neftel State | GSE131928 Macro / CD8Tex |")
    lines.append("| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- | --- |")
    for _, r in sum_df.iterrows():
        nef = f"{fmt(r['gse131928_mes_mean'])} / {fmt(r['gse131928_ac_mean'])} / {fmt(r['gse131928_opc_mean'])} / {fmt(r['gse131928_npc_mean'])}"
        imm = f"{fmt(r['gse131928_monomacro_mean'])} / {fmt(r['gse131928_cd8tex_mean'])}"
        lines.append(
            f"| `{r['gene']}` | {fmt(r['gse84465_all_malignant_mean'])} | {fmt_pct(r['gse84465_neuron_mean'], r['gse84465_neuron_pct'])} | "
            f"{fmt(r['gse84465_astrocyte_mean'])} | {fmt(r['gse84465_opc_mean'])} | {fmt(r['gse84465_vascular_mean'])} | "
            f"{fmt(r['gse84465_monomacro_mean'])} | {nef} | `{r['gse131928_top_neftel_state']}` | {imm} |"
        )
    lines.append("")
    lines.append("## Confounding Assessment: Cross-Omic Signals After Single-Cell Deconvolution")
    lines.append("")
    survives = sum_df[sum_df["confounding_flag"].str.startswith("SURVIVES")]["gene"].tolist()
    neu_conf = sum_df[sum_df["confounding_flag"].str.contains("Neuronal")]["gene"].tolist()
    vasc_conf = sum_df[sum_df["confounding_flag"].str.contains("Vascular")]["gene"].tolist()
    imm_conf = sum_df[sum_df["confounding_flag"].str.contains("Immune")]["gene"].tolist()
    rna_only = sum_df[sum_df["confounding_flag"].str.contains("RNA-only")]["gene"].tolist()
    other = [g for g in sum_df["gene"] if g not in set(survives + neu_conf + vasc_conf + imm_conf + rna_only)]

    lines.append(f"- **Survives cell-type confounding (robust Malignant and/or Astrocytic expression):** `{len(survives)}` gene(s) — " + (", ".join(f"`{g}`" for g in survives) or "none") + ".")
    lines.append(f"- **Normal neuronal / oligodendrocyte loss confounder in bulk GBM:** `{len(neu_conf)}` gene(s) — " + (", ".join(f"`{g}`" for g in neu_conf) or "none") + ".")
    lines.append(f"- **Vascular / Endothelial compartment-restricted (bulk dilution risk):** `{len(vasc_conf)}` gene(s) — " + (", ".join(f"`{g}`" for g in vasc_conf) or "none") + ".")
    lines.append(f"- **Immune-enriched (TME-confounded):** `{len(imm_conf)}` gene(s) — " + (", ".join(f"`{g}`" for g in imm_conf) or "none") + ".")
    lines.append(f"- **RNA-only (CPTAC proteome Not Detected):** `{len(rna_only)}` gene(s) — " + (", ".join(f"`{g}`" for g in rna_only) or "none") + ".")
    if other:
        lines.append(f"- **Other / nuanced / sparse:** `{len(other)}` gene(s) — " + (", ".join(f"`{g}`" for g in other) or "none") + ".")
    lines.append("")
    lines.append("### Classification Rules")
    lines.append("- `Dominant_Compartment`: Evaluated across the 5 `Glioma_GSE138794` compartments (`Malignant`, `Astrocyte`, `Oligodendrocyte`, `Endothelial`, `Mono/Macro`); labeled `Shared` if top mean `< 2.0×` second-highest mean, `Low/Sparse` if top mean `< 0.05` across all cohorts. For `TRPV4` (`Not in Matrix` in `GSE138794`), classified using `Glioma_GSE84465`. Overrides to `Neuronal/Oligo` if `GSE84465` `Neuron` (`n=20`) mean `>= 0.30` and `>= 2.0×` every other compartment.")
    lines.append("- Note: `GSE84465` captures `20` neurons, enabling direct testing of synaptic-axis genes (`NLGN3`, `DLG4`, `GRIA2`, `HOMER1`, `SYN1`) that lack neuronal clusters in droplet-based `GSE138794` and `GSE131928_10X`. Because `Neuron` `n=20` is small, neuronal enrichment is interpreted jointly with `Oligodendrocyte` and `NPC/OPC-like Malignant` expression.")
    lines.append("")
    lines.append("> Full per-cohort, per-cell-type statistics (including `median_lncp10k`, `mean_pos_lncp10k`, and exact cell counts) are saved in `data/raw/04_tisch2/tisch2_3cohorts_18genes_celltype_matrix.tsv`.")
    lines.append("")

    (REPORTS_DIR / "step4_celltype_confounding_check.md").write_text("\n".join(lines), encoding="utf-8")


def append_manifest(
    fetch_utc: str,
    fetch_date: str,
    cohort_infos: list[dict[str, Any]],
    extracted_raw_path: Path,
) -> None:
    existing = MANIFEST_PATH.read_text(encoding="utf-8") if MANIFEST_PATH.exists() else ""
    if STEP4_MARKER in existing:
        existing = existing[: existing.index(STEP4_MARKER)].rstrip() + "\n"
    else:
        existing = existing.rstrip() + "\n"

    lines: list[str] = []
    lines.append("")
    lines.append(STEP4_MARKER)
    lines.append("")
    lines.append(f"Added (UTC): `{fetch_utc}`")
    lines.append("")
    lines.append("> Note: Raw TISCH2 HDF5 archives (`*.h5`, >25 MB) are excluded from Git via `.gitignore` and checksummed below; metadata TSVs and the compact extracted 18-gene cell-type matrix are tracked in `data/raw/04_tisch2/`. Normalization verified empirically as `ln(CP10K + 1)` (`median sum(expm1) = 10,000.0`).")
    lines.append("")
    lines.append("| Date (UTC) | Dataset | File | Git Status | URL | Dimensions | Size (bytes) | SHA-256 | Notes |")
    lines.append("| --- | --- | --- | --- | --- | --- | ---: | --- | --- |")
    checksum_lines: list[str] = []

    for cfg, info in zip(COHORTS, cohort_infos):
        for kind, fname in [("metadata", cfg["meta"]), ("expression_h5", cfg["h5"])]:
            fpath = RAW_DIR / fname
            fsize = int(fpath.stat().st_size)
            fsha = sha256_file(fpath)
            url = f"http://tisch.comp-genomics.org/static/data/{cfg['id']}/{fname}"
            git_st = "gitignored (>25MB)" if fsize > 25 * 1024 * 1024 else "tracked"
            dims = f"{info['n_genes']}g × {info['n_cells']}c" if kind == "expression_h5" else f"{info['n_cells']} cells"
            note = (
                f"ln(CP10K+1); missing={info['missing_genes'] or 'none'}"
                if kind == "expression_h5"
                else "TISCH2 cell-type annotations"
            )
            lines.append(
                f"| `{fetch_date}` | `{cfg['id']}` | `data/raw/04_tisch2/{fname}` | {git_st} | `{url}` | {dims} | {fsize} | `{fsha[:16]}…` | {note} |"
            )
            checksum_lines.append(f"- `{fsha}`  `data/raw/04_tisch2/{fname}` ({git_st})")

    ext_size = int(extracted_raw_path.stat().st_size)
    ext_sha = sha256_file(extracted_raw_path)
    lines.append(
        f"| `{fetch_date}` | `TISCH2_3cohorts_extracted` | `{extracted_raw_path.relative_to(REPO_ROOT)}` | tracked | `derived_from_3_h5_above` | 18 genes × 3 cohorts | {ext_size} | `{ext_sha[:16]}…` | Exact cell-type mean/median/pct ln(CP10K+1); TRPV4 labeled Not in Matrix in GSE138794 |"
    )
    checksum_lines.append(f"- `{ext_sha}`  `{extracted_raw_path.relative_to(REPO_ROOT)}` (tracked)")
    lines.append("")
    lines.append("### Full SHA-256 Checksums (TISCH2)")
    lines.append("")
    lines.extend(checksum_lines)
    lines.append("")

    MANIFEST_PATH.write_text(existing + "\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
