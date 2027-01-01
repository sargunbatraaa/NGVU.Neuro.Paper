#!/usr/bin/env python3
"""Master Multi-Omics Synthesis & Supplementary Workbook.

Reads verified outputs from data/processed/ and data/raw/04_tisch2/, 05_string/
without altering any raw value, imputing missing mass-spec entries, or
overstating nominal p < 0.05 results that failed BH-FDR q < 0.05.

Exports:
  - reports/Table1_Master_MultiOmics_Matrix.csv
  - reports/Supplementary_Tables.xlsx (6 formatted sheets)
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import openpyxl
import pandas as pd
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

REPO_ROOT = Path(__file__).resolve().parent.parent
PROC_DIR = REPO_ROOT / "data" / "processed"
TISCH_MATRIX = REPO_ROOT / "data" / "raw" / "04_tisch2" / "tisch2_3cohorts_18genes_celltype_matrix.tsv"
STRING_ENRICH = REPO_ROOT / "data" / "raw" / "05_string" / "string_enrichment_all.tsv"
REPORTS_DIR = REPO_ROOT / "reports"

GENE_ORDER: list[tuple[str, str]] = [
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
ORDER_IDX = {g: i for i, (_, g) in enumerate(GENE_ORDER)}


def fmt_p(val: Any) -> str:
    if pd.isna(val) or val is None:
        return "NA"
    v = float(val)
    if v < 1e-4:
        return f"{v:.2e}"
    return f"{v:.4f}"


def fmt_hr_ci(hr: Any, lo: Any, hi: Any, q: Any) -> str:
    if pd.isna(hr) or hr is None:
        return "NA"
    star = "*" if (pd.notna(q) and float(q) < 0.05) else ""
    return f"{float(hr):.2f}{star} [{float(lo):.2f}-{float(hi):.2f}] (q={fmt_p(q)})"


def sort_genes(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out["_ord"] = out["gene"].map(ORDER_IDX)
    return out.sort_values("_ord").drop(columns=["_ord"]).reset_index(drop=True)


def classify_decoupling(row: pd.Series, ph_gene_df: pd.DataFrame) -> tuple[str, str, str, str]:
    """Transparent, rule-based regulatory decoupling classification."""
    rna_dir = str(row["dir_gbm_vs_norm_all"])
    prot_status = str(row["cptac_protein_status"])
    ualcan_dir = row["ualcan_prot_dir"]
    ualcan_stat = str(row["ualcan_prot_status"])
    rho = row["spearman_rho"]

    # Rho tier
    if prot_status != "Detected" or pd.isna(rho):
        rho_tier = "Not Detected"
    elif rho < 0.40:
        rho_tier = "Weak (rho<0.40)"
    elif rho < 0.65:
        rho_tier = "Moderate (0.40-0.65)"
    else:
        rho_tier = "Strong (rho>=0.65)"

    # PTM shift summary from full UALCAN phosphosites (raw p < 0.05)
    if prot_status != "Detected":
        ptm_flag = "Not Detected"
    elif ph_gene_df.empty:
        ptm_flag = "No UALCAN Phosphosites"
    else:
        ph_u = ph_gene_df.drop_duplicates(subset=["site", "delta_median_z", "p_value_float"])
        sig_up = int((ph_u["direction"] == "Up").sum())
        sig_dn = int((ph_u["direction"] == "Down").sum())
        if sig_up > 0 and sig_dn > 0:
            ptm_flag = f"Bimodal ({sig_up} Up / {sig_dn} Down)"
        elif sig_up > 0:
            if ualcan_dir == "Down":
                ptm_flag = f"PTM Up vs Total Down ({sig_up} Up)"
            else:
                ptm_flag = f"Phospho Up ({sig_up} Up)"
        elif sig_dn > 0:
            if ualcan_dir == "Up":
                ptm_flag = f"PTM Down vs Total Up ({sig_dn} Down)"
            else:
                ptm_flag = f"Phospho Down ({sig_dn} Down)"
        else:
            ptm_flag = "Phospho NS"

    # Primary decoupling class
    if prot_status != "Detected":
        cls = "Proteome Not Detected (RNA-Only)"
        rationale = "Absent from CPTAC-GBM mass-spec proteome & phosphoproteome; never imputed as 0."
    elif "Not Available" in ualcan_stat:
        cls = "Weak Coupling (UALCAN GBM NA)"
        rationale = (
            f"cBioPortal rho={rho:.3f} (n={int(row['cptac_paired_n'])}); RNA={rna_dir} (NS at |log2FC|>=1); "
            "absent in UALCAN CPTAC-GBM (supplemental GBMex NS, p=0.5427)."
        )
    elif rna_dir in ("Up", "Down") and ualcan_dir in ("Up", "Down") and rna_dir != ualcan_dir:
        cls = "Opposite-Direction Decoupling"
        rationale = f"RNA {rna_dir} ({row['log2fc_gbm_vs_norm_all_tpm001']:+.2f}) vs. Protein {ualcan_dir} (dZ={row['ualcan_prot_dz']:+.3f}, p={fmt_p(row['ualcan_prot_p'])}); {ptm_flag}."
    elif rna_dir == "NS" and ualcan_dir in ("Up", "Down"):
        cls = "Transcriptomically Masked"
        rationale = f"Bulk RNA NS (log2FC={row['log2fc_gbm_vs_norm_all_tpm001']:+.2f}) but Protein {ualcan_dir} (dZ={row['ualcan_prot_dz']:+.3f}, p={fmt_p(row['ualcan_prot_p'])}); {ptm_flag}."
    elif rna_dir in ("Up", "Down") and ualcan_dir == "NS":
        cls = "Buffered / Attenuated Protein"
        rationale = f"RNA {rna_dir} ({row['log2fc_gbm_vs_norm_all_tpm001']:+.2f}) buffered to NS Protein (dZ={row['ualcan_prot_dz']:+.3f}, p={fmt_p(row['ualcan_prot_p'])}); rho={rho:.3f}."
    elif rna_dir in ("Up", "Down") and ualcan_dir == rna_dir:
        if rho < 0.40:
            cls = "Concordant Dir / Low Coupling"
            rationale = f"Both {rna_dir}, yet weak patient-level coupling (rho={rho:.3f}); {ptm_flag}."
        else:
            cls = "Concordant Remodeling"
            rationale = f"RNA & Protein both {rna_dir} with rho={rho:.3f}; {ptm_flag}."
    else:
        cls = "Unchanged / NS Both Layers"
        rationale = f"RNA {rna_dir} & Protein {ualcan_dir} (rho={rho:.3f}); {ptm_flag}."

    return cls, rho_tier, ptm_flag, rationale


def style_worksheet(
    ws: openpyxl.worksheet.worksheet.Worksheet,
    header_row: int = 1,
    freeze_cell: str = "C2",
    min_width: int = 10,
    max_width: int = 44,
    banner_rows: int = 0,
) -> None:
    """Apply clean publication-grade openpyxl styling."""
    navy_fill = PatternFill("solid", fgColor="1B365D")
    sub_fill = PatternFill("solid", fgColor="EBF1F6")
    zebra_fill = PatternFill("solid", fgColor="F7F9FB")
    thin = Side(border_style="thin", color="CBD5E1")
    med = Side(border_style="medium", color="1B365D")
    border_data = Border(left=thin, right=thin, top=thin, bottom=thin)
    border_hdr = Border(left=thin, right=thin, top=med, bottom=med)

    header_font = Font(name="Calibri", size=10, bold=True, color="FFFFFF")
    data_font = Font(name="Calibri", size=9.5, color="1E293B")
    banner_font = Font(name="Calibri", size=9.5, italic=True, color="334155")

    axis_fills = {
        "Synaptic": PatternFill("solid", fgColor="FCE8DC"),
        "Axis1_Synaptic": PatternFill("solid", fgColor="FCE8DC"),
        "Glymphatic-BBB": PatternFill("solid", fgColor="E0F2FA"),
        "Axis2_Glymphatic_BBB": PatternFill("solid", fgColor="E0F2FA"),
        "Mechanobiology": PatternFill("solid", fgColor="E2F4EC"),
        "Axis3_Mechanobiology": PatternFill("solid", fgColor="E2F4EC"),
    }
    decouple_fills = {
        "Opposite-Direction Decoupling": PatternFill("solid", fgColor="FDE2E1"),
        "Transcriptomically Masked": PatternFill("solid", fgColor="FEF3C7"),
        "Buffered / Attenuated Protein": PatternFill("solid", fgColor="F3E8FF"),
        "Concordant Dir / Low Coupling": PatternFill("solid", fgColor="FFEDD5"),
        "Proteome Not Detected (RNA-Only)": PatternFill("solid", fgColor="E2E8F0"),
        "Weak Coupling (UALCAN GBM NA)": PatternFill("solid", fgColor="E2E8F0"),
    }

    for br in range(1, banner_rows + 1):
        c = ws.cell(row=br, column=1)
        c.font = banner_font
        c.fill = sub_fill
        c.alignment = Alignment(vertical="center", wrap_text=True)
        ws.row_dimensions[br].height = 20

    max_col = ws.max_column
    max_row = ws.max_row

    # Header row
    ws.row_dimensions[header_row].height = 30
    hdr_names = {}
    for col in range(1, max_col + 1):
        cell = ws.cell(row=header_row, column=col)
        hdr_names[col] = str(cell.value or "")
        cell.fill = navy_fill
        cell.font = header_font
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        cell.border = border_hdr

    # Data rows
    for r in range(header_row + 1, max_row + 1):
        ws.row_dimensions[r].height = 19
        is_even = (r - header_row) % 2 == 0
        for col in range(1, max_col + 1):
            cell = ws.cell(row=r, column=col)
            cell.font = data_font
            cell.border = border_data
            val_s = str(cell.value) if cell.value is not None else ""
            if is_even:
                cell.fill = zebra_fill
            if col == 1 and val_s in axis_fills:
                cell.fill = axis_fills[val_s]
            if "Decoupling_Class" in hdr_names[col] and val_s in decouple_fills:
                cell.fill = decouple_fills[val_s]
            if isinstance(cell.value, (int, float)):
                h = hdr_names[col].lower()
                if any(k in h for k in ("_p", "pval", "fdr", "_q", "p_value")):
                    cell.number_format = "0.00E+00"
                elif "pct" in h or "%" in h:
                    cell.number_format = "0.00"
                elif any(k in h for k in ("_n", "count", "sites", "degree", "events", "probes", "cells")):
                    if float(cell.value).is_integer():
                        cell.number_format = "0"
                    else:
                        cell.number_format = "0.00"
                else:
                    cell.number_format = "0.000"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            else:
                cell.alignment = Alignment(horizontal="left", vertical="center", wrap_text=(len(val_s) > 36))

    # Auto-width
    for col in range(1, max_col + 1):
        col_letter = get_column_letter(col)
        longest = len(hdr_names[col])
        for r in range(header_row + 1, min(max_row + 1, header_row + 60)):
            v = ws.cell(row=r, column=col).value
            if v is not None:
                s = f"{v:.3g}" if isinstance(v, float) else str(v)
                longest = max(longest, min(len(s), max_width))
        ws.column_dimensions[col_letter].width = max(min_width, min(max_width, longest + 3))

    if freeze_cell:
        ws.freeze_panes = freeze_cell
    ws.auto_filter.ref = f"A{header_row}:{get_column_letter(max_col)}{max_row}"


def write_df_to_sheet(
    wb: openpyxl.Workbook,
    title: str,
    df: pd.DataFrame,
    banner: str | None = None,
    freeze_col: str = "C",
) -> None:
    ws = wb.create_sheet(title=title)
    start_row = 1
    if banner:
        ws.cell(row=1, column=1, value=banner)
        ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=len(df.columns))
        start_row = 2
    for c_idx, col_name in enumerate(df.columns, start=1):
        ws.cell(row=start_row, column=c_idx, value=col_name)
    for r_idx, tup in enumerate(df.itertuples(index=False, name=None), start=start_row + 1):
        for c_idx, val in enumerate(tup, start=1):
            if pd.isna(val):
                ws.cell(row=r_idx, column=c_idx, value=None)
            elif isinstance(val, (np.floating, float)):
                ws.cell(row=r_idx, column=c_idx, value=float(val))
            elif isinstance(val, (np.integer, int)):
                ws.cell(row=r_idx, column=c_idx, value=int(val))
            elif isinstance(val, (np.bool_, bool)):
                ws.cell(row=r_idx, column=c_idx, value=bool(val))
            else:
                ws.cell(row=r_idx, column=c_idx, value=str(val))
    style_worksheet(
        ws,
        header_row=start_row,
        freeze_cell=f"{freeze_col}{start_row + 1}",
        banner_rows=(1 if banner else 0),
    )


def main() -> None:
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)

    s1 = sort_genes(pd.read_csv(PROC_DIR / "step1_cptac_pairing_summary.csv"))
    s2 = pd.read_csv(PROC_DIR / "step2_ualcan_cptac_stats.csv")
    s2_ph_all = pd.read_csv(PROC_DIR / "step2_ualcan_cptac_all_phosphosites.csv")
    s3 = sort_genes(pd.read_csv(PROC_DIR / "step3_gepia2_rna_summary.csv"))
    s4 = sort_genes(pd.read_csv(PROC_DIR / "step4_singlecell_celltype_map.csv"))
    s5_net = sort_genes(pd.read_csv(PROC_DIR / "step5a_string_network_summary.csv"))
    s5_edges = pd.read_csv(PROC_DIR / "step5a_string_all_edges_700.csv")
    s5_tcga = sort_genes(pd.read_csv(PROC_DIR / "step5b_tcga_clinical_validation.csv"))
    s5_cptac = sort_genes(pd.read_csv(PROC_DIR / "step5b_cptac_mrna_vs_prot_survival.csv"))
    s5_ext = sort_genes(pd.read_csv(PROC_DIR / "step5b_external_validation.csv"))
    tisch_long = pd.read_csv(TISCH_MATRIX, sep="\t")
    str_enr = pd.read_csv(STRING_ENRICH, sep="\t")

    # UALCAN total protein & top phosphosite per gene
    s2_prot = sort_genes(s2[s2["modality"] == "Total-Protein"].copy()).rename(
        columns={
            "normal_n": "ualcan_normal_n",
            "tumor_n": "ualcan_tumor_n",
            "normal_median_z": "ualcan_norm_med_z",
            "tumor_median_z": "ualcan_tum_med_z",
            "delta_median_z": "ualcan_prot_dz",
            "direction": "ualcan_prot_dir",
            "p_value_float": "ualcan_prot_p",
            "status": "ualcan_prot_status",
        }
    )

    ph_summary_rows = []
    for axis, gene in GENE_ORDER:
        sub = s2_ph_all[(s2_ph_all["gene"] == gene) & (s2_ph_all["status"] == "OK")].copy()
        if gene in ("PIEZO2", "TRPV4"):
            ph_summary_rows.append({"gene": gene, "ualcan_phospho_sites_n": 0, "ualcan_top_site": "Not Detected", "ualcan_top_site_dz": np.nan, "ualcan_top_site_dir": "Not Detected", "ualcan_top_site_p": np.nan, "ualcan_top_site_label": "Not Detected"})
        elif sub.empty:
            ph_summary_rows.append({"gene": gene, "ualcan_phospho_sites_n": 0, "ualcan_top_site": "Absent in UALCAN", "ualcan_top_site_dz": np.nan, "ualcan_top_site_dir": "NA", "ualcan_top_site_p": np.nan, "ualcan_top_site_label": "Absent in UALCAN"})
        else:
            sub_u = sub.sort_values("p_value_float").drop_duplicates(subset=["site", "delta_median_z", "p_value_float"])
            top = sub_u.iloc[0]
            ph_summary_rows.append(
                {
                    "gene": gene,
                    "ualcan_phospho_sites_n": int(sub_u["site"].nunique()),
                    "ualcan_top_site": str(top["site"]),
                    "ualcan_top_site_dz": float(top["delta_median_z"]),
                    "ualcan_top_site_dir": str(top["direction"]),
                    "ualcan_top_site_p": float(top["p_value_float"]),
                    "ualcan_top_site_label": f"{top['site']} {top['direction']} (dZ={top['delta_median_z']:+.2f}, p={fmt_p(top['p_value_float'])})",
                }
            )
    ph_sum = pd.DataFrame(ph_summary_rows)

    # Merge master base
    m = (
        s1[["axis", "gene", "cptac_paired_n", "cptac_protein_status", "spearman_rho", "spearman_pvalue", "spearman_fdr_q",
            "cptac_phospho_sites_n", "cptac_phospho_status", "cptac_mut_pct", "cptac_deep_cna_pct",
            "cptac_mut_or_deep_cna_pct", "tcga_gbm_mut_pct", "tcga_lgg_mut_pct"]]
        .merge(
            s3[["gene", "log2fc_gbm_vs_norm_all_tpm001", "log2fc_gbm_vs_norm_all_tpm1", "fdr_q_gbm_vs_norm_all",
                "dir_gbm_vs_norm_all", "log2fc_gbm_vs_cortex_tpm001", "dir_gbm_vs_cortex"]],
            on="gene",
        )
        .merge(
            s2_prot[["gene", "ualcan_normal_n", "ualcan_tumor_n", "ualcan_prot_dz", "ualcan_prot_dir", "ualcan_prot_p", "ualcan_prot_status"]],
            on="gene",
        )
        .merge(ph_sum, on="gene")
        .merge(s4[["gene", "dominant_compartment", "top_nonmalignant_summary", "confounding_flag"]], on="gene")
        .merge(
            s5_net[["gene", "v12_5_status", "degree_total_v12_5", "degree_cross_axis_v12_5", "cross_axis_partners_v12_5",
                    "v11_5_archival_degree", "v11_5_archival_partners"]],
            on="gene",
        )
        .merge(
            s5_tcga[["gene", "grade_dir", "kw_grade_fdr_q", "idh_dir", "idh_fdr_q", "pan_hr", "pan_ci_low", "pan_ci_high",
                     "pan_logrank_fdr_q", "gbm_hr", "gbm_ci_low", "gbm_ci_high", "gbm_logrank_p", "gbm_logrank_fdr_q"]],
            on="gene",
        )
        .merge(
            s5_ext[["gene", "rem_selected_probe", "rem_gbm_vs_nt_lfc", "rem_gbm_vs_nt_fdr_q", "rem_grade_dir", "rem_kw_grade_fdr_q",
                    "rem_pan_hr", "rem_pan_ci_low", "rem_pan_ci_high", "rem_pan_logrank_fdr_q",
                    "rem_gbm_hr", "rem_gbm_ci_low", "rem_gbm_ci_high", "rem_gbm_logrank_p", "rem_gbm_logrank_fdr_q",
                    "grav_grade_dir", "grav_kw_grade_fdr_q", "grav_gbm_vs_ctrl_lfc", "grav_gbm_vs_ctrl_p"]],
            on="gene",
        )
        .merge(
            s5_cptac[["gene", "mrna_hr", "mrna_ci_low", "mrna_ci_high", "mrna_logrank_p", "mrna_logrank_fdr_q",
                      "prot_status", "prot_hr", "prot_ci_low", "prot_ci_high", "prot_logrank_p", "prot_logrank_fdr_q",
                      "os_comparison_flag"]],
            on="gene",
        )
    )

    # Decoupling classifications
    cls_list, tier_list, ptm_list, rat_list = [], [], [], []
    for _, r in m.iterrows():
        ph_sub = s2_ph_all[(s2_ph_all["gene"] == r["gene"]) & (s2_ph_all["status"] == "OK")]
        c, t, pf, ra = classify_decoupling(r, ph_sub)
        cls_list.append(c)
        tier_list.append(t)
        ptm_list.append(pf)
        rat_list.append(ra)
    m["Decoupling_Class"] = cls_list
    m["Spearman_Tier"] = tier_list
    m["PTM_Shift_Summary"] = ptm_list
    m["Classification_Rationale"] = rat_list

    # Replication flag (TCGA vs REMBRANDT GSE68848 Pan-Glioma OS)
    rep_flags = []
    for _, r in m.iterrows():
        tsig = r["pan_logrank_fdr_q"] < 0.05
        esig = r["rem_pan_logrank_fdr_q"] < 0.05
        same = (r["pan_hr"] > 1) == (r["rem_pan_hr"] > 1)
        if tsig and esig and same:
            rep_flags.append("Replicated (FDR<0.05, Same Dir)")
        elif tsig and esig and not same:
            rep_flags.append("Opposite (FDR<0.05)")
        elif tsig and not esig:
            rep_flags.append("TCGA-only (Ext NS)")
        elif not tsig and esig:
            rep_flags.append("Ext-only (TCGA NS)")
        else:
            rep_flags.append("Both NS")
    m["Pan_OS_Replication"] = rep_flags

    # Sheet 1 / Table1 CSV (human-readable clean columns across ALL layers)
    t1 = pd.DataFrame(
        {
            "Axis": m["axis"],
            "Gene": m["gene"],
            "Decoupling_Class": m["Decoupling_Class"],
            "CPTAC_Mut_Pct_n99": m["cptac_mut_pct"],
            "CPTAC_DeepCNA_Pct_n96": m["cptac_deep_cna_pct"],
            "TCGA_GBM_Mut_Pct_n397": m["tcga_gbm_mut_pct"],
            "TCGA_LGG_Mut_Pct_n514": m["tcga_lgg_mut_pct"],
            "Xena_RNA_LFC_AllNorm": m["log2fc_gbm_vs_norm_all_tpm001"],
            "Xena_RNA_LFC_TPM1_Sens": m["log2fc_gbm_vs_norm_all_tpm1"],
            "Xena_RNA_FDR_q": m["fdr_q_gbm_vs_norm_all"],
            "Xena_RNA_Call": m["dir_gbm_vs_norm_all"],
            "Xena_Cortex_LFC": m["log2fc_gbm_vs_cortex_tpm001"],
            "Xena_Cortex_Call": m["dir_gbm_vs_cortex"],
            "UALCAN_Prot_dZ": m["ualcan_prot_dz"],
            "UALCAN_Prot_Dir": m["ualcan_prot_dir"].fillna("NA (UALCAN GBM)"),
            "UALCAN_Prot_p": m["ualcan_prot_p"],
            "UALCAN_Prot_Status": m["ualcan_prot_status"],
            "CPTAC_Paired_n": m["cptac_paired_n"],
            "CPTAC_Spearman_rho": m["spearman_rho"],
            "CPTAC_Spearman_FDR_q": m["spearman_fdr_q"],
            "cBio_Phosphosites_n": m["cptac_phospho_status"],
            "UALCAN_Phosphosites_n": m["ualcan_phospho_sites_n"],
            "UALCAN_Top_Phosphosite": m["ualcan_top_site_label"],
            "PTM_Shift_Summary": m["PTM_Shift_Summary"],
            "TISCH2_Dominant_Comp": m["dominant_compartment"],
            "TISCH2_Top_NonMalig": m["top_nonmalignant_summary"],
            "TISCH2_Confounding_Flag": m["confounding_flag"],
            "STRING_v12_5_Degree": m["degree_total_v12_5"],
            "STRING_v12_5_CrossAxis_Partners": m["cross_axis_partners_v12_5"].fillna(""),
            "STRING_v11_5_Archival_Degree": m["v11_5_archival_degree"],
            "STRING_v11_5_Archival_Partners": m["v11_5_archival_partners"].fillna(""),
            "TCGA_Grade_Dir": m["grade_dir"],
            "TCGA_IDH_Dir": m["idh_dir"],
            "TCGA_Pan_OS_HR": m["pan_hr"],
            "TCGA_Pan_OS_FDR_q": m["pan_logrank_fdr_q"],
            "REM_GSE68848_Pan_OS_HR": m["rem_pan_hr"],
            "REM_GSE68848_Pan_OS_FDR_q": m["rem_pan_logrank_fdr_q"],
            "Pan_OS_Replication": m["Pan_OS_Replication"],
            "CPTAC_Exp_mRNA_OS_HR": m["mrna_hr"],
            "CPTAC_Exp_mRNA_OS_p_unadj": m["mrna_logrank_p"],
            "CPTAC_Exp_Prot_OS_HR": m["prot_hr"],
            "CPTAC_Exp_Prot_OS_p_unadj": m["prot_logrank_p"],
            "CPTAC_Exp_Prot_OS_FDR_q": m["prot_logrank_fdr_q"],
            "CPTAC_Exp_OS_Flag_unadj": m["os_comparison_flag"],
        }
    )
    t1.to_csv(REPORTS_DIR / "Table1_Master_MultiOmics_Matrix.csv", index=False, na_rep="")

    # Sheet 2: Decoupling Classification
    t2 = pd.DataFrame(
        {
            "Axis": m["axis"],
            "Gene": m["gene"],
            "Decoupling_Class": m["Decoupling_Class"],
            "CPTAC_Protein_Status": m["cptac_protein_status"],
            "CPTAC_Paired_n": m["cptac_paired_n"],
            "Spearman_rho": m["spearman_rho"],
            "Spearman_p": m["spearman_pvalue"],
            "Spearman_FDR_q_m16": m["spearman_fdr_q"],
            "Spearman_Tier": m["Spearman_Tier"],
            "Xena_RNA_LFC_TPM001": m["log2fc_gbm_vs_norm_all_tpm001"],
            "Xena_RNA_Call": m["dir_gbm_vs_norm_all"],
            "Xena_Cortex_Call": m["dir_gbm_vs_cortex"],
            "UALCAN_Prot_dZ": m["ualcan_prot_dz"],
            "UALCAN_Prot_Dir": m["ualcan_prot_dir"].fillna("NA (UALCAN GBM)"),
            "UALCAN_Prot_p": m["ualcan_prot_p"],
            "PTM_Shift_Summary": m["PTM_Shift_Summary"],
            "TISCH2_Confounding_Flag": m["confounding_flag"],
            "Classification_Rationale": m["Classification_Rationale"],
        }
    )

    # Sheet 3: Full UALCAN phosphosites (79 rows)
    t3 = s2_ph_all.copy()
    t3["_ord"] = t3["gene"].map(ORDER_IDX)
    t3 = t3.sort_values(["_ord", "p_value_float"]).drop(columns=["_ord"]).reset_index(drop=True)

    # Sheet 4: Tri-cohort TISCH2 long matrix (414 rows)
    t4 = tisch_long.copy()
    t4["_ord"] = t4["gene"].map(ORDER_IDX)
    cohort_ord = {"Glioma_GSE138794": 0, "Glioma_GSE84465": 1, "Glioma_GSE131928_10X": 2}
    t4["_cord"] = t4["cohort"].map(cohort_ord)
    t4 = t4.sort_values(["_cord", "_ord", "cell_type"]).drop(columns=["_ord", "_cord"]).reset_index(drop=True)

    # Sheet 5: STRING edges + node summary + top enriched pathways (combined clean sheet)
    t5_nodes = s5_net.copy()
    t5_edges = s5_edges.copy()
    t5_path = (
        str_enr[str_enr["category"].isin(["Process", "Component", "Function", "KEGG", "RCTM", "WikiPathways"])]
        .sort_values("fdr")
        .head(40)[["category", "term", "description", "number_of_genes", "number_of_genes_in_background", "p_value", "fdr", "preferredNames"]]
        .reset_index(drop=True)
    )

    # Sheet 6: Multi-cohort clinical validation
    t6 = pd.DataFrame(
        {
            "Axis": m["axis"],
            "Gene": m["gene"],
            "TCGA_Grade_Dir": m["grade_dir"],
            "TCGA_KW_FDR_q": m["kw_grade_fdr_q"],
            "TCGA_IDH_Dir": m["idh_dir"],
            "TCGA_IDH_FDR_q": m["idh_fdr_q"],
            "TCGA_Pan_HR": m["pan_hr"],
            "TCGA_Pan_CI_Low": m["pan_ci_low"],
            "TCGA_Pan_CI_High": m["pan_ci_high"],
            "TCGA_Pan_LR_FDR_q": m["pan_logrank_fdr_q"],
            "TCGA_GBM_HR": m["gbm_hr"],
            "TCGA_GBM_LR_p": m["gbm_logrank_p"],
            "TCGA_GBM_LR_FDR_q": m["gbm_logrank_fdr_q"],
            "REM_Probe_GPL570": m["rem_selected_probe"],
            "REM_GBM_vs_NT_LFC": m["rem_gbm_vs_nt_lfc"],
            "REM_GBM_vs_NT_FDR_q": m["rem_gbm_vs_nt_fdr_q"],
            "REM_Grade_Dir": m["rem_grade_dir"],
            "REM_KW_FDR_q": m["rem_kw_grade_fdr_q"],
            "REM_Pan_HR": m["rem_pan_hr"],
            "REM_Pan_CI_Low": m["rem_pan_ci_low"],
            "REM_Pan_CI_High": m["rem_pan_ci_high"],
            "REM_Pan_LR_FDR_q": m["rem_pan_logrank_fdr_q"],
            "REM_GBM_HR": m["rem_gbm_hr"],
            "REM_GBM_LR_p": m["rem_gbm_logrank_p"],
            "REM_GBM_LR_FDR_q": m["rem_gbm_logrank_fdr_q"],
            "Pan_OS_Replication": m["Pan_OS_Replication"],
            "Grav_Grade_Dir": m["grav_grade_dir"],
            "Grav_KW_FDR_q": m["grav_kw_grade_fdr_q"],
            "Grav_GBM_vs_Ctrl_LFC": m["grav_gbm_vs_ctrl_lfc"],
            "Grav_GBM_vs_Ctrl_p": m["grav_gbm_vs_ctrl_p"],
            "CPTAC_Exp_mRNA_HR": m["mrna_hr"],
            "CPTAC_Exp_mRNA_p_unadj": m["mrna_logrank_p"],
            "CPTAC_Exp_mRNA_FDR_q": m["mrna_logrank_fdr_q"],
            "CPTAC_Exp_Prot_Status": m["prot_status"],
            "CPTAC_Exp_Prot_HR": m["prot_hr"],
            "CPTAC_Exp_Prot_p_unadj": m["prot_logrank_p"],
            "CPTAC_Exp_Prot_FDR_q_m16": m["prot_logrank_fdr_q"],
            "CPTAC_Exp_OS_Flag_unadj": m["os_comparison_flag"],
        }
    )

    # Write Supplementary_Tables.xlsx with 6 crisp sheets
    wb = openpyxl.Workbook()
    wb.remove(wb.active)

    write_df_to_sheet(
        wb,
        "S1_Master_18Gene_Matrix",
        t1,
        banner="Table 1: Master 18-gene NGVU multi-omics matrix. Note: CPTAC-GBM OS flags are exploratory (unadjusted p<0.05; 0/18 pass BH-FDR q<0.05). Missing mass-spec entries are never replaced with 0.",
    )
    write_df_to_sheet(
        wb,
        "S2_Decoupling_Class",
        t2,
        banner="Sheet 2: Transparent regulatory decoupling classification combining CPTAC Spearman rho (m=16 BH-FDR), Xena RNA vs. UALCAN CPTAC Protein Tumor-vs-Normal direction, and PTM shift (raw p<0.05).",
    )
    write_df_to_sheet(
        wb,
        "S3_UALCAN_Phosphosites",
        t3,
        banner="Sheet 3: Complete UALCAN CPTAC-GBM phosphosite table (79 isoform-site rows across 13 genes; SYN1 includes both NP_008881.2 and NP_598006.1; PIEZO2/TRPV4 Not Detected; GRIA2/HOMER1/AQP4 absent in UALCAN phospho).",
    )
    write_df_to_sheet(
        wb,
        "S4_TISCH2_SingleCell",
        t4,
        banner="Sheet 4: Tri-cohort TISCH2 single-cell deconvolution (35,549 cells; ln(CP10K+1)). TRPV4 explicitly labeled 'Not in Matrix' in GSE138794.",
        freeze_col="D",
    )

    # Sheet 5: structured 3-block sheet (Edges, Node Summary, Top 40 Enriched Pathways)
    ws5 = wb.create_sheet(title="S5_STRING_Network")
    ws5.cell(row=1, column=1, value="Sheet 5: STRING v12.5 (primary, 17/18 mapped; AQP4 unmapped) + archival STRING v11.5 (AQP4 cross-check, kept separate). Score >= 700.")
    ws5.merge_cells(start_row=1, start_column=1, end_row=1, end_column=15)
    ws5.cell(row=1, column=1).font = Font(name="Calibri", size=9.5, italic=True, color="334155")
    ws5.cell(row=1, column=1).fill = PatternFill("solid", fgColor="EBF1F6")

    def append_block(ws: Any, start_r: int, label: str, df_blk: pd.DataFrame) -> int:
        ws.cell(row=start_r, column=1, value=label).font = Font(name="Calibri", size=10.5, bold=True, color="1B365D")
        hdr_r = start_r + 1
        navy = PatternFill("solid", fgColor="1B365D")
        hf = Font(name="Calibri", size=9.5, bold=True, color="FFFFFF")
        dfont = Font(name="Calibri", size=9, color="1E293B")
        thin = Side(border_style="thin", color="CBD5E1")
        bdr = Border(left=thin, right=thin, top=thin, bottom=thin)
        for j, col_name in enumerate(df_blk.columns, start=1):
            c = ws.cell(row=hdr_r, column=j, value=col_name)
            c.fill = navy
            c.font = hf
            c.border = bdr
            c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        ws.row_dimensions[hdr_r].height = 24
        for i, tup in enumerate(df_blk.itertuples(index=False, name=None), start=hdr_r + 1):
            for j, val in enumerate(tup, start=1):
                c = ws.cell(row=i, column=j, value=(None if pd.isna(val) else (float(val) if isinstance(val, (np.floating, float)) else (int(val) if isinstance(val, (np.integer, int)) else (bool(val) if isinstance(val, (np.bool_, bool)) else str(val))))))
                c.font = dfont
                c.border = bdr
                if isinstance(c.value, float):
                    c.number_format = "0.00E+00" if ("p_value" in df_blk.columns[j - 1] or "fdr" in df_blk.columns[j - 1]) else "0.000"
        return hdr_r + len(df_blk) + 2

    nxt = append_block(ws5, 3, "5A. High-Confidence Edges (STRING v12.5 primary + v11.5 archival AQP4, required_score >= 700)", t5_edges)
    nxt = append_block(ws5, nxt, "5B. 18-Gene Node Degree & Cross-Axis Bridge Summary", t5_nodes)
    _ = append_block(ws5, nxt, "5C. Top 40 Functional Enrichments (STRING v12.5: GO BP/CC/MF, KEGG, Reactome, WikiPathways; PMID excluded)", t5_path)
    for col in range(1, 16):
        ws5.column_dimensions[get_column_letter(col)].width = 18
    ws5.column_dimensions["C"].width = 30
    ws5.column_dimensions["H"].width = 28
    ws5.freeze_panes = "A3"

    write_df_to_sheet(
        wb,
        "S6_Clinical_Validation",
        t6,
        banner="Sheet 6: Multi-cohort clinical validation — TCGA PanCancer Atlas (n=667 primary), REMBRANDT GSE68848 (n=507 matched; 100% diagonal concordance; GSE108474 expr rejected by QC), Gravendeel GSE16011 (n=284), and exploratory CPTAC-GBM OS (n=97; 0/18 pass BH-FDR q<0.05).",
    )

    xlsx_path = REPORTS_DIR / "Supplementary_Tables.xlsx"
    wb.save(xlsx_path)

    print("=== Decoupling Classification Counts ===")
    print(t2["Decoupling_Class"].value_counts().to_string())
    print("\n=== Pan-Glioma OS Replication (TCGA vs REMBRANDT GSE68848) ===")
    print(t6["Pan_OS_Replication"].value_counts().to_string())
    print(f"\nSaved: {REPORTS_DIR / 'Table1_Master_MultiOmics_Matrix.csv'} ({t1.shape})")
    print(f"Saved: {xlsx_path} (sheets={wb.sheetnames})")


if __name__ == "__main__":
    main()
