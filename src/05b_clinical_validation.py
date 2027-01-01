#!/usr/bin/env python3
"""Multi-cohort clinical, WHO grade, IDH, and protein-vs-mRNA survival validation.

Covers 3 layers across the exact 18-gene NGVU panel:
  - Layer A: TCGA PanCancer Atlas (lgg_tcga_pan_can_atlas_2018 + gbm_tcga_pan_can_atlas_2018,
             Primary tumors only: LGG n=514, GBM n=153, Pan-Glioma n=667).
  - Layer B: CPTAC-GBM (gbm_cptac_2021, n=97 OS-evaluable patients) comparing
             mRNA-based OS vs. mass-spec Total-Protein-based OS (16 detected proteins;
             PIEZO2 and TRPV4 explicitly labeled "Not Detected").
  - Layer C: External non-TCGA NCBI GEO cohorts (CGGA returned HTTP 503 on one-shot probe;
             GSE108474 expression matrix rejected by positive-control QC):
      * Primary external OS + Grade cohort: NCI REMBRANDT (GSE68848 caArray_fine-00037,
        GPL570, 54,675 probes, MAS5 linear intensity transformed to log2(intensity+1);
        507 unique subjects matched 100% diagonally to GSE108474_REMBRANDT_clinical.data.txt.gz;
        probe collapsing = max mean log2(intensity+1) among unambiguous single-gene probes
        matched by Entrez Gene ID).
      * Supplemental external Grade + Control cohort: Gravendeel (GSE16011, GPL8542, n=284:
        8 controls, 8 PA Grade I, 24 Grade II, 85 Grade III, 159 Grade IV; exact 1:1 Entrez_at).

Outputs:
  - data/raw/05_cgga/GSE68848_18genes_extracted.tsv (compact tracked matrix)
  - data/raw/05_cgga/GSE16011_18genes_extracted.tsv (compact tracked matrix)
  - data/processed/step5b_tcga_clinical_validation.csv
  - data/processed/step5b_cptac_mrna_vs_prot_survival.csv
  - data/processed/step5b_external_validation.csv
  - Appends external cohort results to reports/step5_string_and_cgga.md
  - Appends external cohort provenance + SHA-256 checksums to data/DATA_MANIFEST.md
"""

from __future__ import annotations

import gzip
import hashlib
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
from scipy.stats import kruskal, mannwhitneyu
from statsmodels.stats.multitest import multipletests

REPO_ROOT = Path(__file__).resolve().parent.parent
CBIO_DIR = REPO_ROOT / "data" / "raw" / "01_cbioportal"
EXT_DIR = REPO_ROOT / "data" / "raw" / "05_cgga"
PROC_DIR = REPO_ROOT / "data" / "processed"
REPORT_MD = REPO_ROOT / "reports" / "step5_string_and_cgga.md"
MANIFEST_MD = REPO_ROOT / "data" / "DATA_MANIFEST.md"

STEP5B_REPORT_MARKER = "## Multi-Cohort Clinical, IDH, Grade & Survival Validation (REMBRANDT GSE68848 & Gravendeel GSE16011)"
STEP5B_MANIFEST_MARKER = "## External Non-TCGA Cohorts (CGGA HTTP 503; REMBRANDT GSE68848 & Gravendeel GSE16011)"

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


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def format_p(val: float | None) -> str:
    if val is None or pd.isna(val):
        return "NA"
    if val < 1e-4:
        return f"{val:.2e}"
    return f"{val:.4f}"


def bh_fdr(series: pd.Series) -> np.ndarray:
    out = np.full(len(series), np.nan, dtype=float)
    mask = series.notna().to_numpy()
    if mask.sum() > 0:
        _, qvals, _, _ = multipletests(series.to_numpy(dtype=float)[mask], method="fdr_bh")
        out[mask] = qvals
    return out


def survival_median_split(expr: np.ndarray, time: np.ndarray, event: np.ndarray) -> dict[str, Any]:
    """Two-sided KM log-rank test and univariate Cox PH (high >= median vs low < median)."""
    valid = (~np.isnan(expr)) & (~np.isnan(time)) & (~np.isnan(event)) & (time > 0)
    x = expr[valid].astype(float)
    t = time[valid].astype(float)
    e = event[valid].astype(int)
    n_total = len(x)
    n_events = int(e.sum())
    if n_total < 10 or n_events < 3 or np.unique(x).size < 2:
        return {"n": n_total, "events": n_events, "logrank_p": np.nan, "hr": np.nan, "ci_low": np.nan, "ci_high": np.nan, "cox_p": np.nan, "cont_hr_sd": np.nan, "cont_cox_p": np.nan}

    med = float(np.median(x))
    high = (x >= med).astype(int)
    if high.sum() < 3 or (1 - high).sum() < 3:
        # Handle ties at median by switching to strictly > median
        high = (x > med).astype(int)
        if high.sum() < 3 or (1 - high).sum() < 3:
            return {"n": n_total, "events": n_events, "logrank_p": np.nan, "hr": np.nan, "ci_low": np.nan, "ci_high": np.nan, "cox_p": np.nan, "cont_hr_sd": np.nan, "cont_cox_p": np.nan}

    lr = logrank_test(t[high == 1], t[high == 0], event_observed_A=e[high == 1], event_observed_B=e[high == 0])
    logrank_p = float(lr.p_value)

    df_bin = pd.DataFrame({"T": t, "E": e, "high": high})
    hr = ci_low = ci_high = cox_p = np.nan
    try:
        cph = CoxPHFitter()
        cph.fit(df_bin, duration_col="T", event_col="E")
        row = cph.summary.loc["high"]
        hr = float(row["exp(coef)"])
        ci_low = float(row["exp(coef) lower 95%"])
        ci_high = float(row["exp(coef) upper 95%"])
        cox_p = float(row["p"])
    except Exception:
        pass

    cont_hr = cont_p = np.nan
    std = float(np.std(x, ddof=0))
    if std > 0:
        df_c = pd.DataFrame({"T": t, "E": e, "z": (x - np.mean(x)) / std})
        try:
            cph_c = CoxPHFitter()
            cph_c.fit(df_c, duration_col="T", event_col="E")
            rc = cph_c.summary.loc["z"]
            cont_hr = float(rc["exp(coef)"])
            cont_p = float(rc["p"])
        except Exception:
            pass

    return {
        "n": n_total,
        "events": n_events,
        "logrank_p": logrank_p,
        "hr": hr,
        "ci_low": ci_low,
        "ci_high": ci_high,
        "cox_p": cox_p,
        "cont_hr_sd": cont_hr,
        "cont_cox_p": cont_p,
    }


def grade_direction(g2: np.ndarray, g3: np.ndarray, g4: np.ndarray, kw_q: float) -> str:
    if pd.isna(kw_q) or kw_q >= 0.05:
        return "NS"
    m2, m3, m4 = float(np.median(g2)), float(np.median(g3)), float(np.median(g4))
    if m4 > m2 and m4 >= m3 and m3 >= m2:
        return "Up(II<III<IV)"
    if m4 < m2 and m4 <= m3 and m3 <= m2:
        return "Down(II>III>IV)"
    return "Up(IV>II)" if m4 > m2 else "Down(IV<II)"


def run_layer_a_tcga() -> tuple[pd.DataFrame, dict[str, Any]]:
    print("[Layer A] Running TCGA PanCancer Atlas (LGG + GBM primary tumors) validation ...")
    # LGG
    lgg_pat = pd.read_csv(CBIO_DIR / "lgg_tcga_pan_can_atlas_2018_clinical_patient.tsv", sep="\t")
    lgg_sam = pd.read_csv(CBIO_DIR / "lgg_tcga_pan_can_atlas_2018_clinical_sample.tsv", sep="\t")
    lgg_mrna = pd.read_csv(CBIO_DIR / "lgg_tcga_pan_can_atlas_2018_mrna_rsem_18genes.tsv", sep="\t")
    lgg_wide = lgg_mrna.pivot_table(index=["patientId", "sampleId"], columns="hugoGeneSymbol", values="value").reset_index()
    lgg_df = lgg_wide.merge(lgg_sam[["sampleId", "SAMPLE_TYPE", "GRADE"]], on="sampleId", how="left").merge(
        lgg_pat[["patientId", "SUBTYPE", "OS_MONTHS", "OS_STATUS"]], on="patientId", how="left"
    )
    lgg_df = lgg_df[lgg_df["SAMPLE_TYPE"] == "Primary"].drop_duplicates(subset=["patientId"]).copy()
    lgg_df["cohort"] = "LGG"
    lgg_df["who_grade"] = lgg_df["GRADE"].map({"G2": "II", "G3": "III"})

    # GBM
    gbm_pat = pd.read_csv(CBIO_DIR / "gbm_tcga_pan_can_atlas_2018_clinical_patient.tsv", sep="\t")
    gbm_sam = pd.read_csv(CBIO_DIR / "gbm_tcga_pan_can_atlas_2018_clinical_sample.tsv", sep="\t")
    gbm_mrna = pd.read_csv(CBIO_DIR / "gbm_tcga_pan_can_atlas_2018_mrna_rsem_18genes.tsv", sep="\t")
    gbm_wide = gbm_mrna.pivot_table(index=["patientId", "sampleId"], columns="hugoGeneSymbol", values="value").reset_index()
    gbm_df = gbm_wide.merge(gbm_sam[["sampleId", "SAMPLE_TYPE"]], on="sampleId", how="left").merge(
        gbm_pat[["patientId", "SUBTYPE", "OS_MONTHS", "OS_STATUS"]], on="patientId", how="left"
    )
    n_gbm_rec = int((gbm_df["SAMPLE_TYPE"] != "Primary").sum())
    gbm_df = gbm_df[gbm_df["SAMPLE_TYPE"] == "Primary"].drop_duplicates(subset=["patientId"]).copy()
    gbm_df["cohort"] = "GBM"
    gbm_df["who_grade"] = "IV"

    pan = pd.concat([lgg_df, gbm_df], ignore_index=True)
    # IDH status strictly from official TCGA PanCancer Atlas SUBTYPE label
    def map_idh(sub: Any) -> str | None:
        if pd.isna(sub):
            return None
        s = str(sub)
        if "IDHwt" in s:
            return "IDH-wt"
        if "IDHmut" in s:
            return "IDH-mut"
        return None

    pan["idh_status"] = pan["SUBTYPE"].map(map_idh)
    pan["os_event"] = pan["OS_STATUS"].map({"1:DECEASED": 1, "0:LIVING": 0})
    pan["os_months"] = pd.to_numeric(pan["OS_MONTHS"], errors="coerce")

    counts = {
        "n_pan": len(pan),
        "n_lgg": len(lgg_df),
        "n_gbm": len(gbm_df),
        "n_gbm_rec_excluded": n_gbm_rec,
        "g2": int((pan["who_grade"] == "II").sum()),
        "g3": int((pan["who_grade"] == "III").sum()),
        "g4": int((pan["who_grade"] == "IV").sum()),
        "idh_wt": int((pan["idh_status"] == "IDH-wt").sum()),
        "idh_mut": int((pan["idh_status"] == "IDH-mut").sum()),
        "os_pan": int(pan[["os_months", "os_event"]].dropna().shape[0]),
        "os_gbm": int(pan[pan["cohort"] == "GBM"][["os_months", "os_event"]].dropna().shape[0]),
    }
    print("  - TCGA counts:", counts)

    rows = []
    for axis, gene in GENE_PANEL:
        vals_log = np.log2(np.maximum(pan[gene].to_numpy(dtype=float), 0.0) + 1.0)
        g2 = vals_log[(pan["who_grade"] == "II").to_numpy() & ~np.isnan(vals_log)]
        g3 = vals_log[(pan["who_grade"] == "III").to_numpy() & ~np.isnan(vals_log)]
        g4 = vals_log[(pan["who_grade"] == "IV").to_numpy() & ~np.isnan(vals_log)]
        kw_p = float(kruskal(g2, g3, g4).pvalue)

        vlgg = vals_log[(pan["cohort"] == "LGG").to_numpy() & ~np.isnan(vals_log)]
        vgbm = vals_log[(pan["cohort"] == "GBM").to_numpy() & ~np.isnan(vals_log)]
        gbm_lgg_p = float(mannwhitneyu(vgbm, vlgg, alternative="two-sided").pvalue)
        gbm_lgg_lfc = float(np.median(vgbm) - np.median(vlgg))

        vwt = vals_log[(pan["idh_status"] == "IDH-wt").to_numpy() & ~np.isnan(vals_log)]
        vmut = vals_log[(pan["idh_status"] == "IDH-mut").to_numpy() & ~np.isnan(vals_log)]
        idh_p = float(mannwhitneyu(vwt, vmut, alternative="two-sided").pvalue)
        idh_lfc = float(np.median(vwt) - np.median(vmut))

        s_pan = survival_median_split(vals_log, pan["os_months"].to_numpy(dtype=float), pan["os_event"].to_numpy(dtype=float))
        gbm_mask = (pan["cohort"] == "GBM").to_numpy()
        s_gbm = survival_median_split(
            vals_log[gbm_mask],
            pan["os_months"].to_numpy(dtype=float)[gbm_mask],
            pan["os_event"].to_numpy(dtype=float)[gbm_mask],
        )

        rows.append(
            {
                "axis": axis,
                "gene": gene,
                "n_g2": len(g2),
                "n_g3": len(g3),
                "n_g4": len(g4),
                "med_g2_log2rsem1": round(float(np.median(g2)), 4),
                "med_g3_log2rsem1": round(float(np.median(g3)), 4),
                "med_g4_log2rsem1": round(float(np.median(g4)), 4),
                "kw_grade_p": kw_p,
                "kw_grade_fdr_q": np.nan,
                "grade_dir": "",
                "gbm_vs_lgg_lfc_log2rsem1": round(gbm_lgg_lfc, 4),
                "gbm_vs_lgg_mwu_p": gbm_lgg_p,
                "gbm_vs_lgg_fdr_q": np.nan,
                "n_idh_wt": len(vwt),
                "n_idh_mut": len(vmut),
                "med_idh_wt_log2rsem1": round(float(np.median(vwt)), 4),
                "med_idh_mut_log2rsem1": round(float(np.median(vmut)), 4),
                "idh_wt_vs_mut_lfc": round(idh_lfc, 4),
                "idh_mwu_p": idh_p,
                "idh_fdr_q": np.nan,
                "idh_dir": "",
                "pan_os_n": s_pan["n"],
                "pan_os_events": s_pan["events"],
                "pan_logrank_p": s_pan["logrank_p"],
                "pan_logrank_fdr_q": np.nan,
                "pan_hr": s_pan["hr"],
                "pan_ci_low": s_pan["ci_low"],
                "pan_ci_high": s_pan["ci_high"],
                "pan_cox_p": s_pan["cox_p"],
                "pan_cont_hr_sd": s_pan["cont_hr_sd"],
                "gbm_os_n": s_gbm["n"],
                "gbm_os_events": s_gbm["events"],
                "gbm_logrank_p": s_gbm["logrank_p"],
                "gbm_logrank_fdr_q": np.nan,
                "gbm_hr": s_gbm["hr"],
                "gbm_ci_low": s_gbm["ci_low"],
                "gbm_ci_high": s_gbm["ci_high"],
                "gbm_cox_p": s_gbm["cox_p"],
                "gbm_cont_hr_sd": s_gbm["cont_hr_sd"],
            }
        )

    df = pd.DataFrame(rows)
    df["kw_grade_fdr_q"] = bh_fdr(df["kw_grade_p"])
    df["gbm_vs_lgg_fdr_q"] = bh_fdr(df["gbm_vs_lgg_mwu_p"])
    df["idh_fdr_q"] = bh_fdr(df["idh_mwu_p"])
    df["pan_logrank_fdr_q"] = bh_fdr(df["pan_logrank_p"])
    df["gbm_logrank_fdr_q"] = bh_fdr(df["gbm_logrank_p"])

    g_dirs = []
    idh_dirs = []
    for _, r in df.iterrows():
        g_dirs.append(grade_direction([r["med_g2_log2rsem1"]], [r["med_g3_log2rsem1"]], [r["med_g4_log2rsem1"]], r["kw_grade_fdr_q"]))
        if r["idh_fdr_q"] < 0.05:
            idh_dirs.append("Up(IDH-wt)" if r["idh_wt_vs_mut_lfc"] > 0 else "Down(IDH-wt)")
        else:
            idh_dirs.append("NS")
    df["grade_dir"] = g_dirs
    df["idh_dir"] = idh_dirs

    df.to_csv(PROC_DIR / "step5b_tcga_clinical_validation.csv", index=False, na_rep="")
    return df, counts


def run_layer_b_cptac() -> tuple[pd.DataFrame, dict[str, Any]]:
    print("[Layer B] Running CPTAC-GBM mRNA-vs-Total-Protein OS survival comparison ...")
    pat = pd.read_csv(CBIO_DIR / "gbm_cptac_2021_clinical_patient.tsv", sep="\t")
    mrna = pd.read_csv(CBIO_DIR / "gbm_cptac_2021_mrna_fpkm_uq_18genes.tsv", sep="\t")
    prot = pd.read_csv(CBIO_DIR / "gbm_cptac_2021_protein_quantification_log2_18genes.tsv", sep="\t")

    pat["os_event"] = pat["VITAL_STATUS"].map({"Deceased": 1, "Living": 0})
    pat["os_days"] = np.where(
        pat["os_event"] == 1,
        pd.to_numeric(pat["PATH_DIAG_TO_DEATH_DAYS"], errors="coerce"),
        np.where(pat["os_event"] == 0, pd.to_numeric(pat["PATH_DIAG_TO_LAST_CONTACT_DAYS"], errors="coerce"), np.nan),
    )
    pat["os_months"] = pat["os_days"] / 30.4375
    eval_pat = pat[["patientId", "os_months", "os_event"]].dropna().copy()
    counts = {
        "n_total": len(pat),
        "n_evaluable": len(eval_pat),
        "n_events": int(eval_pat["os_event"].sum()),
        "n_living": int((eval_pat["os_event"] == 0).sum()),
    }
    print("  - CPTAC OS counts:", counts)

    rows = []
    for axis, gene in GENE_PANEL:
        m_sub = mrna[mrna["hugoGeneSymbol"] == gene][["patientId", "value"]].rename(columns={"value": "val"})
        m_m = eval_pat.merge(m_sub, on="patientId", how="inner")
        sm = survival_median_split(
            np.log2(np.maximum(m_m["val"].to_numpy(dtype=float), 0.0) + 1.0),
            m_m["os_months"].to_numpy(dtype=float),
            m_m["os_event"].to_numpy(dtype=float),
        )

        p_sub = prot[prot["hugoGeneSymbol"] == gene][["patientId", "value"]].dropna(subset=["value"]).rename(columns={"value": "val"})
        if p_sub.empty:
            prot_status = "Not Detected"
            sp = {"n": 0, "events": 0, "logrank_p": np.nan, "hr": np.nan, "ci_low": np.nan, "ci_high": np.nan, "cox_p": np.nan, "cont_hr_sd": np.nan, "cont_cox_p": np.nan}
        else:
            prot_status = "Detected"
            p_m = eval_pat.merge(p_sub, on="patientId", how="inner")
            sp = survival_median_split(
                p_m["val"].to_numpy(dtype=float),
                p_m["os_months"].to_numpy(dtype=float),
                p_m["os_event"].to_numpy(dtype=float),
            )

        rows.append(
            {
                "axis": axis,
                "gene": gene,
                "mrna_os_n": sm["n"],
                "mrna_os_events": sm["events"],
                "mrna_logrank_p": sm["logrank_p"],
                "mrna_logrank_fdr_q": np.nan,
                "mrna_hr": sm["hr"],
                "mrna_ci_low": sm["ci_low"],
                "mrna_ci_high": sm["ci_high"],
                "mrna_cox_p": sm["cox_p"],
                "mrna_cont_hr_sd": sm["cont_hr_sd"],
                "prot_status": prot_status,
                "prot_os_n": sp["n"],
                "prot_os_events": sp["events"],
                "prot_logrank_p": sp["logrank_p"],
                "prot_logrank_fdr_q": np.nan,
                "prot_hr": sp["hr"],
                "prot_ci_low": sp["ci_low"],
                "prot_ci_high": sp["ci_high"],
                "prot_cox_p": sp["cox_p"],
                "prot_cont_hr_sd": sp["cont_hr_sd"],
            }
        )

    df = pd.DataFrame(rows)
    df["mrna_logrank_fdr_q"] = bh_fdr(df["mrna_logrank_p"])
    # Protein BH-FDR strictly across m=16 detected proteins!
    df["prot_logrank_fdr_q"] = bh_fdr(df["prot_logrank_p"])

    # Concise comparison tag
    tags = []
    for _, r in df.iterrows():
        if r["prot_status"] != "Detected":
            tags.append("Prot_NotDet")
        else:
            msig = r["mrna_logrank_p"] < 0.05 if pd.notna(r["mrna_logrank_p"]) else False
            psig = r["prot_logrank_p"] < 0.05 if pd.notna(r["prot_logrank_p"]) else False
            if psig and not msig:
                tags.append(f"ProtSig_only(HR={r['prot_hr']:.2f})")
            elif msig and not psig:
                tags.append(f"mRNASig_only(HR={r['mrna_hr']:.2f})")
            elif msig and psig:
                same = (r["mrna_hr"] > 1) == (r["prot_hr"] > 1)
                tags.append(f"BothSig({'Same' if same else 'Opp'})")
            else:
                tags.append(f"BothNS(P:{r['prot_hr']:.2f}/R:{r['mrna_hr']:.2f})")
    df["os_comparison_flag"] = tags
    df.to_csv(PROC_DIR / "step5b_cptac_mrna_vs_prot_survival.csv", index=False, na_rep="")
    return df, counts


def extract_rembrandt() -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    print("[Layer C1] Extracting 18 genes + positive controls from NCI REMBRANDT (GSE68848, GPL570, MAS5 -> log2(x+1)) ...")
    panel_ids = pd.read_csv(CBIO_DIR / "gene_panel_cbioportal_ids.tsv", sep="\t")
    entrez_to_gene = dict(zip(panel_ids["entrezGeneId"].astype(str), panel_ids["hugoGeneSymbol"].astype(str)))

    # Parse GPL570 annotation table (strictly unambiguous single-gene probes matching Entrez ID)
    probe_to_gene: dict[str, str] = {}
    with gzip.open(EXT_DIR / "GPL570_table.txt.gz", "rt", encoding="utf-8", errors="replace") as fh:
        in_table = False
        header: list[str] = []
        id_i = sym_i = ent_i = -1
        for line in fh:
            line = line.rstrip("\r\n")
            if line == "!platform_table_begin":
                in_table = True
                continue
            if line == "!platform_table_end":
                break
            if not in_table:
                continue
            parts = line.split("\t")
            if not header:
                header = parts
                id_i = header.index("ID")
                sym_i = header.index("Gene Symbol")
                ent_i = header.index("ENTREZ_GENE_ID")
                continue
            if len(parts) <= max(id_i, sym_i, ent_i):
                continue
            pid = parts[id_i].strip()
            ent = parts[ent_i].strip()
            sym = parts[sym_i].strip()
            if "///" in ent or "///" in sym:
                continue
            if ent in entrez_to_gene:
                probe_to_gene[pid] = entrez_to_gene[ent]

    pos_ctrl_probes = {
        "212581_x_at": "GAPDH",
        "201983_s_at": "EGFR",
        "204490_s_at": "CD44",
        "201666_at": "TIMP1",
        "210512_s_at": "VEGFA",
    }
    target_probes = set(probe_to_gene.keys()) | set(pos_ctrl_probes.keys())

    # Stream GSE68848 series matrix (54,675 GPL570 probes x 580 arrays)
    gsm_ids: list[str] = []
    ds_g68: list[str] = []
    gr_g68: list[str] = []
    sample_ids: list[str] = []
    probe_rows: list[tuple[str, str, np.ndarray]] = []
    pos_ctrl_rows: dict[str, np.ndarray] = {}
    n_probes_total = 0

    with gzip.open(EXT_DIR / "GSE68848_series_matrix.txt.gz", "rt", encoding="latin-1") as fh:
        in_table = False
        header_done = False
        for line in fh:
            line = line.rstrip("\r\n")
            if line == "!series_matrix_table_begin":
                in_table = True
                continue
            if line == "!series_matrix_table_end":
                break
            if not in_table:
                if line.startswith("!Sample_geo_accession"):
                    gsm_ids = [x.strip('"') for x in line.split("\t")[1:]]
                elif line.startswith("!Sample_characteristics_ch1"):
                    vals = [x.strip('"') for x in line.split("\t")[1:]]
                    if vals and vals[0].startswith("disease state:"):
                        ds_g68 = [v.split(":", 1)[1].strip() for v in vals]
                    elif vals and vals[0].startswith("tumor grading:"):
                        gr_g68 = [v.split(":", 1)[1].strip() for v in vals]
                    elif vals and vals[0].startswith("sample:"):
                        sample_ids = [v.split(":", 1)[1].strip() for v in vals]
            else:
                if not header_done:
                    header_done = True
                    continue
                n_probes_total += 1
                first_tab = line.find("\t")
                pid = line[:first_tab].strip('"')
                if pid in target_probes:
                    raw_vals = line[first_tab + 1 :].split("\t")
                    arr = np.array([np.nan if v in ("", "NA", "null") else float(v) for v in raw_vals], dtype=float)
                    arr_log2 = np.log2(np.maximum(arr, 0.0) + 1.0)
                    if pid in probe_to_gene:
                        probe_rows.append((pid, probe_to_gene[pid], arr_log2))
                    if pid in pos_ctrl_probes:
                        pos_ctrl_rows[pos_ctrl_probes[pid]] = arr_log2

    assert n_probes_total == 54675, f"Expected 54,675 GPL570 probes in GSE68848, got {n_probes_total}"

    # Collapse multi-probe genes by MAX MEAN log2(intensity + 1) across all 580 arrays
    best_probe: dict[str, dict[str, Any]] = {}
    probe_counts: dict[str, int] = {g: 0 for g in GENE_SYMBOLS}
    for pid, gene, arr_log2 in probe_rows:
        mean_val = float(np.nanmean(arr_log2))
        probe_counts[gene] += 1
        if gene not in best_probe or mean_val > best_probe[gene]["mean"]:
            best_probe[gene] = {"probe": pid, "mean": mean_val, "vals": arr_log2}

    # Build sample metadata and merge strictly with verified GSE108474_REMBRANDT_clinical.data.txt.gz
    meta = pd.DataFrame(
        {
            "gsm": gsm_ids,
            "gse68848_sample": sample_ids,
            "ds_g68": ds_g68,
            "gr_g68": gr_g68,
        }
    )
    meta["sample_suffix"] = meta["gse68848_sample"].apply(lambda s: s.split("_")[-1] if "_" in s else "")
    meta["SUBJECT_ID"] = meta["gse68848_sample"].str.replace(r"_[A-Z]+$", "", regex=True)
    meta["_arr_idx"] = np.arange(len(meta))
    meta["_pref"] = (meta["sample_suffix"] != "T").astype(int)

    clin = pd.read_csv(EXT_DIR / "GSE108474_REMBRANDT_clinical.data.txt.gz", sep="\t")
    clin["SUBJECT_ID"] = clin["SUBJECT_ID"].astype(str)
    merged = meta.merge(
        clin[["SUBJECT_ID", "DISEASE_TYPE", "WHO_GRADE", "OVERALL_SURVIVAL_MONTHS", "EVENT_OS", "GENDER", "AGE_RANGE"]],
        on="SUBJECT_ID",
        how="inner",
    )
    # Deduplicate by SUBJECT_ID (preferring _T if ever duplicated)
    merged = merged.sort_values(["SUBJECT_ID", "_pref", "gsm"]).drop_duplicates("SUBJECT_ID", keep="first").reset_index(drop=True)

    # Automated QC gate: 100% diagonal concordance between GSE68848 and clinical file
    ds_check = merged.assign(ds_c=merged["ds_g68"].replace("--", "NA"), dt_c=merged["DISEASE_TYPE"].fillna("NA"))
    assert (ds_check["ds_c"] == ds_check["dt_c"]).all(), "DISEASE_TYPE mismatch between GSE68848 and REMBRANDT clinical!"
    grade_map = {"Grade 1": "I", "Grade 2": "II", "Grade 3": "III", "Grade 4": "IV", "--": "NA"}
    gr_check = merged.assign(gr_c=merged["gr_g68"].map(grade_map).fillna("NA"), wg_c=merged["WHO_GRADE"].fillna("NA"))
    assert (gr_check["gr_c"] == gr_check["wg_c"]).all(), "WHO_GRADE mismatch between GSE68848 and REMBRANDT clinical!"

    order_idxs = merged["_arr_idx"].to_numpy(dtype=int)
    ext_df = merged[
        ["SUBJECT_ID", "gsm", "gse68848_sample", "DISEASE_TYPE", "WHO_GRADE", "OVERALL_SURVIVAL_MONTHS", "EVENT_OS", "GENDER", "AGE_RANGE"]
    ].copy()

    probe_meta_rows = []
    for _, gene in GENE_PANEL:
        if gene in best_probe:
            ext_df[gene] = best_probe[gene]["vals"][order_idxs]
            probe_meta_rows.append(
                {
                    "gene": gene,
                    "n_unambig_probes": probe_counts[gene],
                    "selected_probe": best_probe[gene]["probe"],
                    "selected_mean": round(best_probe[gene]["mean"], 4),
                }
            )
        else:
            ext_df[gene] = np.nan
            probe_meta_rows.append({"gene": gene, "n_unambig_probes": 0, "selected_probe": "Not Mapped", "selected_mean": np.nan})

    # Positive-control QC summary on matched cohort
    qc_df = ext_df[["DISEASE_TYPE", "OVERALL_SURVIVAL_MONTHS", "EVENT_OS"]].copy()
    for pg, arr_log2 in pos_ctrl_rows.items():
        qc_df[pg] = arr_log2[order_idxs]
    qc_tum = qc_df[
        qc_df["DISEASE_TYPE"].isin(["GBM", "ASTROCYTOMA", "OLIGODENDROGLIOMA", "MIXED", "UNKNOWN"])
        & (pd.to_numeric(qc_df["OVERALL_SURVIVAL_MONTHS"], errors="coerce") > 0)
        & qc_df["EVENT_OS"].notna()
    ].copy()
    qc_nt = qc_df[qc_df["DISEASE_TYPE"] == "NON_TUMOR"]
    qc_gbm = qc_df[qc_df["DISEASE_TYPE"] == "GBM"]
    qc_stats = {
        "gapdh_mean": float(qc_df["GAPDH"].mean()),
        "gapdh_sd": float(qc_df["GAPDH"].std()),
        "egfr_gbm_vs_nt_lfc": float(qc_gbm["EGFR"].median() - qc_nt["EGFR"].median()),
        "timp1_gbm_vs_nt_lfc": float(qc_gbm["TIMP1"].median() - qc_nt["TIMP1"].median()),
        "cd44_gbm_vs_nt_lfc": float(qc_gbm["CD44"].median() - qc_nt["CD44"].median()),
        "vegfa_gbm_vs_nt_lfc": float(qc_gbm["VEGFA"].median() - qc_nt["VEGFA"].median()),
    }
    for pg in ["TIMP1", "VEGFA", "CD44"]:
        sr = survival_median_split(
            qc_tum[pg].to_numpy(dtype=float),
            pd.to_numeric(qc_tum["OVERALL_SURVIVAL_MONTHS"], errors="coerce").to_numpy(dtype=float),
            qc_tum["EVENT_OS"].to_numpy(dtype=float),
        )
        qc_stats[f"{pg.lower()}_pan_lr_p"] = sr["logrank_p"]
    assert qc_stats["gapdh_mean"] > 13.0 and qc_stats["egfr_gbm_vs_nt_lfc"] > 1.0, f"Positive-control QC failed: {qc_stats}"
    print(f"  - GSE68848 positive-control QC PASS: {qc_stats}")

    ext_raw_out = EXT_DIR / "GSE68848_18genes_extracted.tsv"
    ext_df.to_csv(ext_raw_out, sep="\t", index=False, na_rep="")
    probe_df = pd.DataFrame(probe_meta_rows)

    tum_only = ext_df[ext_df["DISEASE_TYPE"].isin(["GBM", "ASTROCYTOMA", "OLIGODENDROGLIOMA", "MIXED", "UNKNOWN"])]
    info = {
        "cohort": "GSE68848_REMBRANDT",
        "n_arrays_total": len(meta),
        "n_probes_total": n_probes_total,
        "n_matched": len(ext_df),
        "n_mapped_genes": int((probe_df["selected_probe"] != "Not Mapped").sum()),
        "missing_genes": probe_df.loc[probe_df["selected_probe"] == "Not Mapped", "gene"].tolist(),
        "n_nontumor": int((ext_df["DISEASE_TYPE"] == "NON_TUMOR").sum()),
        "n_na_disease": int(ext_df["DISEASE_TYPE"].isna().sum()),
        "n_tumor_total": len(tum_only),
        "n_gbm": int((ext_df["DISEASE_TYPE"] == "GBM").sum()),
        "n_g1": int((tum_only["WHO_GRADE"] == "I").sum()),
        "n_g2": int((tum_only["WHO_GRADE"] == "II").sum()),
        "n_g3": int((tum_only["WHO_GRADE"] == "III").sum()),
        "n_g4": int((tum_only["WHO_GRADE"] == "IV").sum()),
        "disease_counts": ext_df["DISEASE_TYPE"].fillna("NA").value_counts().to_dict(),
        "qc_stats": qc_stats,
    }
    print(f"  - REMBRANDT GSE68848: {info['n_matched']} unique matched (100% diagonal concordance), {info['n_mapped_genes']}/18 genes mapped (missing={info['missing_genes']})")
    return ext_df, probe_df, info


def extract_gravendeel() -> tuple[pd.DataFrame, dict[str, Any]]:
    print("[Layer C2] Extracting 18 genes from Gravendeel (GSE16011, GPL8542 1:1 Entrez) ...")
    panel_ids = pd.read_csv(CBIO_DIR / "gene_panel_cbioportal_ids.tsv", sep="\t")
    probe_to_gene = {f"{int(e)}_at": g for e, g in zip(panel_ids["entrezGeneId"], panel_ids["hugoGeneSymbol"])}

    path = EXT_DIR / "GSE16011_series_matrix.txt.gz"
    meta_dict: dict[str, list[str]] = {}
    chars: list[list[str]] = []
    expr_rows: dict[str, list[float]] = {}
    in_table = False
    sample_gsms: list[str] = []

    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if not in_table:
                parts = line.split("\t")
                key = parts[0]
                vals = [v.strip('"') for v in parts[1:]]
                if key == "!Sample_characteristics_ch1":
                    chars.append(vals)
                elif key in ("!Sample_geo_accession", "!Sample_title"):
                    meta_dict[key] = vals
            else:
                parts = line.split("\t")
                if not sample_gsms:
                    sample_gsms = [p.strip('"') for p in parts[1:]]
                    continue
                pid = parts[0].strip('"')
                if pid in probe_to_gene:
                    expr_rows[probe_to_gene[pid]] = [np.nan if v in ("", "null", "NA") else float(v) for v in parts[1:]]

    records = []
    for j, gsm in enumerate(sample_gsms):
        rec: dict[str, Any] = {"gsm": gsm, "title": meta_dict["!Sample_title"][j]}
        for row in chars:
            cell = row[j] if j < len(row) else ""
            if ":" in cell:
                k, v = cell.split(":", 1)
                rec[k.strip().lower()] = v.strip()
        records.append(rec)
    gdf = pd.DataFrame(records)

    def parse_grade(h: Any) -> str:
        s = str(h)
        if "control" in s.lower():
            return "Control"
        if "grade IV" in s:
            return "IV"
        if "grade III" in s:
            return "III"
        if "grade II" in s:
            return "II"
        if "grade I" in s:
            return "I"
        return "Other"

    gdf["who_grade"] = gdf["histology"].map(parse_grade)
    for _, gene in GENE_PANEL:
        gdf[gene] = expr_rows[gene] if gene in expr_rows else np.nan

    out_path = EXT_DIR / "GSE16011_18genes_extracted.tsv"
    gdf.to_csv(out_path, sep="\t", index=False, na_rep="")
    info = {
        "cohort": "GSE16011_Gravendeel",
        "n_total": len(gdf),
        "n_mapped_genes": len(expr_rows),
        "missing_genes": [g for g in GENE_SYMBOLS if g not in expr_rows],
        "grade_counts": gdf["who_grade"].value_counts().to_dict(),
    }
    print(f"  - Gravendeel: {info['n_total']} samples, {info['n_mapped_genes']}/18 genes, grades={info['grade_counts']}")
    return gdf, info


def run_layer_c_external(rem_df: pd.DataFrame, rem_probes: pd.DataFrame, grav_df: pd.DataFrame) -> pd.DataFrame:
    print("[Layer C] Running Grade/NT/OS validation on REMBRANDT GSE68848 + Grade/Control cross-check on Gravendeel GSE16011 ...")
    tumor_rem = rem_df[rem_df["DISEASE_TYPE"].isin(["GBM", "ASTROCYTOMA", "OLIGODENDROGLIOMA", "MIXED", "UNKNOWN"])].copy()
    tumor_rem["os_months"] = pd.to_numeric(tumor_rem["OVERALL_SURVIVAL_MONTHS"], errors="coerce")
    tumor_rem["os_event"] = pd.to_numeric(tumor_rem["EVENT_OS"], errors="coerce")
    gbm_rem = tumor_rem[tumor_rem["DISEASE_TYPE"] == "GBM"].copy()
    nt_rem = rem_df[rem_df["DISEASE_TYPE"] == "NON_TUMOR"].copy()

    probe_lookup = rem_probes.set_index("gene").to_dict(orient="index")

    rows = []
    for axis, gene in GENE_PANEL:
        pinfo = probe_lookup[gene]
        mapped = pinfo["selected_probe"] != "Not Mapped"

        # Gravendeel stats (independent of REMBRANDT mapping)
        g_ctrl = grav_df.loc[grav_df["who_grade"] == "Control", gene].dropna().to_numpy(dtype=float)
        g_ii = grav_df.loc[grav_df["who_grade"] == "II", gene].dropna().to_numpy(dtype=float)
        g_iii = grav_df.loc[grav_df["who_grade"] == "III", gene].dropna().to_numpy(dtype=float)
        g_iv = grav_df.loc[grav_df["who_grade"] == "IV", gene].dropna().to_numpy(dtype=float)
        if len(g_ii) > 0 and len(g_iii) > 0 and len(g_iv) > 0:
            grav_kw_p = float(kruskal(g_ii, g_iii, g_iv).pvalue)
            grav_ctrl_p = float(mannwhitneyu(g_iv, g_ctrl, alternative="two-sided").pvalue) if len(g_ctrl) > 0 else np.nan
            grav_lfc = float(np.median(g_iv) - np.median(g_ctrl)) if len(g_ctrl) > 0 else np.nan
            grav_st = "Present"
        else:
            grav_kw_p = grav_ctrl_p = grav_lfc = np.nan
            grav_st = "Not Mapped"

        if not mapped:
            rows.append(
                {
                    "axis": axis,
                    "gene": gene,
                    "rem_selected_probe": "Not Mapped",
                    "rem_n_unambig_probes": 0,
                    "rem_n_nt": 0,
                    "rem_n_g2": 0,
                    "rem_n_g3": 0,
                    "rem_n_g4": 0,
                    "rem_med_nt": np.nan,
                    "rem_med_g2": np.nan,
                    "rem_med_g3": np.nan,
                    "rem_med_g4": np.nan,
                    "rem_gbm_vs_nt_lfc": np.nan,
                    "rem_gbm_vs_nt_p": np.nan,
                    "rem_gbm_vs_nt_fdr_q": np.nan,
                    "rem_kw_grade_p": np.nan,
                    "rem_kw_grade_fdr_q": np.nan,
                    "rem_grade_dir": "Not Mapped",
                    "rem_pan_os_n": 0,
                    "rem_pan_os_events": 0,
                    "rem_pan_logrank_p": np.nan,
                    "rem_pan_logrank_fdr_q": np.nan,
                    "rem_pan_hr": np.nan,
                    "rem_pan_ci_low": np.nan,
                    "rem_pan_ci_high": np.nan,
                    "rem_pan_cox_p": np.nan,
                    "rem_gbm_os_n": 0,
                    "rem_gbm_os_events": 0,
                    "rem_gbm_logrank_p": np.nan,
                    "rem_gbm_logrank_fdr_q": np.nan,
                    "rem_gbm_hr": np.nan,
                    "rem_gbm_ci_low": np.nan,
                    "rem_gbm_ci_high": np.nan,
                    "rem_gbm_cox_p": np.nan,
                    "grav_status": grav_st,
                    "grav_med_ctrl": round(float(np.median(g_ctrl)), 4) if len(g_ctrl) else np.nan,
                    "grav_med_g2": round(float(np.median(g_ii)), 4) if len(g_ii) else np.nan,
                    "grav_med_g3": round(float(np.median(g_iii)), 4) if len(g_iii) else np.nan,
                    "grav_med_g4": round(float(np.median(g_iv)), 4) if len(g_iv) else np.nan,
                    "grav_gbm_vs_ctrl_lfc": round(grav_lfc, 4) if not pd.isna(grav_lfc) else np.nan,
                    "grav_gbm_vs_ctrl_p": grav_ctrl_p,
                    "grav_kw_grade_p": grav_kw_p,
                    "grav_kw_grade_fdr_q": np.nan,
                    "grav_grade_dir": "",
                }
            )
            continue

        rvals = tumor_rem[gene].to_numpy(dtype=float)
        r_nt = nt_rem[gene].dropna().to_numpy(dtype=float)
        r_gbm_all = gbm_rem[gene].dropna().to_numpy(dtype=float)
        g2 = rvals[(tumor_rem["WHO_GRADE"] == "II").to_numpy() & ~np.isnan(rvals)]
        g3 = rvals[(tumor_rem["WHO_GRADE"] == "III").to_numpy() & ~np.isnan(rvals)]
        g4 = rvals[(tumor_rem["WHO_GRADE"] == "IV").to_numpy() & ~np.isnan(rvals)]
        rem_kw_p = float(kruskal(g2, g3, g4).pvalue)
        rem_nt_p = float(mannwhitneyu(r_gbm_all, r_nt, alternative="two-sided").pvalue)
        rem_nt_lfc = float(np.median(r_gbm_all) - np.median(r_nt))

        s_pan = survival_median_split(rvals, tumor_rem["os_months"].to_numpy(dtype=float), tumor_rem["os_event"].to_numpy(dtype=float))
        s_gbm = survival_median_split(
            gbm_rem[gene].to_numpy(dtype=float),
            gbm_rem["os_months"].to_numpy(dtype=float),
            gbm_rem["os_event"].to_numpy(dtype=float),
        )

        rows.append(
            {
                "axis": axis,
                "gene": gene,
                "rem_selected_probe": pinfo["selected_probe"],
                "rem_n_unambig_probes": int(pinfo["n_unambig_probes"]),
                "rem_n_nt": len(r_nt),
                "rem_n_g2": len(g2),
                "rem_n_g3": len(g3),
                "rem_n_g4": len(g4),
                "rem_med_nt": round(float(np.median(r_nt)), 4),
                "rem_med_g2": round(float(np.median(g2)), 4),
                "rem_med_g3": round(float(np.median(g3)), 4),
                "rem_med_g4": round(float(np.median(g4)), 4),
                "rem_gbm_vs_nt_lfc": round(rem_nt_lfc, 4),
                "rem_gbm_vs_nt_p": rem_nt_p,
                "rem_gbm_vs_nt_fdr_q": np.nan,
                "rem_kw_grade_p": rem_kw_p,
                "rem_kw_grade_fdr_q": np.nan,
                "rem_grade_dir": "",
                "rem_pan_os_n": s_pan["n"],
                "rem_pan_os_events": s_pan["events"],
                "rem_pan_logrank_p": s_pan["logrank_p"],
                "rem_pan_logrank_fdr_q": np.nan,
                "rem_pan_hr": s_pan["hr"],
                "rem_pan_ci_low": s_pan["ci_low"],
                "rem_pan_ci_high": s_pan["ci_high"],
                "rem_pan_cox_p": s_pan["cox_p"],
                "rem_gbm_os_n": s_gbm["n"],
                "rem_gbm_os_events": s_gbm["events"],
                "rem_gbm_logrank_p": s_gbm["logrank_p"],
                "rem_gbm_logrank_fdr_q": np.nan,
                "rem_gbm_hr": s_gbm["hr"],
                "rem_gbm_ci_low": s_gbm["ci_low"],
                "rem_gbm_ci_high": s_gbm["ci_high"],
                "rem_gbm_cox_p": s_gbm["cox_p"],
                "grav_status": grav_st,
                "grav_med_ctrl": round(float(np.median(g_ctrl)), 4) if len(g_ctrl) else np.nan,
                "grav_med_g2": round(float(np.median(g_ii)), 4) if len(g_ii) else np.nan,
                "grav_med_g3": round(float(np.median(g_iii)), 4) if len(g_iii) else np.nan,
                "grav_med_g4": round(float(np.median(g_iv)), 4) if len(g_iv) else np.nan,
                "grav_gbm_vs_ctrl_lfc": round(grav_lfc, 4) if not pd.isna(grav_lfc) else np.nan,
                "grav_gbm_vs_ctrl_p": grav_ctrl_p,
                "grav_kw_grade_p": grav_kw_p,
                "grav_kw_grade_fdr_q": np.nan,
                "grav_grade_dir": "",
            }
        )

    df = pd.DataFrame(rows)
    df["rem_gbm_vs_nt_fdr_q"] = bh_fdr(df["rem_gbm_vs_nt_p"])
    df["rem_kw_grade_fdr_q"] = bh_fdr(df["rem_kw_grade_p"])
    df["rem_pan_logrank_fdr_q"] = bh_fdr(df["rem_pan_logrank_p"])
    df["rem_gbm_logrank_fdr_q"] = bh_fdr(df["rem_gbm_logrank_p"])
    df["grav_kw_grade_fdr_q"] = bh_fdr(df["grav_kw_grade_p"])

    rem_dirs, grav_dirs = [], []
    for _, r in df.iterrows():
        if r["rem_selected_probe"] == "Not Mapped":
            rem_dirs.append("Not Mapped")
        else:
            rem_dirs.append(grade_direction([r["rem_med_g2"]], [r["rem_med_g3"]], [r["rem_med_g4"]], r["rem_kw_grade_fdr_q"]))
        if r["grav_status"] != "Present":
            grav_dirs.append("Not Mapped")
        else:
            grav_dirs.append(grade_direction([r["grav_med_g2"]], [r["grav_med_g3"]], [r["grav_med_g4"]], r["grav_kw_grade_fdr_q"]))
    df["rem_grade_dir"] = rem_dirs
    df["grav_grade_dir"] = grav_dirs

    df.to_csv(PROC_DIR / "step5b_external_validation.csv", index=False, na_rep="")
    return df


def update_report(
    now_utc: str,
    tcga_df: pd.DataFrame,
    tcga_counts: dict[str, Any],
    cptac_df: pd.DataFrame,
    cptac_counts: dict[str, Any],
    ext_df: pd.DataFrame,
    rem_info: dict[str, Any],
    grav_info: dict[str, Any],
) -> None:
    existing = REPORT_MD.read_text(encoding="utf-8")
    for marker in [
        STEP5B_REPORT_MARKER,
        "## Multi-Cohort Clinical, IDH, Grade & Survival Validation",
        "## CGGA External Validation Status",
    ]:
        if marker in existing:
            existing = existing[: existing.index(marker)].rstrip() + "\n"

    qc = rem_info["qc_stats"]
    lines: list[str] = ["", STEP5B_REPORT_MARKER, "", f"Updated (UTC): `{now_utc}` by `src/05b_clinical_validation.py`", ""]
    lines.append("### External Cohort Selection, CGGA Maintenance & `GSE108474` QC Rejection")
    lines.append("- **CGGA (`https://www.cgga.org.cn/download.jsp`):** Returned **`HTTP/2 503` (Under Maintenance)** on 29 December 2026 (05:10 and 05:19 UTC). Skipped cleanly with zero fabricated data.")
    lines.append(
        "- **`GSE108474` expression matrix — REJECTED by positive-control QC:** `GSE108474_REMBRANDT_GeneExpression.txt.gz` (`54,613` probes vs `54,675` on `GPL570`; 62 `AFFX-*` probes absent; SHA-256 `19af98a0f4072bededdda106d7dc9c6dff555279f00da40f228eccd98b75f2f5`) showed severe probe-label corruption/misalignment (e.g., `201665_x_at`=`RPS17` mean `3.96`, `201666_at`=`TIMP1` mean `4.65`, `201983_s_at`=`EGFR` flat `14.64±0.29` while `201981_at`=`PAPPA` showed `9.45±2.49`, `204490_s_at`=`CD44` mean `3.61` vs `204488_at`=`DOLK` `6.94±1.82`). The corrupted expression matrix was deleted and replaced with the official sibling NCI REMBRANDT series **`GSE68848`** (`caArray_fine-00037`), while retaining `GSE108474_REMBRANDT_clinical.data.txt.gz` after confirming **507/507 (100%) exact diagonal concordance** across all `DISEASE_TYPE` and `WHO_GRADE` categories."
    )
    lines.append(
        f"- **`GSE68848` positive-control QC PASS (`log2(MAS5 + 1)`):** `GAPDH (212581_x_at)` mean `{qc['gapdh_mean']:.2f}±{qc['gapdh_sd']:.2f}`; GBM vs Non-Tumor LFC: `EGFR +{qc['egfr_gbm_vs_nt_lfc']:.2f}`, `TIMP1 +{qc['timp1_gbm_vs_nt_lfc']:.2f}`, `CD44 +{qc['cd44_gbm_vs_nt_lfc']:.2f}`, `VEGFA +{qc['vegfa_gbm_vs_nt_lfc']:.2f}`; Pan-Glioma OS log-rank: `TIMP1 p={format_p(qc['timp1_pan_lr_p'])}`, `VEGFA p={format_p(qc['vegfa_pan_lr_p'])}`, `CD44 p={format_p(qc['cd44_pan_lr_p'])}`."
    )
    lines.append(
        f"- **Layer A — TCGA PanCancer Atlas (Primary Tumors only; `n={tcga_counts['n_pan']}`):** `LGG n={tcga_counts['n_lgg']}` (`G2={tcga_counts['g2']}`, `G3={tcga_counts['g3']}`) + `GBM n={tcga_counts['n_gbm']}` (`G4={tcga_counts['g4']}`, `{tcga_counts['n_gbm_rec_excluded']}` recurrent excluded). "
        f"IDH status taken verbatim from official TCGA PanCancer Atlas `SUBTYPE` (`IDH-wt={tcga_counts['idh_wt']}`, `IDH-mut={tcga_counts['idh_mut']}`). Evaluable OS: Pan-Glioma `n={tcga_counts['os_pan']}`, GBM-only `n={tcga_counts['os_gbm']}`."
    )
    lines.append(
        f"- **Layer B — CPTAC-GBM (`gbm_cptac_2021`):** `n={cptac_counts['n_evaluable']}/{cptac_counts['n_total']}` OS-evaluable patients (`{cptac_counts['n_events']}` Deceased, `{cptac_counts['n_living']}` Living; 2 missing `VITAL_STATUS` excluded). Protein BH-FDR computed strictly across `m=16` detected proteins (`PIEZO2`, `TRPV4` excluded)."
    )
    lines.append(
        f"- **Layer C1 — NCI REMBRANDT (`GSE68848` `caArray_fine-00037`, `GPL570`, `54,675` probes, MAS5 → `log2(x+1)`):** `n={rem_info['n_matched']}` unique subjects matched 100% diagonally to `GSE108474_REMBRANDT_clinical.data.txt.gz` (`disease_counts={rem_info['disease_counts']}`). Confirmed tumors (`n={rem_info['n_tumor_total']}`, excluding `NON_TUMOR={rem_info['n_nontumor']}` and `NA={rem_info['n_na_disease']}`): explicit `WHO_GRADE II={rem_info['n_g2']}`, `III={rem_info['n_g3']}`, `IV={rem_info['n_g4']}` (`I={rem_info['n_g1']}`, `GBM={rem_info['n_gbm']}`). "
        f"Probe-to-HGNC rule: unambiguous single-gene probes (`///` excluded) matched via Entrez ID; multi-probe genes collapsed by **max mean `log2(intensity+1)`**. Mapped: `{rem_info['n_mapped_genes']}/18` (unmapped: `{rem_info['missing_genes'] or 'none'}`)."
    )
    lines.append(
        f"- **Layer C2 — Gravendeel (`GSE16011`, `GPL8542`, supplemental Grade + Control cross-check):** `n={grav_info['n_total']}` samples (`{grav_info['grade_counts']}`), exact 1:1 `Entrez_at` mapping (`{grav_info['n_mapped_genes']}/18` genes; missing: `{grav_info['missing_genes'] or 'none'}`). Note: GEO series matrix omits OS survival, so OS is evaluated in NCI REMBRANDT (`GSE68848`) while Grade II–IV & GBM-vs-Control are cross-checked in BOTH REMBRANDT and Gravendeel."
    )
    lines.append("")
    lines.append("### Table 4: Layer A — TCGA PanCancer Atlas Grade, IDH & Overall Survival (Median Split)")
    lines.append("")
    lines.append("| Axis | Gene | Grade Dir (KW FDR q) | IDH-wt vs mut LFC (Dir, FDR q) | Pan-Glioma HR [95% CI] (LR FDR q) | GBM-only HR [95% CI] (LR p / FDR q) |")
    lines.append("| --- | --- | --- | --- | --- | --- |")
    for _, r in tcga_df.iterrows():
        ph = f"{r['pan_hr']:.2f} [{r['pan_ci_low']:.2f}-{r['pan_ci_high']:.2f}] ({format_p(r['pan_logrank_fdr_q'])})" if pd.notna(r["pan_hr"]) else "NA"
        gh = f"{r['gbm_hr']:.2f} [{r['gbm_ci_low']:.2f}-{r['gbm_ci_high']:.2f}] ({format_p(r['gbm_logrank_p'])} / {format_p(r['gbm_logrank_fdr_q'])})" if pd.notna(r["gbm_hr"]) else "NA"
        lines.append(
            f"| {r['axis']} | `{r['gene']}` | {r['grade_dir']} ({format_p(r['kw_grade_fdr_q'])}) | "
            f"{r['idh_wt_vs_mut_lfc']:+.2f} ({r['idh_dir']}, {format_p(r['idh_fdr_q'])}) | {ph} | {gh} |"
        )
    lines.append("")
    lines.append("### Table 5: Layer B — CPTAC-GBM mRNA-based vs. Total-Protein-based Overall Survival")
    lines.append("")
    lines.append("| Axis | Gene | mRNA HR [95% CI] (LR p / q) | Prot Status | Prot HR [95% CI] (LR p / q, m=16) | Comparison Flag |")
    lines.append("| --- | --- | --- | --- | --- | --- |")
    for _, r in cptac_df.iterrows():
        mh = f"{r['mrna_hr']:.2f} [{r['mrna_ci_low']:.2f}-{r['mrna_ci_high']:.2f}] ({format_p(r['mrna_logrank_p'])} / {format_p(r['mrna_logrank_fdr_q'])})" if pd.notna(r["mrna_hr"]) else "NA"
        if r["prot_status"] != "Detected":
            ph = "Not Detected"
        else:
            ph = f"{r['prot_hr']:.2f} [{r['prot_ci_low']:.2f}-{r['prot_ci_high']:.2f}] ({format_p(r['prot_logrank_p'])} / {format_p(r['prot_logrank_fdr_q'])})" if pd.notna(r["prot_hr"]) else "NA"
        lines.append(f"| {r['axis']} | `{r['gene']}` | {mh} | {r['prot_status']} | {ph} | {r['os_comparison_flag']} |")
    lines.append("")
    lines.append("### Table 6: Layer C — External Validation: REMBRANDT (`GSE68848`) & Gravendeel (`GSE16011`)")
    lines.append("")
    lines.append("| Axis | Gene | REM Probe | REM GBM−NT (q) | REM Grade Dir (KW q) | REM Pan-OS HR [95% CI] (LR q) | REM GBM-OS HR [95% CI] (LR p / q) | Grav Grade Dir (KW q) | Grav GBM−Ctrl (p) |")
    lines.append("| --- | --- | --- | --- | --- | --- | --- | --- | --- |")
    for _, r in ext_df.iterrows():
        rn = f"{r['rem_gbm_vs_nt_lfc']:+.2f} ({format_p(r['rem_gbm_vs_nt_fdr_q'])})" if pd.notna(r["rem_gbm_vs_nt_lfc"]) else "Not Mapped"
        rp = f"{r['rem_pan_hr']:.2f} [{r['rem_pan_ci_low']:.2f}-{r['rem_pan_ci_high']:.2f}] ({format_p(r['rem_pan_logrank_fdr_q'])})" if pd.notna(r["rem_pan_hr"]) else "Not Mapped"
        rg = f"{r['rem_gbm_hr']:.2f} [{r['rem_gbm_ci_low']:.2f}-{r['rem_gbm_ci_high']:.2f}] ({format_p(r['rem_gbm_logrank_p'])} / {format_p(r['rem_gbm_logrank_fdr_q'])})" if pd.notna(r["rem_gbm_hr"]) else "Not Mapped"
        gc = f"{r['grav_gbm_vs_ctrl_lfc']:+.2f} ({format_p(r['grav_gbm_vs_ctrl_p'])})" if pd.notna(r["grav_gbm_vs_ctrl_lfc"]) else "Not Mapped"
        lines.append(
            f"| {r['axis']} | `{r['gene']}` | `{r['rem_selected_probe']}` | {rn} | {r['rem_grade_dir']} ({format_p(r['rem_kw_grade_fdr_q'])}) | "
            f"{rp} | {rg} | {r['grav_grade_dir']} ({format_p(r['grav_kw_grade_fdr_q'])}) | {gc} |"
        )
    lines.append("")
    REPORT_MD.write_text(existing + "\n".join(lines), encoding="utf-8")


def update_manifest(now_utc: str, fetch_date: str) -> None:
    existing = MANIFEST_MD.read_text(encoding="utf-8")
    for marker in [
        STEP5B_MANIFEST_MARKER,
        "## External Non-TCGA Cohorts (CGGA HTTP 503 -> REMBRANDT GSE68848 & Gravendeel GSE16011)",
    ]:
        if marker in existing:
            existing = existing[: existing.index(marker)].rstrip() + "\n"

    files = [
        ("GSE68848_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE68nnn/GSE68848/matrix/GSE68848_series_matrix.txt.gz", "gitignored (>25MB)", "580 arrays, 54,675 Affy GPL570 probes, MAS5 linear (log2(x+1) in script)"),
        ("GSE108474_REMBRANDT_clinical.data.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE108nnn/GSE108474/suppl/GSE108474_REMBRANDT_clinical.data.txt.gz", "tracked", "671 subjects, 572 OS; 507/507 diagonal match to GSE68848"),
        ("GSE108474_REMBRANDT_biospecimen_mapping_GEO.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE108nnn/GSE108474/suppl/GSE108474_REMBRANDT_biospecimen_mapping_GEO.txt.gz", "tracked", "Archived reference only (unused after GSE108474 expr rejection)"),
        ("GPL570_table.txt.gz", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570&targ=self&form=text&view=data", "tracked", "Official GPL570 probe annotation"),
        ("GSE68848_18genes_extracted.tsv", "derived_from_GSE68848", "tracked", "507 unique matched subjects x 18 genes, log2(MAS5+1)"),
        ("GSE16011_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE16nnn/GSE16011/matrix/GSE16011_series_matrix.txt.gz", "gitignored (>25MB)", "284 samples (8 ctrl, 276 gliomas), GPL8542"),
        ("GSE16011_18genes_extracted.tsv", "derived_from_GSE16011", "tracked", "284 samples x 18 genes"),
    ]
    lines = [
        "",
        STEP5B_MANIFEST_MARKER,
        "",
        f"Added (UTC): `{now_utc}`",
        "",
        "> **CGGA re-check:** Single probe to `https://www.cgga.org.cn/download.jsp` returned `HTTP 503` on `2026-12-29T05:19:24Z`; skipped cleanly without looping.",
        "> **QC Rejection — `GSE108474` expression matrix:** `GSE108474_REMBRANDT_GeneExpression.txt.gz` (`233368209` bytes, SHA-256 `19af98a0f4072bededdda106d7dc9c6dff555279f00da40f228eccd98b75f2f5`) was rejected and deleted after positive-control QC detected severe probe-label corruption/misalignment (`201983_s_at`=`EGFR` flat `14.64±0.29`, `201665_x_at`=`RPS17` mean `3.96`, `204490_s_at`=`CD44` mean `3.61`). Replaced with QC-verified `GSE68848_series_matrix.txt.gz` (`caArray_fine-00037`).",
        "",
        "| Date (UTC) | File | Git Status | URL | Size (bytes) | SHA-256 | Notes |",
        "| --- | --- | --- | --- | ---: | --- | --- |",
    ]
    cks = []
    for fname, url, git_st, note in files:
        fpath = EXT_DIR / fname
        fsize = int(fpath.stat().st_size)
        fsha = sha256_file(fpath)
        lines.append(f"| `{fetch_date}` | `data/raw/05_cgga/{fname}` | {git_st} | `{url}` | {fsize} | `{fsha[:16]}…` | {note} |")
        cks.append(f"- `{fsha}`  `data/raw/05_cgga/{fname}` ({git_st})")
    lines.extend(["", "### Full SHA-256 Checksums (External Cohorts)", ""] + cks + [""])
    MANIFEST_MD.write_text(existing + "\n".join(lines), encoding="utf-8")


def main() -> None:
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    fetch_date = datetime.now(timezone.utc).strftime("%Y-%m-%d")

    tcga_df, tcga_counts = run_layer_a_tcga()
    cptac_df, cptac_counts = run_layer_b_cptac()
    rem_df, rem_probes, rem_info = extract_rembrandt()
    grav_df, grav_info = extract_gravendeel()
    ext_df = run_layer_c_external(rem_df, rem_probes, grav_df)

    update_report(now_utc, tcga_df, tcga_counts, cptac_df, cptac_counts, ext_df, rem_info, grav_info)
    update_manifest(now_utc, fetch_date)
    print("Done. All clinical validation CSVs, report, and manifest updated.")


if __name__ == "__main__":
    main()
