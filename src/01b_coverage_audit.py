#!/usr/bin/env python3
"""CPTAC-GBM & TCGA coverage summary for the 18-gene NGVU panel.

Generates:
  - data/processed/step1_cptac_pairing_summary.csv
  - reports/step1_coverage_audit.md

Scientific integrity notes:
  - Missing mass-spec proteomics / phosphoproteomics values are NEVER replaced with 0.
  - Genes absent from CPTAC total proteomics or phosphoproteomics are explicitly
    labeled "Not Detected".
  - Benjamini-Hochberg FDR q-values are computed strictly across the m testable
    genes (genes with paired mRNA + total protein observations and non-constant
    values), NOT including Not Detected genes.
  - Somatic alteration denominators come verbatim from cBioPortal sample-list
    audits saved in data/raw/01_cbioportal/cbioportal_sample_lists_audit.json.
"""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests

REPO_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = REPO_ROOT / "data" / "raw" / "01_cbioportal"
PROC_DIR = REPO_ROOT / "data" / "processed"
REPORTS_DIR = REPO_ROOT / "reports"

CSV_OUT = PROC_DIR / "step1_cptac_pairing_summary.csv"
MD_OUT = REPORTS_DIR / "step1_coverage_audit.md"

GENE_PANEL: list[tuple[str, str]] = [
    # Synaptic Hijacking
    ("Synaptic", "NLGN3"),
    ("Synaptic", "DLG4"),
    ("Synaptic", "GRIA2"),
    ("Synaptic", "HOMER1"),
    ("Synaptic", "SYN1"),
    ("Synaptic", "GJA1"),
    # Glymphatic & BBB Polarity
    ("Glymphatic-BBB", "AQP4"),
    ("Glymphatic-BBB", "SNTA1"),
    ("Glymphatic-BBB", "DAG1"),
    ("Glymphatic-BBB", "DMD"),
    ("Glymphatic-BBB", "CLDN5"),
    ("Glymphatic-BBB", "TJP1"),
    # Mechanobiology
    ("Mechanobiology", "PIEZO1"),
    ("Mechanobiology", "PIEZO2"),
    ("Mechanobiology", "TRPV4"),
    ("Mechanobiology", "YAP1"),
    ("Mechanobiology", "WWTR1"),
    ("Mechanobiology", "ITGB1"),
]


def format_p(val: float | None) -> str:
    if val is None or pd.isna(val):
        return "NA"
    if val < 1e-4:
        return f"{val:.2e}"
    return f"{val:.4f}"


def main() -> None:
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)

    with (RAW_DIR / "cbioportal_sample_lists_audit.json").open(encoding="utf-8") as fh:
        sl_audit = json.load(fh)

    # Exact audited denominators from cBioPortal sample lists
    cptac_seq_ids = set(sl_audit["gbm_cptac_2021"]["gbm_cptac_2021_sequenced"]["sampleIds"])
    cptac_cna_ids = set(sl_audit["gbm_cptac_2021"]["gbm_cptac_2021_cna"]["sampleIds"])
    cptac_cnaseq_ids = set(sl_audit["gbm_cptac_2021"]["gbm_cptac_2021_cnaseq"]["sampleIds"])
    tcga_gbm_seq_ids = set(
        sl_audit["gbm_tcga_pan_can_atlas_2018"]["gbm_tcga_pan_can_atlas_2018_sequenced"]["sampleIds"]
    )
    tcga_lgg_seq_ids = set(
        sl_audit["lgg_tcga_pan_can_atlas_2018"]["lgg_tcga_pan_can_atlas_2018_sequenced"]["sampleIds"]
    )
    tcga_gbm_mrna_n = int(
        sl_audit["gbm_tcga_pan_can_atlas_2018"]["gbm_tcga_pan_can_atlas_2018_rna_seq_v2_mrna"]["count"]
    )
    tcga_lgg_mrna_n = int(
        sl_audit["lgg_tcga_pan_can_atlas_2018"]["lgg_tcga_pan_can_atlas_2018_rna_seq_v2_mrna"]["count"]
    )

    # Load raw untouched CPTAC tables
    cptac_mrna = pd.read_csv(RAW_DIR / "gbm_cptac_2021_mrna_fpkm_uq_18genes.tsv", sep="\t")
    cptac_prot = pd.read_csv(RAW_DIR / "gbm_cptac_2021_protein_quantification_log2_18genes.tsv", sep="\t")
    cptac_phospho = pd.read_csv(RAW_DIR / "gbm_cptac_2021_phosphoproteome_18genes.tsv", sep="\t")
    cptac_mut = pd.read_csv(RAW_DIR / "gbm_cptac_2021_mutations_18genes.tsv", sep="\t")
    cptac_cna = pd.read_csv(RAW_DIR / "gbm_cptac_2021_discrete_cna_18genes.tsv", sep="\t")

    # Load raw untouched TCGA tables
    tcga_gbm_mut = pd.read_csv(RAW_DIR / "gbm_tcga_pan_can_atlas_2018_mutations_18genes.tsv", sep="\t")
    tcga_lgg_mut = pd.read_csv(RAW_DIR / "lgg_tcga_pan_can_atlas_2018_mutations_18genes.tsv", sep="\t")
    tcga_gbm_sam = pd.read_csv(RAW_DIR / "gbm_tcga_pan_can_atlas_2018_clinical_sample.tsv", sep="\t")
    tcga_gbm_seq_patients = int(
        tcga_gbm_sam.loc[tcga_gbm_sam["sampleId"].isin(tcga_gbm_seq_ids), "patientId"].nunique()
    )

    # Keep only non-null observations for pairing & detection (never fillna(0))
    cptac_mrna_nn = cptac_mrna.dropna(subset=["value"])
    cptac_prot_nn = cptac_prot.dropna(subset=["value"])
    cptac_phospho_nn = cptac_phospho.dropna(subset=["value"])

    # Verify CPTAC 1:1 sample:patient mapping
    assert cptac_mrna_nn["sampleId"].nunique() == cptac_mrna_nn["patientId"].nunique()
    assert cptac_prot_nn["sampleId"].nunique() == cptac_prot_nn["patientId"].nunique()
    assert cptac_mrna_nn.duplicated(["hugoGeneSymbol", "sampleId"]).sum() == 0
    assert cptac_prot_nn.duplicated(["hugoGeneSymbol", "sampleId"]).sum() == 0

    rows: list[dict[str, object]] = []
    for axis, gene in GENE_PANEL:
        # mRNA vs Total Protein pairing
        m_sub = cptac_mrna_nn[cptac_mrna_nn["hugoGeneSymbol"] == gene][["patientId", "sampleId", "value"]].rename(
            columns={"value": "mrna_fpkm_uq"}
        )
        p_sub = cptac_prot_nn[cptac_prot_nn["hugoGeneSymbol"] == gene][["patientId", "sampleId", "value"]].rename(
            columns={"value": "protein_log2"}
        )
        paired = m_sub.merge(p_sub, on=["patientId", "sampleId"], how="inner")
        n_mrna = int(m_sub["sampleId"].nunique())
        n_prot = int(p_sub["sampleId"].nunique())
        n_paired = int(paired["patientId"].nunique())

        if n_prot == 0:
            prot_status = "Not Detected"
            rho = np.nan
            pval = np.nan
        else:
            prot_status = "Detected"
            if n_paired >= 3 and paired["mrna_fpkm_uq"].nunique() > 1 and paired["protein_log2"].nunique() > 1:
                res = spearmanr(paired["mrna_fpkm_uq"], paired["protein_log2"])
                rho = float(res.statistic)
                pval = float(res.pvalue)
            else:
                rho = np.nan
                pval = np.nan

        # Phosphoproteome detected sites (sites with >=1 non-null measurement)
        ph_sub = cptac_phospho_nn[cptac_phospho_nn["hugoGeneSymbol"] == gene]
        n_phospho_sites = int(ph_sub["genericAssayStableId"].nunique())
        n_phospho_obs = int(len(ph_sub))
        n_phospho_samples = int(ph_sub["sampleId"].nunique())
        phospho_label = str(n_phospho_sites) if n_phospho_sites > 0 else "Not Detected"

        # CPTAC somatic mutations (sample-level in sequenced cohort)
        cmut_samps = set(cptac_mut.loc[cptac_mut["hugoGeneSymbol"] == gene, "sampleId"]) & cptac_seq_ids
        cmut_n = len(cmut_samps)
        cmut_pct = 100.0 * cmut_n / len(cptac_seq_ids)

        # CPTAC deep CNA (AMP = 2, HOMDEL = -2) in CNA cohort
        ccna_sub = cptac_cna[
            (cptac_cna["hugoGeneSymbol"] == gene)
            & (cptac_cna["sampleId"].isin(cptac_cna_ids))
            & (cptac_cna["alteration"].isin([-2, 2]))
        ]
        ccna_amp_n = int((ccna_sub["alteration"] == 2).sum())
        ccna_homdel_n = int((ccna_sub["alteration"] == -2).sum())
        ccna_deep_samps = set(ccna_sub["sampleId"])
        ccna_deep_n = len(ccna_deep_samps)
        ccna_deep_pct = 100.0 * ccna_deep_n / len(cptac_cna_ids)

        # CPTAC combined somatic alteration (Mut OR deep CNA |2|) in cnaseq (96 complete samples)
        cany_samps = (cmut_samps | ccna_deep_samps) & cptac_cnaseq_ids
        cany_n = len(cany_samps)
        cany_pct = 100.0 * cany_n / len(cptac_cnaseq_ids)

        # TCGA-GBM somatic mutations (sample-level in sequenced cohort, n=397)
        tgbm_mut_samps = set(tcga_gbm_mut.loc[tcga_gbm_mut["hugoGeneSymbol"] == gene, "sampleId"]) & tcga_gbm_seq_ids
        tgbm_mut_n = len(tgbm_mut_samps)
        tgbm_mut_pct = 100.0 * tgbm_mut_n / len(tcga_gbm_seq_ids)

        # TCGA-LGG somatic mutations (sample-level in sequenced cohort, n=514; supplemental)
        tlgg_mut_samps = set(tcga_lgg_mut.loc[tcga_lgg_mut["hugoGeneSymbol"] == gene, "sampleId"]) & tcga_lgg_seq_ids
        tlgg_mut_n = len(tlgg_mut_samps)
        tlgg_mut_pct = 100.0 * tlgg_mut_n / len(tcga_lgg_seq_ids)

        rows.append(
            {
                "axis": axis,
                "gene": gene,
                "cptac_mrna_n": n_mrna,
                "cptac_protein_n": n_prot,
                "cptac_protein_status": prot_status,
                "cptac_paired_n": n_paired,
                "spearman_rho": rho,
                "spearman_pvalue": pval,
                "spearman_fdr_q": np.nan,  # filled below across testable genes only
                "cptac_phospho_sites_n": n_phospho_sites,
                "cptac_phospho_status": phospho_label,
                "cptac_phospho_obs_n": n_phospho_obs,
                "cptac_phospho_samples_n": n_phospho_samples,
                "cptac_mut_n": cmut_n,
                "cptac_seq_n": len(cptac_seq_ids),
                "cptac_mut_pct": round(cmut_pct, 4),
                "cptac_deep_cna_amp_n": ccna_amp_n,
                "cptac_deep_cna_homdel_n": ccna_homdel_n,
                "cptac_deep_cna_n": ccna_deep_n,
                "cptac_cna_n": len(cptac_cna_ids),
                "cptac_deep_cna_pct": round(ccna_deep_pct, 4),
                "cptac_mut_or_deep_cna_n": cany_n,
                "cptac_cnaseq_n": len(cptac_cnaseq_ids),
                "cptac_mut_or_deep_cna_pct": round(cany_pct, 4),
                "tcga_gbm_mut_n": tgbm_mut_n,
                "tcga_gbm_seq_n": len(tcga_gbm_seq_ids),
                "tcga_gbm_mut_pct": round(tgbm_mut_pct, 4),
                "tcga_lgg_mut_n": tlgg_mut_n,
                "tcga_lgg_seq_n": len(tcga_lgg_seq_ids),
                "tcga_lgg_mut_pct": round(tlgg_mut_pct, 4),
            }
        )

    df = pd.DataFrame(rows)

    # Benjamini-Hochberg FDR across testable genes ONLY (PIEZO2 & TRPV4 excluded)
    testable_mask = df["spearman_pvalue"].notna()
    n_testable = int(testable_mask.sum())
    if n_testable > 0:
        _, qvals, _, _ = multipletests(df.loc[testable_mask, "spearman_pvalue"], method="fdr_bh")
        df.loc[testable_mask, "spearman_fdr_q"] = qvals

    # Save CSV with empty strings for NaN (never 0)
    df.to_csv(CSV_OUT, index=False, na_rep="")

    # Build Markdown report
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    n_prot_detected = int((df["cptac_protein_status"] == "Detected").sum())
    n_phos_detected = int((df["cptac_phospho_sites_n"] > 0).sum())
    n_fdr_sig = int((df["spearman_fdr_q"] < 0.05).sum())
    n_neg_rho = int((df.loc[testable_mask, "spearman_rho"] < 0).sum())

    md_lines: list[str] = []
    md_lines.append("# CPTAC-GBM and TCGA Coverage Summary: 18-Gene NGVU Panel")
    md_lines.append("")
    md_lines.append(
        'Study: **"Multi-Omic Regulatory Decoupling Across the Neuro-Glial-Vascular Interface in Human Glioma"**'
    )
    md_lines.append("")
    md_lines.append(f"Generated (UTC): `{now_utc}` by `src/01b_coverage_audit.py`")
    md_lines.append("")
    md_lines.append("## Cohort Denominators (Audited from cBioPortal Sample Lists)")
    md_lines.append(
        f"- **CPTAC-GBM (`gbm_cptac_2021`):** `n = 99` mRNA & total protein (1:1 patient:sample), `n = {len(cptac_seq_ids)}` sequenced (mutations), `n = {len(cptac_cna_ids)}` discrete CNA, `n = {len(cptac_cnaseq_ids)}` complete mutation+CNA (`cnaseq`), `n = 99` phosphoproteome."
    )
    md_lines.append(
        f"- **TCGA-GBM (`gbm_tcga_pan_can_atlas_2018`):** `n = {tcga_gbm_mrna_n}` mRNA RSEM, `n = {len(tcga_gbm_seq_ids)}` sequenced samples (`{tcga_gbm_seq_patients}` unique patients) for mutations. Discrete CNA was not retrieved for TCGA."
    )
    md_lines.append(
        f"- **TCGA-LGG (`lgg_tcga_pan_can_atlas_2018`):** `n = {tcga_lgg_mrna_n}` mRNA RSEM, `n = {len(tcga_lgg_seq_ids)}` sequenced samples for mutations. Discrete CNA was not retrieved for TCGA."
    )
    md_lines.append("")
    md_lines.append("## Key Coverage Summary")
    md_lines.append(f"- **CPTAC total protein detected:** `{n_prot_detected}/18` genes (Not Detected: `PIEZO2`, `TRPV4`; `CLDN5` quantified in `81/99` samples).")
    md_lines.append(f"- **CPTAC phosphoproteome detected:** `{n_phos_detected}/18` genes across `{int(df['cptac_phospho_sites_n'].sum())}` quantified phosphosites (Not Detected: `PIEZO2`, `TRPV4`, `ITGB1`).")
    md_lines.append(f"- **mRNA–protein Spearman correlation:** BH-FDR computed across `m = {n_testable}` testable genes only (`PIEZO2` and `TRPV4` excluded, never imputed as `0`); `{n_fdr_sig}/{n_testable}` reach FDR `q < 0.05` (`{n_neg_rho}/{n_testable}` have negative `rho`).")
    md_lines.append("")
    md_lines.append("## 18-Gene Multi-Omic Coverage & mRNA–Protein Coupling Table")
    md_lines.append("")
    md_lines.append(
        "| Axis | Gene | Paired CPTAC Patients (mRNA+Prot) | Spearman rho (mRNA vs Prot) | Raw p-value | BH-FDR q-value (m=16) | CPTAC Phosphosites | CPTAC-GBM Mut % (n/99) | CPTAC-GBM Mut+DeepCNA % (n/96) | TCGA-GBM Mut % (n/397)* |"
    )
    md_lines.append("| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for _, r in df.iterrows():
        paired_disp = str(int(r["cptac_paired_n"])) if r["cptac_protein_status"] == "Detected" else "0 (Not Detected)"
        rho_disp = f"{r['spearman_rho']:.4f}" if pd.notna(r["spearman_rho"]) else "Not Detected"
        p_disp = format_p(r["spearman_pvalue"])
        q_disp = format_p(r["spearman_fdr_q"])
        phos_disp = str(r["cptac_phospho_status"])
        cmut_disp = f"{r['cptac_mut_pct']:.2f}% ({int(r['cptac_mut_n'])}/{int(r['cptac_seq_n'])})"
        cany_disp = f"{r['cptac_mut_or_deep_cna_pct']:.2f}% ({int(r['cptac_mut_or_deep_cna_n'])}/{int(r['cptac_cnaseq_n'])})"
        tgbm_disp = f"{r['tcga_gbm_mut_pct']:.2f}% ({int(r['tcga_gbm_mut_n'])}/{int(r['tcga_gbm_seq_n'])})"
        md_lines.append(
            f"| {r['axis']} | `{r['gene']}` | {paired_disp} | {rho_disp} | {p_disp} | {q_disp} | {phos_disp} | {cmut_disp} | {cany_disp} | {tgbm_disp} |"
        )
    md_lines.append("")
    md_lines.append("## Notes & Methodological Caveats")
    md_lines.append("- **Pairing definition:** Inner join on `(patientId, sampleId)` between non-null `gbm_cptac_2021_mrna_fpkm_uq_18genes.tsv` and non-null `gbm_cptac_2021_protein_quantification_log2_18genes.tsv`. No missing mass-spec value is imputed or replaced with `0`.")
    md_lines.append("- **Correlation metric:** Two-sided Spearman rank correlation (`scipy.stats.spearmanr`) between mRNA FPKM-UQ and mass-spec total protein log2 abundance ratio. Because Spearman rank correlation is invariant to strictly monotonic transforms, `FPKM-UQ` and `log2(FPKM-UQ + 1)` produce identical `rho` and `p`-values.")
    md_lines.append("- **Multiple testing:** Benjamini-Hochberg FDR (`statsmodels.stats.multitest.multipletests(..., method='fdr_bh')`) across `m = 16` detectable genes only.")
    md_lines.append("- **Phosphosites:** Counts reflect distinct `genericAssayStableId` entries in `gbm_cptac_2021_phosphoproteome_18genes.tsv` with at least 1 non-null measurement (all 477 metadata sites matched to exact `GENE_SYMBOL` had ≥1 non-null observation).")
    md_lines.append("- **Somatic alteration definitions:**")
    md_lines.append("  - `CPTAC-GBM Mut %`: Unique samples with ≥1 somatic mutation in `gbm_cptac_2021_mutations` divided by `99` sequenced samples (observed types: 13 Missense, 1 Nonsense).")
    md_lines.append("  - `CPTAC-GBM Mut+DeepCNA %`: Unique samples with ≥1 somatic mutation OR deep copy-number alteration (`|GISTIC| = 2`, i.e., AMP `+2` or HOMDEL `-2`; observed: 4 AMP, 6 HOMDEL across panel) divided by `96` complete `cnaseq` samples.")
    md_lines.append(f"  - `*TCGA-GBM Mut %`: Unique samples with ≥1 somatic mutation in `gbm_tcga_pan_can_atlas_2018_mutations` divided by `397` sequenced samples (`{tcga_gbm_seq_patients}` unique patients). **Mutations only** — TCGA discrete CNA was not retrieved. (Observed mutation types: 51 Missense, 9 Nonsense, 2 In-Frame Del, 1 Frame-Shift Del, 1 Splice Region.)")
    md_lines.append(f"- **Supplemental TCGA-LGG mutation context:** Full per-gene `TCGA-LGG` mutation counts and frequencies (`n = {len(tcga_lgg_seq_ids)}` sequenced samples; 42 records across 11 genes in 27/514 samples) are saved in `data/processed/step1_cptac_pairing_summary.csv`.")
    md_lines.append("")
    md_lines.append("## Detailed Per-Gene Mutation Breakdown (CPTAC-GBM, TCGA-GBM, TCGA-LGG)")
    md_lines.append("")
    md_lines.append("| Axis | Gene | CPTAC Deep CNA (AMP/HOMDEL, n/96) | TCGA-LGG Mut % (n/514) | CPTAC Phospho Obs (Samples) |")
    md_lines.append("| --- | --- | --- | ---: | ---: |")
    for _, r in df.iterrows():
        cna_disp = f"{int(r['cptac_deep_cna_n'])}/{int(r['cptac_cna_n'])} ({int(r['cptac_deep_cna_amp_n'])}/{int(r['cptac_deep_cna_homdel_n'])})"
        tlgg_disp = f"{r['tcga_lgg_mut_pct']:.2f}% ({int(r['tcga_lgg_mut_n'])}/{int(r['tcga_lgg_seq_n'])})"
        pobs_disp = (
            f"{int(r['cptac_phospho_obs_n'])} ({int(r['cptac_phospho_samples_n'])}/99)"
            if r["cptac_phospho_sites_n"] > 0
            else "Not Detected"
        )
        md_lines.append(f"| {r['axis']} | `{r['gene']}` | {cna_disp} | {tlgg_disp} | {pobs_disp} |")
    md_lines.append("")

    MD_OUT.write_text("\n".join(md_lines), encoding="utf-8")
    print(f"Wrote {CSV_OUT} ({len(df)} rows)")
    print(f"Wrote {MD_OUT}")
    print(f"Detected total protein: {n_prot_detected}/18 | phosphoproteome: {n_phos_detected}/18 | BH-FDR q<0.05: {n_fdr_sig}/{n_testable}")


if __name__ == "__main__":
    main()
