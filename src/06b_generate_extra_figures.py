#!/usr/bin/env python3
"""Generate Figure 6 (Somatic Mutation Burden & IDH Stratification) and
Figure 7 (UCSC Xena Toil Normal vs. LGG vs. GBM RNA-seq Distributions)
directly from verified repository datasets (zero synthetic data).

Outputs in figures/:
  - Fig6_Mutations_and_IDH.{png,svg}
  - Fig7_RNA_Normal_vs_Tumor.{png,svg}
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
PROC_DIR = REPO_ROOT / "data" / "processed"
XENA_TSV = REPO_ROOT / "data" / "raw" / "03_gepia2" / "TcgaTargetGtex_rsem_gene_tpm_18genes_brain.tsv"
FIG_DIR = REPO_ROOT / "figures"

AXIS_COLORS = {
    "Synaptic": "#D55E00",
    "Glymphatic-BBB": "#0072B2",
    "Mechanobiology": "#009E73",
}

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
GENES = [g for _, g in GENE_ORDER]
ORDER_IDX = {g: i for i, (_, g) in enumerate(GENE_ORDER)}

plt.rcParams.update(
    {
        "font.family": "serif",
        "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"],
        "font.size": 9.5,
        "axes.titlesize": 11.0,
        "axes.labelsize": 9.7,
        "xtick.labelsize": 8.6,
        "ytick.labelsize": 8.6,
        "legend.fontsize": 8.3,
        "text.color": "#000000",
        "axes.labelcolor": "#000000",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 1.05,
        "axes.edgecolor": "#000000",
        "xtick.color": "#000000",
        "ytick.color": "#000000",
        "xtick.major.width": 0.9,
        "ytick.major.width": 0.9,
        "svg.fonttype": "path",
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
    }
)


def fmt_q(v: float) -> str:
    if pd.isna(v):
        return "NA"
    if v < 1e-4:
        return f"{v:.1e}"
    return f"{v:.3f}" if v >= 0.01 else f"{v:.4f}"


def save_fig(fig: plt.Figure, name: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / f"{name}.png"
    svg_path = FIG_DIR / f"{name}.svg"
    fig.savefig(png_path, dpi=600, bbox_inches="tight", pad_inches=0.10, facecolor="white")
    fig.savefig(svg_path, dpi=600, bbox_inches="tight", pad_inches=0.10, facecolor="white")
    plt.close(fig)
    print(f"Saved {png_path.name} ({png_path.stat().st_size / 1024:.0f} KB) & {svg_path.name} ({svg_path.stat().st_size / 1024:.0f} KB)")


def make_fig6() -> None:
    s1 = pd.read_csv(PROC_DIR / "step1_cptac_pairing_summary.csv")
    s1["_ord"] = s1["gene"].map(ORDER_IDX)
    s1 = s1.sort_values("_ord").reset_index(drop=True)

    tcga = pd.read_csv(PROC_DIR / "step5b_tcga_clinical_validation.csv")
    tcga_idh = tcga.sort_values("idh_wt_vs_mut_lfc", ascending=True).reset_index(drop=True)

    fig = plt.figure(figsize=(14.0, 7.6))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.08, 1.05], wspace=0.33)

    # Panel A: Grouped horizontal bar chart of somatic mutation % across 3 cohorts
    ax_a = fig.add_subplot(gs[0, 0])
    y_pos = np.arange(len(s1))[::-1]
    h = 0.25

    col_cptac = "#1E3A8A"   # Deep navy
    col_tgbm = "#D55E00"    # Vermilion
    col_tlgg = "#009E73"    # Teal green

    b1 = ax_a.barh(y_pos + h, s1["cptac_mut_pct"].to_numpy(dtype=float), height=h, color=col_cptac, label="CPTAC-GBM (n=99)")
    b2 = ax_a.barh(y_pos, s1["tcga_gbm_mut_pct"].to_numpy(dtype=float), height=h, color=col_tgbm, label="TCGA-GBM (n=397)")
    b3 = ax_a.barh(y_pos - h, s1["tcga_lgg_mut_pct"].to_numpy(dtype=float), height=h, color=col_tlgg, label="TCGA-LGG (n=514)")

    for div_i in (5, 11):
        ax_a.axhline((y_pos[div_i] + y_pos[div_i + 1]) / 2, color="#CBD5E1", linewidth=0.8, linestyle="--", zorder=0)

    # Highlight PIEZO2 4.04% and DMD 3.27% / 2.02% / 1.75% without crowding
    for bars in (b1, b2, b3):
        for bar in bars:
            w = bar.get_width()
            if w >= 1.5:
                ax_a.text(w + 0.06, bar.get_y() + bar.get_height() / 2, f"{w:.2f}%", va="center", ha="left", fontsize=6.5, color="#111111")

    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels(s1["gene"], fontsize=8.4, fontweight="bold")
    for lbl, ax_name in zip(ax_a.get_yticklabels(), s1["axis"]):
        lbl.set_color(AXIS_COLORS[ax_name])
    ax_a.set_xlim(0, 4.95)
    ax_a.set_ylim(-0.65, len(s1) - 0.35)
    ax_a.set_xlabel("Somatic Mutation Frequency (%)")
    ax_a.set_title("A. Somatic Mutation Prevalence Across Three Cohorts", loc="left", fontweight="bold", pad=10)
    ax_a.grid(axis="x", color="#CBD5E1", linewidth=0.6, zorder=0)
    ax_a.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#666666", fontsize=7.6)

    # Add axis group hints subtly inside right edge
    ax_a.text(4.82, (y_pos[0] + y_pos[5]) / 2, "Axis 1\nSynaptic", ha="right", va="center", fontsize=7.0, color=AXIS_COLORS["Synaptic"], style="italic")
    ax_a.text(4.82, (y_pos[6] + y_pos[11]) / 2, "Axis 2\nGlymphatic-BBB", ha="right", va="center", fontsize=7.0, color=AXIS_COLORS["Glymphatic-BBB"], style="italic")
    ax_a.text(4.82, (y_pos[12] + y_pos[17]) / 2 + 1.0, "Axis 3\nMechanobiology", ha="right", va="center", fontsize=7.0, color=AXIS_COLORS["Mechanobiology"], style="italic")

    # Panel B: TCGA IDH-wt (n=202) vs IDH-mut (n=421) expression log2FC (all 18 pass BH-FDR q < 0.05)
    ax_b = fig.add_subplot(gs[0, 1])
    y_b = np.arange(len(tcga_idh))
    lfcs = tcga_idh["idh_wt_vs_mut_lfc"].to_numpy(dtype=float)
    bar_cols = ["#B2182B" if v > 0 else "#2166AC" for v in lfcs]
    ax_b.axvline(0.0, color="#111111", linewidth=0.9, zorder=2)
    ax_b.barh(y_b, lfcs, height=0.62, color=bar_cols, edgecolor="white", linewidth=0.4, zorder=3)

    for i, r in tcga_idh.iterrows():
        v = float(r["idh_wt_vs_mut_lfc"])
        q = float(r["idh_fdr_q"])
        if v >= 0:
            ax_b.text(v + 0.05, y_b[i], f"{v:+.2f} (q={fmt_q(q)})", va="center", ha="left", fontsize=6.6, color="#111111")
        else:
            ax_b.text(v - 0.05, y_b[i], f"{v:+.2f} (q={fmt_q(q)})", va="center", ha="right", fontsize=6.6, color="#111111")

    ax_b.set_yticks(y_b)
    ax_b.set_yticklabels(tcga_idh["gene"], fontsize=8.4, fontweight="bold")
    for lbl, ax_name in zip(ax_b.get_yticklabels(), tcga_idh["axis"]):
        lbl.set_color(AXIS_COLORS[ax_name])
    ax_b.set_xlim(-2.95, 2.55)
    ax_b.set_ylim(-0.7, len(tcga_idh) - 0.3)
    ax_b.set_xlabel("Median log2(RSEM+1) Difference (IDH-wt n=202 minus IDH-mut n=421)")
    ax_b.set_title("B. TCGA IDH Stratification (12 IDH-wt vs. 6 IDH-mut; all q < 0.05)", loc="left", fontweight="bold", pad=10)
    ax_b.grid(axis="x", color="#CBD5E1", linewidth=0.6, zorder=0)

    leg_b = [
        mpatches.Patch(facecolor="#B2182B", label="Higher in IDH-wt (n=12 genes)"),
        mpatches.Patch(facecolor="#2166AC", label="Higher in IDH-mut (n=6 genes)"),
    ]
    ax_b.legend(handles=leg_b, loc="lower right", frameon=True, facecolor="white", edgecolor="#666666", fontsize=7.6)

    fig.suptitle(
        "Somatic Alteration Burden and IDH Molecular Stratification Across the 18-Gene NGVU Panel",
        fontsize=12.2, fontweight="bold", y=0.975, color="#111111",
    )
    fig.subplots_adjust(left=0.075, right=0.98, top=0.885, bottom=0.105)
    save_fig(fig, "Fig6_Mutations_and_IDH")


def make_fig7() -> None:
    df = pd.read_csv(XENA_TSV, sep="\t")
    s3 = pd.read_csv(PROC_DIR / "step3_gepia2_rna_summary.csv").set_index("gene")

    groups = df["cohort_group"].value_counts().to_dict()
    print("Xena cohort_group counts:", groups)
    n_norm_all = int(df["cohort_group"].isin(["GTEx_Normal_Brain", "TCGA_GBM_Normal"]).sum())
    n_cortex = int(df["is_cortex_normal"].sum())
    n_lgg = int((df["cohort_group"] == "TCGA_LGG_Primary").sum())
    n_gbm = int((df["cohort_group"] == "TCGA_GBM_Primary").sum())
    print(f"Verified counts: AllNorm={n_norm_all}, Cortex={n_cortex}, LGG={n_lgg}, GBM={n_gbm}")

    # Verify fallback names if cohort_group string differs slightly
    if n_norm_all == 0:
        norm_all_mask = df["cohort_group"].str.contains("Normal", case=False, na=False)
        lgg_mask = df["cohort_group"].str.contains("LGG", case=False, na=False)
        gbm_mask = df["cohort_group"].str.contains("GBM", case=False, na=False) & ~norm_all_mask
    else:
        norm_all_mask = df["cohort_group"].isin(["GTEx_Normal_Brain", "TCGA_GBM_Normal"])
        lgg_mask = df["cohort_group"] == "TCGA_LGG_Primary"
        gbm_mask = df["cohort_group"] == "TCGA_GBM_Primary"
    cortex_mask = df["is_cortex_normal"].astype(bool)

    n_norm_all = int(norm_all_mask.sum())
    n_cortex = int(cortex_mask.sum())
    n_lgg = int(lgg_mask.sum())
    n_gbm = int(gbm_mask.sum())
    print(f"Final masks: AllNorm={n_norm_all}, Cortex={n_cortex}, LGG={n_lgg}, GBM={n_gbm}")

    headline = ["AQP4", "GJA1", "NLGN3", "TJP1", "PIEZO1"]
    box_colors = ["#94A3B8", "#CBD5E1", "#60A5FA", "#B2182B"]
    x_labels = [
        f"All Normal\n(n={n_norm_all:,})",
        f"Cortex Only\n(n={n_cortex})",
        f"Primary LGG\n(n={n_lgg})",
        f"Primary GBM\n(n={n_gbm})",
    ]

    fig, axes = plt.subplots(1, 5, figsize=(15.4, 5.2), sharey=False)
    for ax, g in zip(axes, headline):
        vals = [
            df.loc[norm_all_mask, g].dropna().to_numpy(dtype=float),
            df.loc[cortex_mask, g].dropna().to_numpy(dtype=float),
            df.loc[lgg_mask, g].dropna().to_numpy(dtype=float),
            df.loc[gbm_mask, g].dropna().to_numpy(dtype=float),
        ]
        bp = ax.boxplot(
            vals,
            tick_labels=x_labels,
            patch_artist=True,
            widths=0.58,
            showfliers=False,
            medianprops=dict(color="#111111", lw=1.4),
            whiskerprops=dict(color="#000000", lw=1.05),
            capprops=dict(color="#000000", lw=1.05),
        )
        for patch, fc in zip(bp["boxes"], box_colors):
            patch.set_facecolor(fc)
            patch.set_edgecolor("#111111")
            patch.set_linewidth(0.8)

        # Annotate median markers subtly
        r = s3.loc[g]
        lfc_all = float(r["log2fc_gbm_vs_norm_all_tpm001"])
        q_all = float(r["fdr_q_gbm_vs_norm_all"])
        lfc_ctx = float(r["log2fc_gbm_vs_cortex_tpm001"])
        q_ctx = float(r["fdr_q_gbm_vs_cortex"])
        ax_col = AXIS_COLORS[str(r["axis"])]

        ax.set_title(f"{g}", fontsize=11.0, fontweight="bold", color=ax_col, pad=26)
        ax.text(
            0.5, 1.02,
            f"GBM vs All: {lfc_all:+.2f} (q={fmt_q(q_all)})\nGBM vs Cortex: {lfc_ctx:+.2f} (q={fmt_q(q_ctx)})",
            transform=ax.transAxes, ha="center", va="bottom", fontsize=6.7, color="#111111", linespacing=1.22,
        )
        ax.tick_params(axis="x", labelsize=6.8, rotation=18)
        ax.tick_params(axis="y", labelsize=7.8)
        ax.grid(axis="y", color="#CBD5E1", linewidth=0.6, zorder=0)

    axes[0].set_ylabel("UCSC Xena Toil log2(TPM + 0.001)", fontsize=9.2)
    fig.suptitle(
        "Bulk RNA-seq Tumor vs. Normal Expression Distributions for Headline Decoupling Genes",
        fontsize=12.2, fontweight="bold", y=0.99, color="#111111",
    )
    fig.text(
        0.5, 0.01,
        "Source: UCSC Xena Toil TcgaTargetGtex_rsem_gene_tpm (GENCODE v23). Boxes show IQR and median; whiskers extend to 1.5×IQR (outliers hidden). "
        "Annotations report log2 fold change (median difference) and two-sided Mann-Whitney U BH-FDR q-values (m=18).",
        ha="center", va="bottom", fontsize=7.2, color="#333333",
    )
    fig.subplots_adjust(left=0.055, right=0.985, top=0.80, bottom=0.19, wspace=0.25)
    save_fig(fig, "Fig7_RNA_Normal_vs_Tumor")


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    make_fig6()
    make_fig7()
    print("Figures 6 and 7 generated successfully.")


if __name__ == "__main__":
    main()
