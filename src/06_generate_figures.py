#!/usr/bin/env python3
"""Generate 5 publication-grade multi-omics figures (300 DPI PNG + editable SVG).

Style: Nature/Cell clean aesthetic, Arial/Liberation Sans/DejaVu Sans typography,
colorblind-safe Okabe-Ito palette for Axis 1/2/3, zero chart junk, missing mass-spec
values explicitly hatched/labeled ND (never 0).

Outputs in figures/:
  - Fig1_MultiOmic_Landscape.{png,svg}
  - Fig2_Decoupling_Quadrant.{png,svg}
  - Fig3_CoExpression_and_Phospho.{png,svg}
  - Fig4_SingleCell_and_Network.{png,svg}
  - Fig5_Clinical_Replication.{png,svg}
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.lines as mlines
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from lifelines import KaplanMeierFitter
from matplotlib.colors import LinearSegmentedColormap, Normalize, TwoSlopeNorm
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import squareform

REPO_ROOT = Path(__file__).resolve().parent.parent
CBIO_DIR = REPO_ROOT / "data" / "raw" / "01_cbioportal"
PROC_DIR = REPO_ROOT / "data" / "processed"
TISCH_MATRIX = REPO_ROOT / "data" / "raw" / "04_tisch2" / "tisch2_3cohorts_18genes_celltype_matrix.tsv"
EXT_DIR = REPO_ROOT / "data" / "raw" / "05_cgga"
FIG_DIR = REPO_ROOT / "figures"

# Global Okabe-Ito palette (colorblind-safe)
AXIS_COLORS = {
    "Synaptic": "#D55E00",        # Vermilion
    "Axis1_Synaptic": "#D55E00",
    "Glymphatic-BBB": "#0072B2",  # Blue
    "Axis2_Glymphatic_BBB": "#0072B2",
    "Mechanobiology": "#009E73",  # Bluish green
    "Axis3_Mechanobiology": "#009E73",
}
AXIS_LABELS = {
    "Synaptic": "Axis 1: Synaptic Hijacking",
    "Glymphatic-BBB": "Axis 2: Glymphatic & BBB",
    "Mechanobiology": "Axis 3: Mechanobiology",
}
DIV_CMAP = LinearSegmentedColormap.from_list("div_rb", ["#2166AC", "#67A9CF", "#F7F7F7", "#EF8A62", "#B2182B"])
UP_COLOR = "#B2182B"
DN_COLOR = "#2166AC"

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

# Global Matplotlib style
plt.rcParams.update(
    {
        "font.family": "serif",
        "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"],
        "font.size": 9.0,
        "axes.titlesize": 11.0,
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.2,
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


def save_fig(fig: plt.Figure, name: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_path = FIG_DIR / f"{name}.png"
    svg_path = FIG_DIR / f"{name}.svg"
    fig.savefig(png_path, dpi=600, bbox_inches="tight", pad_inches=0.10, facecolor="white")
    fig.savefig(svg_path, dpi=600, bbox_inches="tight", pad_inches=0.10, facecolor="white")
    plt.close(fig)
    print(f"Saved {png_path.name} ({png_path.stat().st_size / 1024:.0f} KB) & {svg_path.name} ({svg_path.stat().st_size / 1024:.0f} KB)")


def fmt_p(v: float) -> str:
    if pd.isna(v):
        return "NA"
    if v < 1e-4:
        return f"{v:.1e}"
    return f"{v:.3f}" if v >= 0.01 else f"{v:.4f}"


def sort_genes(df: pd.DataFrame, col: str = "gene") -> pd.DataFrame:
    out = df.copy()
    out["_ord"] = out[col].map(ORDER_IDX)
    return out.sort_values("_ord").drop(columns=["_ord"]).reset_index(drop=True)


# =====================================================================
# FIGURE 1: 18-Gene Multi-Omic Landscape Overview
# =====================================================================
def make_fig1() -> None:
    t1 = sort_genes(pd.read_csv(REPO_ROOT / "reports" / "Table1_Master_MultiOmics_Matrix.csv"), col="Gene")
    n_g = len(t1)

    fig = plt.figure(figsize=(14.0, 8.2))
    gs = gridspec.GridSpec(
        2, 8,
        height_ratios=[18, 1.05],
        width_ratios=[1.10, 1.15, 1.15, 1.05, 1.0, 1.0, 1.0, 2.25],
        wspace=0.10,
        hspace=0.22,
    )

    # Row-strip axis color bar
    ax_axis = fig.add_subplot(gs[0, 0])
    ax_rna = fig.add_subplot(gs[0, 1])
    ax_prot = fig.add_subplot(gs[0, 2])
    ax_rho = fig.add_subplot(gs[0, 3])
    ax_phos = fig.add_subplot(gs[0, 4])
    ax_cmut = fig.add_subplot(gs[0, 5])
    ax_tmut = fig.add_subplot(gs[0, 6])
    ax_cls = fig.add_subplot(gs[0, 7])

    y_pos = np.arange(n_g)[::-1]  # top = NLGN3 (17), bottom = ITGB1 (0)

    # Axis color strip + gene labels + axis group labels (well separated horizontally)
    ax_axis.set_xlim(-10.0, 1.0)
    ax_axis.set_ylim(-0.55, n_g - 0.45)
    for i, r in t1.iterrows():
        y = y_pos[i]
        ax_axis.add_patch(mpatches.Rectangle((0, y - 0.48), 1, 0.96, facecolor=AXIS_COLORS[r["Axis"]], edgecolor="white", linewidth=0.6))
        ax_axis.text(-0.22, y, r["Gene"], ha="right", va="center", fontsize=8.3, fontweight="bold", color="#000000")
    for grp_lbl, idxs in [("Axis 1\nSynaptic", [0, 5]), ("Axis 2\nGlymph-BBB", [6, 11]), ("Axis 3\nMechano", [12, 17])]:
        ym = (y_pos[idxs[0]] + y_pos[idxs[1]]) / 2
        ax_axis.text(-5.80, ym, grp_lbl, ha="right", va="center", fontsize=7.8, fontweight="bold", color=AXIS_COLORS[t1.loc[idxs[0], "Axis"]])
    ax_axis.axis("off")

    def draw_tile_ax(ax: plt.Axes, title: str, show_genes: bool = False) -> None:
        ax.set_xlim(0, 1)
        ax.set_ylim(-0.55, n_g - 0.45)
        ax.set_xticks([])
        ax.set_title(title, fontsize=8.7, fontweight="bold", pad=8, color="#000000")
        for sp in ax.spines.values():
            sp.set_visible(False)
        for div_i in (5, 11):
            y_line = (y_pos[div_i] + y_pos[div_i + 1]) / 2
            ax.axhline(y_line, color="#000000", linewidth=1.15, zorder=5)
        if show_genes:
            ax.set_yticks(y_pos)
            ax.set_yticklabels([f"{g}" for g in t1["Gene"]], fontsize=8.6, fontweight="bold")
            ax.tick_params(axis="y", length=0, pad=5)
        else:
            ax.set_yticks([])

    # 1. Xena RNA log2FC
    norm_rna = TwoSlopeNorm(vmin=-3.5, vcenter=0.0, vmax=3.5)
    draw_tile_ax(ax_rna, "Xena RNA\nlog2FC\n(GBM vs Norm)", show_genes=False)

    for i, r in t1.iterrows():
        y = y_pos[i]
        v = float(r["Xena_RNA_LFC_AllNorm"])
        fc = DIV_CMAP(norm_rna(np.clip(v, -3.5, 3.5)))
        ax_rna.add_patch(mpatches.Rectangle((0.02, y - 0.46), 0.96, 0.92, facecolor=fc, edgecolor="white", linewidth=0.7))
        star = "*" if r["Xena_RNA_Call"] in ("Up", "Down") else ""
        dag = "ᵃ" if r["Gene"] == "TRPV4" else ""
        tc = "white" if abs(v) >= 2.0 else "#0F172A"
        ax_rna.text(0.5, y, f"{v:+.2f}{star}{dag}", ha="center", va="center", fontsize=7.5, fontweight=("bold" if star else "normal"), color=tc)

    # 2. UALCAN CPTAC Total Protein dZ
    norm_prot = TwoSlopeNorm(vmin=-4.2, vcenter=0.0, vmax=4.2)
    draw_tile_ax(ax_prot, "CPTAC Protein\nΔMedian Z\n(n=99 vs 10)")
    for i, r in t1.iterrows():
        y = y_pos[i]
        st = str(r["UALCAN_Prot_Status"])
        if "Not Detected" in st:
            ax_prot.add_patch(mpatches.Rectangle((0.02, y - 0.46), 0.96, 0.92, facecolor="#CBD5E1", edgecolor="#94A3B8", linewidth=0.6, hatch="///"))
            ax_prot.text(0.5, y, "ND", ha="center", va="center", fontsize=7.2, fontweight="bold", color="#111111")
        elif "Not Available" in st:
            ax_prot.add_patch(mpatches.Rectangle((0.02, y - 0.46), 0.96, 0.92, facecolor="#F1F5F9", edgecolor="#94A3B8", linewidth=0.6, hatch="..."))
            ax_prot.text(0.5, y, "N/Aᵇ", ha="center", va="center", fontsize=7.1, fontweight="bold", color="#1A1A1A")
        else:
            v = float(r["UALCAN_Prot_dZ"])
            fc = DIV_CMAP(norm_prot(np.clip(v, -4.2, 4.2)))
            ax_prot.add_patch(mpatches.Rectangle((0.02, y - 0.46), 0.96, 0.92, facecolor=fc, edgecolor="white", linewidth=0.7))
            star = "*" if r["UALCAN_Prot_Dir"] in ("Up", "Down") else ""
            tc = "white" if abs(v) >= 2.2 else "#0F172A"
            ax_prot.text(0.5, y, f"{v:+.2f}{star}", ha="center", va="center", fontsize=7.5, fontweight=("bold" if star else "normal"), color=tc)

    # 3. CPTAC Spearman rho
    cmap_rho = plt.cm.YlGnBu
    norm_rho = Normalize(vmin=0.2, vmax=0.95)
    draw_tile_ax(ax_rho, "CPTAC Paired\nSpearman ρ\n(mRNA–Prot)")
    for i, r in t1.iterrows():
        y = y_pos[i]
        if pd.isna(r["CPTAC_Spearman_rho"]):
            ax_rho.add_patch(mpatches.Rectangle((0.02, y - 0.46), 0.96, 0.92, facecolor="#CBD5E1", edgecolor="#94A3B8", linewidth=0.6, hatch="///"))
            ax_rho.text(0.5, y, "ND", ha="center", va="center", fontsize=7.2, fontweight="bold", color="#111111")
        else:
            v = float(r["CPTAC_Spearman_rho"])
            fc = cmap_rho(norm_rho(np.clip(v, 0.2, 0.95)))
            ax_rho.add_patch(mpatches.Rectangle((0.02, y - 0.46), 0.96, 0.92, facecolor=fc, edgecolor="white", linewidth=0.7))
            tc = "white" if v >= 0.65 else "#0F172A"
            ax_rho.text(0.5, y, f"{v:.2f}*", ha="center", va="center", fontsize=7.5, fontweight="bold", color=tc)

    # 4. Phosphosite Count (cBioPortal; mark ND cleanly, note ITGB1 UALCAN T777)
    cmap_phos = plt.cm.Purples
    norm_phos = Normalize(vmin=0, vmax=28)
    draw_tile_ax(ax_phos, "Phosphosites\nCount\n(cBioPortal)")
    for i, r in t1.iterrows():
        y = y_pos[i]
        ps = str(r["cBio_Phosphosites_n"])
        if ps == "Not Detected":
            ax_phos.add_patch(mpatches.Rectangle((0.02, y - 0.46), 0.96, 0.92, facecolor="#CBD5E1", edgecolor="#94A3B8", linewidth=0.6, hatch="///"))
            lbl = "NDᶜ" if r["Gene"] == "ITGB1" else "ND"
            ax_phos.text(0.5, y, lbl, ha="center", va="center", fontsize=7.1, fontweight="bold", color="#111111")
        else:
            v = int(float(ps))
            fc = cmap_phos(norm_phos(np.clip(v, 0, 28)))
            ax_phos.add_patch(mpatches.Rectangle((0.02, y - 0.46), 0.96, 0.92, facecolor=fc, edgecolor="white", linewidth=0.7))
            tc = "white" if v >= 16 else "#0F172A"
            ax_phos.text(0.5, y, f"{v}", ha="center", va="center", fontsize=7.5, fontweight="bold", color=tc)

    # 5 & 6. Somatic Mutation % (CPTAC-GBM n=99, TCGA-GBM n=397)
    cmap_mut = plt.cm.Oranges
    norm_mut = Normalize(vmin=0, vmax=8.0)
    for ax_m, col_m, ttl in [
        (ax_cmut, "CPTAC-GBM\nMut %\n(n=99)", "CPTAC_Mut_Pct_n99"),
        (ax_tmut, "TCGA-GBM\nMut %\n(n=397)", "TCGA_GBM_Mut_Pct_n397"),
    ]:
        pass
    for ax_m, ttl, col_m in [
        (ax_cmut, "CPTAC-GBM\nMut %\n(n=99)", "CPTAC_Mut_Pct_n99"),
        (ax_tmut, "TCGA-GBM\nMut %\n(n=397)", "TCGA_GBM_Mut_Pct_n397"),
    ]:
        draw_tile_ax(ax_m, ttl)
        for i, r in t1.iterrows():
            y = y_pos[i]
            v = float(r[col_m])
            fc = cmap_mut(norm_mut(np.clip(v, 0, 8.0)))
            ax_m.add_patch(mpatches.Rectangle((0.02, y - 0.46), 0.96, 0.92, facecolor=fc, edgecolor="white", linewidth=0.7))
            ax_m.text(0.5, y, f"{v:.1f}%", ha="center", va="center", fontsize=7.4, color="#000000")

    # 7. Decoupling classification badge strip
    draw_tile_ax(ax_cls, "Regulatory Decoupling\nClassification")
    cls_palette = {
        "Opposite-Direction Decoupling": ("#FDE2E1", "#991B1B"),
        "Transcriptomically Masked": ("#FEF3C7", "#92400E"),
        "Buffered / Attenuated Protein": ("#F3E8FF", "#6B21A8"),
        "Concordant Dir / Low Coupling": ("#FFEDD5", "#9A3412"),
        "Concordant Remodeling": ("#DCFCE7", "#166534"),
        "Unchanged / NS Both Layers": ("#F1F5F9", "#334155"),
        "Proteome Not Detected (RNA-Only)": ("#E2E8F0", "#475569"),
        "Weak Coupling (UALCAN GBM NA)": ("#E2E8F0", "#475569"),
    }
    short_lbl = {
        "Opposite-Direction Decoupling": "Opposite-Dir Decoupled",
        "Transcriptomically Masked": "Transcriptomically Masked",
        "Buffered / Attenuated Protein": "Buffered (RNA Up / Prot NS)",
        "Concordant Dir / Low Coupling": "Concordant / Low ρ (0.31)",
        "Concordant Remodeling": "Concordant Remodeling",
        "Unchanged / NS Both Layers": "NS Both Layers",
        "Proteome Not Detected (RNA-Only)": "Proteome Not Detected",
        "Weak Coupling (UALCAN GBM NA)": "Low ρ / UALCAN GBM N/A",
    }
    for i, r in t1.iterrows():
        y = y_pos[i]
        cls = r["Decoupling_Class"]
        bg, fg = cls_palette[cls]
        ax_cls.add_patch(mpatches.FancyBboxPatch((0.03, y - 0.36), 0.94, 0.72, boxstyle="round,pad=0.02,rounding_size=0.08", facecolor=bg, edgecolor=fg, linewidth=0.55))
        ax_cls.text(0.5, y, short_lbl[cls], ha="center", va="center", fontsize=6.9, fontweight="bold", color=fg)

    # Bottom colorbars aligned beneath their tracks
    for col_idx, cmap_cb, norm_cb, lbl_cb, ticks in [
        (1, DIV_CMAP, norm_rna, "log2FC", [-3, 0, 3]),
        (2, DIV_CMAP, norm_prot, "ΔMedian Z", [-4, 0, 4]),
        (3, cmap_rho, norm_rho, "Spearman ρ", [0.2, 0.55, 0.9]),
        (4, cmap_phos, norm_phos, "Sites (n)", [0, 14, 28]),
        (5, cmap_mut, norm_mut, "Mut %", [0, 4, 8]),
    ]:
        span = gs[1, col_idx] if col_idx != 5 else gs[1, 5:7]
        cax = fig.add_subplot(span)
        sm = plt.cm.ScalarMappable(cmap=cmap_cb, norm=norm_cb)
        sm.set_array([])
        cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
        cb.set_ticks(ticks)
        if col_idx == 4:
            cb.ax.set_xticklabels(["0", "14", "≥28"])
        cb.ax.tick_params(labelsize=6.8, length=2, pad=1.5)
        cb.set_label(lbl_cb, fontsize=7.0, labelpad=1.5)
        cb.outline.set_linewidth(0.5)

    fig.suptitle(
        "Multi-Omic Landscape of the 18-Gene Neuro-Glial-Vascular Unit Panel in Human Glioblastoma",
        fontsize=12.6, fontweight="bold", y=0.975, color="#000000",
    )
    fig.text(
        0.5, 0.015,
        "Sources: UCSC Xena Toil (GBM n=153 vs GTEx+TCGA Normal n=1,157; *|log2FC|≥1 & BH-FDR q<0.01), UALCAN CPTAC-GBM (Tumor n=99 vs Normal n=10; *p<0.05), "
        "cBioPortal gbm_cptac_2021 (n=99, CLDN5 n=81; *all 16 pass BH-FDR q<0.05), TCGA-GBM (n=397).\n"
        "ND = Not Detected in CPTAC-GBM mass-spec (never imputed as 0).  ᵃTRPV4 low-abundance pseudocount sensitivity: TPM+1 log2FC=+0.49.  "
        "ᵇCLDN5 absent in UALCAN CPTAC-GBM (supplemental GBMex n=18 vs 199: NS, p=0.54).  ᶜITGB1 phospho absent in cBioPortal; T777 Up (p=0.019) present in UALCAN.",
        ha="center", va="bottom", fontsize=6.6, color="#1A1A1A", linespacing=1.35,
    )
    fig.subplots_adjust(left=0.105, right=0.97, top=0.875, bottom=0.105)
    save_fig(fig, "Fig1_MultiOmic_Landscape")


# =====================================================================
# FIGURE 2: RNA vs Protein Decoupling Quadrant + Spearman Rho Lollipop
# =====================================================================
def make_fig2() -> None:
    t1 = sort_genes(pd.read_csv(REPO_ROOT / "reports" / "Table1_Master_MultiOmics_Matrix.csv"), col="Gene")

    fig = plt.figure(figsize=(13.2, 6.2))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.22, 1.0], wspace=0.28)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])

    # Panel A: Quadrant scatter (15 genes with BOTH Xena RNA and UALCAN CPTAC-GBM Protein)
    sc_df = t1[t1["UALCAN_Prot_dZ"].notna()].copy()
    ax_a.axvspan(-1.0, 1.0, color="#FEF9C3", alpha=0.38, zorder=0)
    # Discordant quadrants (RNA+ / Prot- and RNA- / Prot+)
    ax_a.add_patch(mpatches.Rectangle((1.0, -4.65), 2.7, 4.65, facecolor="#FEE2E2", alpha=0.38, zorder=0))
    ax_a.add_patch(mpatches.Rectangle((-4.1, 0.0), 3.1, 2.60, facecolor="#FEE2E2", alpha=0.38, zorder=0))
    ax_a.axhline(0, color="#64748B", linewidth=0.9, linestyle="--", zorder=1)
    ax_a.axvline(0, color="#64748B", linewidth=0.8, linestyle=":", zorder=1)
    ax_a.axvline(-1.0, color="#94A3B8", linewidth=0.8, linestyle="--", zorder=1)
    ax_a.axvline(1.0, color="#94A3B8", linewidth=0.8, linestyle="--", zorder=1)

    ax_a.text(2.35, -4.45, "Discordant\n(RNA Up / Prot Down)", ha="center", va="bottom", fontsize=7.3, fontweight="bold", color="#991B1B")
    ax_a.text(-2.55, 2.38, "Discordant\n(RNA Down / Prot Up)", ha="center", va="top", fontsize=7.3, fontweight="bold", color="#991B1B")
    ax_a.text(
        0.0, 2.38, "Masked zone\n(|log2FC| < 1)", ha="center", va="top", fontsize=7.0, color="#854D0E",
        bbox=dict(boxstyle="round,pad=0.16", facecolor="#FEFCE8", edgecolor="none", alpha=0.92), zorder=3,
    )
    ax_a.text(2.35, 2.38, "Concordant Up", ha="center", va="top", fontsize=7.3, fontweight="bold", color="#166534")
    ax_a.text(-2.55, -4.35, "Concordant Down", ha="center", va="bottom", fontsize=7.3, fontweight="bold", color="#166534")

    # Hand-tuned clean label offsets (dx, dy in data coords) to guarantee ZERO overlap
    offsets = {
        "NLGN3": (0.20, -0.35),
        "GJA1": (0.18, -0.45),
        "AQP4": (0.16, -0.40),
        "DLG4": (-0.05, -0.42),
        "GRIA2": (-0.65, 0.30),
        "HOMER1": (-0.75, -0.40),
        "SYN1": (-0.10, 0.38),
        "SNTA1": (-0.62, -0.40),
        "DAG1": (0.18, 0.25),
        "DMD": (-0.42, -0.42),
        "TJP1": (-0.52, 0.38),
        "PIEZO1": (0.18, -0.32),
        "YAP1": (-0.30, 0.38),
        "WWTR1": (0.05, -0.36),
        "ITGB1": (0.16, -0.25),
    }

    for _, r in sc_df.iterrows():
        x = float(r["Xena_RNA_LFC_AllNorm"])
        y = float(r["UALCAN_Prot_dZ"])
        cls = r["Decoupling_Class"]
        col = AXIS_COLORS[r["Axis"]]
        if cls == "Opposite-Direction Decoupling":
            marker, sz, ec, lw = "o", 125, "#0F172A", 1.8
        elif cls == "Transcriptomically Masked":
            marker, sz, ec, lw = "D", 95, "#0F172A", 1.4
        elif cls in ("Buffered / Attenuated Protein", "Unchanged / NS Both Layers"):
            marker, sz, ec, lw = "s", 80, col, 1.5
            col_fill = "white"
        else:
            marker, sz, ec, lw = "o", 85, "white", 0.9
        fc = "white" if cls in ("Buffered / Attenuated Protein", "Unchanged / NS Both Layers") else col
        ax_a.scatter(x, y, s=sz, marker=marker, facecolor=fc, edgecolor=ec, linewidth=lw, zorder=4)

        dx, dy = offsets[r["Gene"]]
        bold = cls in ("Opposite-Direction Decoupling", "Transcriptomically Masked")
        ax_a.annotate(
            r["Gene"],
            xy=(x, y),
            xytext=(x + dx, y + dy),
            fontsize=8.0 if bold else 7.4,
            fontweight="bold" if bold else "normal",
            color="#991B1B" if cls == "Opposite-Direction Decoupling" else ("#78350F" if cls == "Transcriptomically Masked" else "#0F172A"),
            ha="center", va="center",
            arrowprops=dict(arrowstyle="-", color="#94A3B8", lw=0.6, shrinkA=2, shrinkB=4),
            zorder=5,
        )

    ax_a.text(
        0.025, 0.80,
        "Omitted (no UALCAN GBM ΔZ):\n• CLDN5 (cBioProt ρ=0.39; GBMex NS)\n• PIEZO2 & TRPV4 (Not Detected)",
        transform=ax_a.transAxes, fontsize=6.5, color="#111111", va="top", ha="left",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#666666", lw=0.6, alpha=0.95),
    )

    ax_a.set_xlim(-4.0, 3.65)
    ax_a.set_ylim(-4.75, 2.55)
    ax_a.set_xlabel("Xena Toil RNA log2FC (GBM n=153 vs. Normal Brain n=1,157)")
    ax_a.set_ylabel("UALCAN CPTAC-GBM Total Protein ΔMedian Z (n=99 vs. 10)")
    ax_a.set_title("A. Bulk RNA–Protein Decoupling Quadrants (n=15 genes)", loc="left", fontweight="bold", pad=10)

    # Compact legend above/inside top-left of A
    leg_elems = [
        mlines.Line2D([], [], marker="o", color="w", label="Axis 1: Synaptic", markerfacecolor=AXIS_COLORS["Synaptic"], markersize=7.5),
        mlines.Line2D([], [], marker="o", color="w", label="Axis 2: Glymphatic-BBB", markerfacecolor=AXIS_COLORS["Glymphatic-BBB"], markersize=7.5),
        mlines.Line2D([], [], marker="o", color="w", label="Axis 3: Mechanobiology", markerfacecolor=AXIS_COLORS["Mechanobiology"], markersize=7.5),
        mlines.Line2D([], [], marker="o", color="w", label="Opposite-Dir Decoupled", markerfacecolor="#94A3B8", markeredgecolor="#000000", markeredgewidth=1.5, markersize=8),
        mlines.Line2D([], [], marker="D", color="w", label="Transcriptomically Masked", markerfacecolor="#94A3B8", markeredgecolor="#000000", markeredgewidth=1.2, markersize=6.8),
        mlines.Line2D([], [], marker="s", color="w", label="Protein NS", markerfacecolor="white", markeredgecolor="#1A1A1A", markeredgewidth=1.3, markersize=6.8),
    ]
    ax_a.legend(handles=leg_elems, loc="lower left", bbox_to_anchor=(0.0, 1.09), ncol=3, frameon=False, handletextpad=0.3, columnspacing=0.9, fontsize=7.0)

    # Panel B: Ranked Spearman rho lollipop chart (16 detected + 2 ND at bottom)
    det = t1[t1["CPTAC_Spearman_rho"].notna()].sort_values("CPTAC_Spearman_rho", ascending=True).copy()
    nd = t1[t1["CPTAC_Spearman_rho"].isna()].copy()
    b_df = pd.concat([nd, det], ignore_index=True)
    y_b = np.arange(len(b_df))

    ax_b.axvline(0.40, color="#DC2626", linestyle="--", linewidth=0.9, alpha=0.8, zorder=1)
    ax_b.text(0.40, 17.75, "Weak coupling (ρ < 0.40)", fontsize=6.8, color="#DC2626", va="bottom", ha="center")

    for i, r in b_df.iterrows():
        y = y_b[i]
        if pd.isna(r["CPTAC_Spearman_rho"]):
            ax_b.scatter(0.0, y, s=46, marker="x", color="#64748B", linewidth=1.6, zorder=3)
            ax_b.text(0.04, y, "Not Detected in CPTAC-GBM", va="center", ha="left", fontsize=7.2, style="italic", color="#1A1A1A")
        else:
            rho = float(r["CPTAC_Spearman_rho"])
            q = float(r["CPTAC_Spearman_FDR_q"])
            col = AXIS_COLORS[r["Axis"]]
            ax_b.hlines(y, 0.0, rho, color=col, linewidth=2.2, alpha=0.85, zorder=2)
            ax_b.scatter(rho, y, s=75, color=col, edgecolor="white", linewidth=0.8, zorder=4)
            n_tag = " (n=81)" if r["Gene"] == "CLDN5" else ""
            ax_b.text(rho + 0.025, y, f"{rho:.2f}  (q={fmt_p(q)}){n_tag}", va="center", ha="left", fontsize=6.9, color="#000000")

    ax_b.set_yticks(y_b)
    ax_b.set_yticklabels(b_df["Gene"], fontsize=8.2, fontweight="bold")
    ax_b.set_xlim(-0.02, 1.24)
    ax_b.set_ylim(-0.75, len(b_df) + 0.55)
    ax_b.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax_b.set_xlabel("CPTAC-GBM Paired mRNA–Protein Spearman ρ (n=99, CLDN5 n=81)")
    ax_b.set_title("B. Patient-Level mRNA–Protein Coupling (m=16 BH-FDR)", loc="left", fontweight="bold", pad=10)
    ax_b.grid(axis="x", color="#CBD5E1", linewidth=0.6, zorder=0)

    fig.subplots_adjust(left=0.07, right=0.98, top=0.80, bottom=0.11)
    save_fig(fig, "Fig2_Decoupling_Quadrant")


# =====================================================================
# FIGURE 3: CPTAC-GBM Protein Co-Expression Clustermap + Phosphosites
# =====================================================================
def make_fig3() -> None:
    # Load raw CPTAC protein quantification matrix (16 detected proteins x 99 patients)
    prot_raw = pd.read_csv(CBIO_DIR / "gbm_cptac_2021_protein_quantification_log2_18genes.tsv", sep="\t")
    pw = prot_raw.pivot_table(index="patientId", columns="hugoGeneSymbol", values="value")
    axis_map = {g: a for a, g in GENE_ORDER}
    corr = pw.corr(method="spearman")  # pairwise complete observations (n=99; CLDN5 n=81)
    # Symmetrize & clip for numerical stability
    cmat = corr.to_numpy().copy()
    np.fill_diagonal(cmat, 1.0)
    dist = np.clip(1.0 - cmat, 0.0, 2.0)
    np.fill_diagonal(dist, 0.0)
    link = linkage(squareform(dist, checks=False), method="average")
    dend_order = dendrogram(link, no_plot=True)["leaves"]
    genes_ord = [corr.columns[i] for i in dend_order]
    cmat_ord = corr.loc[genes_ord, genes_ord].to_numpy()

    fig = plt.figure(figsize=(14.4, 7.2))
    gs_outer = gridspec.GridSpec(1, 2, width_ratios=[1.12, 1.0], wspace=0.33)

    # Panel A subgrid: dendrogram top, axis bar top/left, heatmap, colorbar bottom
    gs_a = gridspec.GridSpecFromSubplotSpec(
        5, 3, subplot_spec=gs_outer[0, 0],
        height_ratios=[0.92, 0.22, 5.05, 0.92, 0.26],
        width_ratios=[0.24, 5.5, 0.1],
        hspace=0.03, wspace=0.03,
    )
    ax_dend = fig.add_subplot(gs_a[0, 1])
    ax_top_bar = fig.add_subplot(gs_a[1, 1])
    ax_left_bar = fig.add_subplot(gs_a[2, 0])
    ax_hm = fig.add_subplot(gs_a[2, 1])
    ax_cb = fig.add_subplot(gs_a[4, 1])

    dendrogram(link, ax=ax_dend, color_threshold=0, above_threshold_color="#1A1A1A", no_labels=True)
    ax_dend.axis("off")
    ax_dend.set_title("A. CPTAC-GBM 16-Protein Spearman Co-Expression (n=99)", loc="left", fontweight="bold", pad=6, fontsize=10.3)

    n_p = len(genes_ord)
    for idx, g in enumerate(genes_ord):
        col = AXIS_COLORS[axis_map[g]]
        ax_top_bar.add_patch(mpatches.Rectangle((idx - 0.5, 0), 1, 1, facecolor=col, edgecolor="white", lw=0.6))
        ax_left_bar.add_patch(mpatches.Rectangle((0, n_p - 1 - idx - 0.5), 1, 1, facecolor=col, edgecolor="white", lw=0.6))
    ax_top_bar.set_xlim(-0.5, n_p - 0.5); ax_top_bar.set_ylim(0, 1); ax_top_bar.axis("off")
    ax_left_bar.set_xlim(0, 1); ax_left_bar.set_ylim(-0.5, n_p - 0.5)
    for sp in ax_left_bar.spines.values():
        sp.set_visible(False)
    ax_left_bar.set_xticks([])
    ax_left_bar.set_yticks(np.arange(n_p))
    ax_left_bar.set_yticklabels(genes_ord[::-1], fontsize=7.6, fontweight="bold")
    ax_left_bar.tick_params(axis="y", length=0, pad=4)

    im = ax_hm.imshow(cmat_ord, cmap=DIV_CMAP, vmin=-1.0, vmax=1.0, aspect="auto")
    ax_hm.set_xticks(np.arange(n_p))
    ax_hm.set_xticklabels(genes_ord, rotation=90, fontsize=7.6, fontweight="bold")
    ax_hm.set_yticks([])
    ax_hm.tick_params(axis="x", length=0, pad=3)
    for sp in ax_hm.spines.values():
        sp.set_visible(True); sp.set_linewidth(0.5); sp.set_color("#CBD5E1")
    for r_i in range(n_p):
        for c_i in range(n_p):
            val = cmat_ord[r_i, c_i]
            tc = "white" if abs(val) >= 0.62 else "#1E293B"
            ax_hm.text(c_i, r_i, f"{val:.1f}" if r_i != c_i else "1", ha="center", va="center", fontsize=5.3, color=tc)

    cb = fig.colorbar(im, cax=ax_cb, orientation="horizontal")
    cb.set_ticks([-1, -0.5, 0, 0.5, 1])
    cb.ax.tick_params(labelsize=7.0, length=2, pad=1)
    cb.set_label("Pairwise Spearman ρ (PIEZO2 & TRPV4 Not Detected; CLDN5 n=81)", fontsize=7.2, labelpad=2)
    cb.outline.set_linewidth(0.5)

    # Panel B: Curated top significant UALCAN phosphosite shifts (highlighting TJP1 bimodal, GJA1 S255, PIEZO1, YAP1, ITGB1 T777, DLG4, SYN1, NLGN3)
    ph = pd.read_csv(PROC_DIR / "step2_ualcan_cptac_all_phosphosites.csv")
    ph_sig = ph[(ph["status"] == "OK") & (ph["direction"].isin(["Up", "Down"]))].copy()
    ph_sig = ph_sig.sort_values("p_value_float").drop_duplicates(subset=["gene", "site", "delta_median_z", "direction"])

    # Select clean representative significant sites per gene
    select_spec = [
        ("NLGN3", 1),
        ("DLG4", 3),
        ("SYN1", 2),
        ("GJA1", 3),
        ("TJP1", 6),     # all 6 significant (5 Up + S368S370 Down!)
        ("PIEZO1", 2),   # S1391 Down + S1646 Up
        ("YAP1", 2),     # S61 Up + S251 Down
        ("WWTR1", 1),    # S58 Up
        ("ITGB1", 1),    # T777 Up
    ]
    rows_b = []
    for g, k in select_spec:
        sub = ph_sig[ph_sig["gene"] == g].sort_values("p_value_float").head(k).copy()
        # Sort within gene by delta_median_z descending so Up/Down contrast pops visually
        sub = sub.sort_values("delta_median_z", ascending=True)
        rows_b.append(sub)
    b_df = pd.concat(rows_b, ignore_index=True)

    ax_b = fig.add_subplot(gs_outer[0, 1])
    y_pos = np.arange(len(b_df))
    neglogp = -np.log10(b_df["p_value_float"].to_numpy(dtype=float))
    sizes = np.clip(neglogp, 1.5, 35.0) * 6.5 + 22

    # Horizontal gene-group bands
    prev_g = None
    band_start = 0
    band_idx = 0
    for i, r in b_df.iterrows():
        if prev_g is not None and r["gene"] != prev_g:
            if band_idx % 2 == 1:
                ax_b.axhspan(band_start - 0.5, i - 0.5, color="#F1F5F9", zorder=0)
            ax_b.axhline(i - 0.5, color="#CBD5E1", linewidth=0.6, zorder=1)
            band_start = i
            band_idx += 1
        prev_g = r["gene"]
    if band_idx % 2 == 1:
        ax_b.axhspan(band_start - 0.5, len(b_df) - 0.5, color="#F1F5F9", zorder=0)

    ax_b.axvline(0, color="#111111", linewidth=0.9, linestyle="--", zorder=2)
    for i, r in b_df.iterrows():
        dz = float(r["delta_median_z"])
        col = UP_COLOR if dz > 0 else DN_COLOR
        ax_b.hlines(y_pos[i], 0, dz, color=col, linewidth=1.6, alpha=0.8, zorder=2)
        ax_b.scatter(dz, y_pos[i], s=sizes[i], color=col, edgecolor="white", linewidth=0.7, zorder=4)
        offset = 0.14 if dz >= 0 else -0.14
        ha = "left" if dz >= 0 else "right"
        ax_b.text(dz + offset, y_pos[i], f"p={fmt_p(r['p_value_float'])}", va="center", ha=ha, fontsize=6.4, color="#111111")

    labels_b = [f"{r['gene']}  {r['site']}" for _, r in b_df.iterrows()]
    ax_b.set_yticks(y_pos)
    ax_b.set_yticklabels(labels_b, fontsize=7.6, fontweight="bold")
    # Color y-tick labels by axis
    for tick_lbl, (_, r) in zip(ax_b.get_yticklabels(), b_df.iterrows()):
        tick_lbl.set_color(AXIS_COLORS[r["axis"]])
    ax_b.set_xlim(-3.45, 3.05)
    ax_b.set_ylim(-0.6, len(b_df) - 0.4)
    ax_b.set_xlabel("Phosphosite ΔMedian Z-score (GBM Tumor n=99 vs. Normal n=10)")
    ax_b.set_title("B. Significant UALCAN Phosphosite Remodeling (raw p < 0.05)", loc="left", fontweight="bold", pad=10, fontsize=10.3)
    ax_b.grid(axis="x", color="#CBD5E1", linewidth=0.5, zorder=0)

    # Size + direction legend inside lower right/top
    leg_b = [
        mlines.Line2D([], [], marker="o", color="w", label="Hyperphosphorylated (Up)", markerfacecolor=UP_COLOR, markersize=7.5),
        mlines.Line2D([], [], marker="o", color="w", label="Hypophosphorylated (Down)", markerfacecolor=DN_COLOR, markersize=7.5),
        mlines.Line2D([], [], marker="o", color="w", label="-log10(p) = 2", markerfacecolor="#64748B", markersize=np.sqrt(2 * 6.5 + 22)),
        mlines.Line2D([], [], marker="o", color="w", label="-log10(p) = 10", markerfacecolor="#64748B", markersize=np.sqrt(10 * 6.5 + 22)),
        mlines.Line2D([], [], marker="o", color="w", label="-log10(p) ≥ 30", markerfacecolor="#64748B", markersize=np.sqrt(30 * 6.5 + 22)),
    ]
    ax_b.legend(handles=leg_b, loc="lower left", bbox_to_anchor=(0.0, -0.175), ncol=3, frameon=False, fontsize=6.9, handletextpad=0.35, columnspacing=0.9)

    fig.subplots_adjust(left=0.06, right=0.98, top=0.91, bottom=0.145)
    save_fig(fig, "Fig3_CoExpression_and_Phospho")


# =====================================================================
# FIGURE 4: TISCH2 Single-Cell Dotplot + Cross-Axis STRING Network
# =====================================================================
def make_fig4() -> None:
    tisch = pd.read_csv(TISCH_MATRIX, sep="\t")
    s4 = sort_genes(pd.read_csv(PROC_DIR / "step4_singlecell_celltype_map.csv"))
    edges = pd.read_csv(PROC_DIR / "step5a_string_all_edges_700.csv")

    fig = plt.figure(figsize=(14.6, 7.6))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.12, 1.05], wspace=0.22)

    # Panel A: Dotplot (GSE138794 5 cols + GSE84465 Neuron & OPC 2 cols)
    gs_a = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 0], height_ratios=[14, 0.55], hspace=0.28)
    ax_a = fig.add_subplot(gs_a[0, 0])
    ax_acb = fig.add_subplot(gs_a[1, 0])

    cols_g138 = ["Malignant", "Astrocyte", "Oligodendrocyte", "Endothelial", "Mono/Macro"]
    cols_g844 = ["Neuron", "OPC"]
    all_cols = [("Glioma_GSE138794", c, c.replace("Oligodendrocyte", "Oligo").replace("Endothelial", "Endo").replace("Mono/Macro", "Mono/\nMacro")) for c in cols_g138] + [
        ("Glioma_GSE84465", c, f"{c}\n(n={'20' if c=='Neuron' else 'OPC'})") for c in cols_g844
    ]
    # Check exact cell counts for labels
    n_lookup = {}
    for coh, ct, _ in all_cols:
        sub_n = tisch[(tisch["cohort"] == coh) & (tisch["cell_type"] == ct)]["n_cells"].dropna()
        n_lookup[(coh, ct)] = int(sub_n.iloc[0]) if len(sub_n) else 0

    cmap_sc = plt.cm.YlOrRd
    norm_sc = Normalize(vmin=0.0, vmax=2.4)
    y_pos = np.arange(len(GENES))[::-1]

    # Axis left color bar
    for i, (ax_name, g) in enumerate(GENE_ORDER):
        ax_a.add_patch(mpatches.Rectangle((-0.62, y_pos[i] - 0.45), 0.14, 0.9, facecolor=AXIS_COLORS[ax_name], edgecolor="none", clip_on=False))

    # Vertical separator between GSE138794 and GSE84465
    ax_a.axvline(4.5, color="#000000", linewidth=1.2, linestyle="--", zorder=2)
    ax_a.text(2.0, len(GENES) - 0.05, "GSE138794 (n=18,458 cells)", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color="#111111")
    ax_a.text(5.5, len(GENES) - 0.05, "GSE84465\nref.", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#111111")

    for div_i in (5, 11):
        ax_a.axhline((y_pos[div_i] + y_pos[div_i + 1]) / 2, color="#CBD5E1", linewidth=0.8, zorder=0)

    short_flag = {
        "NLGN3": "Survives (Decoup.)",
        "DLG4": "Low/Sparse",
        "GRIA2": "Neuron-Loss Conf.",
        "HOMER1": "Survives (Masked)",
        "SYN1": "Neuron-Loss Conf.",
        "GJA1": "Survives (Decoup.)",
        "AQP4": "Survives (Decoup.)",
        "SNTA1": "Survives (Masked)",
        "DAG1": "Survives (Prot NS)",
        "DMD": "Survives (NS)",
        "CLDN5": "Vasc-Enriched",
        "TJP1": "Survives (Masked)",
        "PIEZO1": "Vasc-Enriched",
        "PIEZO2": "Prot ND",
        "TRPV4": "Prot ND",
        "YAP1": "Low/Sparse",
        "WWTR1": "Survives (Up)",
        "ITGB1": "Vasc-Enriched",
    }

    for i, g in enumerate(GENES):
        y = y_pos[i]
        for j, (coh, ct, _) in enumerate(all_cols):
            row_sub = tisch[(tisch["cohort"] == coh) & (tisch["gene"] == g) & (tisch["cell_type"] == ct)]
            if row_sub.empty or str(row_sub.iloc[0]["matrix_status"]) != "Present":
                ax_a.add_patch(mpatches.Rectangle((j - 0.4, y - 0.36), 0.8, 0.72, facecolor="#CBD5E1", edgecolor="#94A3B8", lw=0.5, hatch="///"))
                ax_a.text(j, y, "NA", ha="center", va="center", fontsize=6.0, fontweight="bold", color="#1A1A1A")
            else:
                pct = float(row_sub.iloc[0]["pct_expressing"])
                mean_v = float(row_sub.iloc[0]["mean_lncp10k"])
                sz = 14 + (pct / 100.0) * 195
                fc = cmap_sc(norm_sc(np.clip(mean_v, 0.0, 2.4)))
                ax_a.scatter(j, y, s=sz, facecolor=fc, edgecolor="#111111", linewidth=0.45, zorder=3)
        # Right annotation
        fl = short_flag[g]
        fc_txt = "#991B1B" if "Neuron-Loss" in fl else ("#166534" if "Decoup" in fl or "Masked" in fl else ("#0369A1" if "Vasc" in fl else "#475569"))
        ax_a.text(6.62, y, fl, ha="left", va="center", fontsize=6.8, fontweight=("bold" if "Decoup" in fl or "Neuron-Loss" in fl else "normal"), color=fc_txt)

    ax_a.set_xticks(np.arange(len(all_cols)))
    ax_a.set_xticklabels([f"{c.replace('Oligodendrocyte','Oligo').replace('Endothelial','Endo').replace('Mono/Macro','Mono/Mac')}\n(n={n_lookup[(coh,c)]:,})" for coh, c, _ in all_cols], fontsize=6.9, fontweight="bold")
    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels(GENES, fontsize=8.0, fontweight="bold")
    ax_a.tick_params(axis="y", length=0, pad=11)
    ax_a.tick_params(axis="x", length=0, pad=4)
    ax_a.set_xlim(-0.55, 8.75)
    ax_a.set_ylim(-0.6, len(GENES) - 0.15)
    for sp in ("top", "right"):
        ax_a.spines[sp].set_visible(False)
    ax_a.set_title("A. TISCH2 Single-Cell Expression & Confounding Audit", loc="left", fontweight="bold", pad=30, fontsize=10.3)

    sm = plt.cm.ScalarMappable(cmap=cmap_sc, norm=norm_sc)
    sm.set_array([])
    cb = fig.colorbar(sm, cax=ax_acb, orientation="horizontal")
    cb.set_ticks([0, 0.8, 1.6, 2.4])
    cb.ax.set_xticklabels(["0.0", "0.8", "1.6", "≥2.4"])
    cb.ax.tick_params(labelsize=6.8, length=2, pad=1)
    cb.set_label("Mean ln(CP10K+1)  |  Dot size = % cells expressing (20%, 60%, 100%); NA = Not in Matrix (TRPV4)", fontsize=6.8, labelpad=2)
    cb.outline.set_linewidth(0.5)

    # Panel B: Clean manually laid-out 3-cluster cross-axis STRING PPI network
    ax_b = fig.add_subplot(gs[0, 1])
    coords: dict[str, tuple[float, float]] = {
        # Axis 1: Synaptic (top-left cluster, GJA1 positioned as bridge toward Axis 2 & 3)
        "SYN1": (-2.45, 2.15),
        "GRIA2": (-2.55, 0.95),
        "NLGN3": (-1.55, 2.35),
        "HOMER1": (-1.35, 1.15),
        "DLG4": (-1.20, 0.25),
        "GJA1": (-0.25, 1.35),
        # Axis 2: Glymphatic-BBB (bottom cluster; TJP1 elevated at center hub!)
        "TJP1": (0.25, -0.15),
        "CLDN5": (1.55, -0.90),
        "AQP4": (-0.25, -1.30),
        "SNTA1": (-1.70, -1.80),
        "DAG1": (-0.65, -2.55),
        "DMD": (0.95, -2.35),
        # Axis 3: Mechanobiology (top-right cluster)
        "WWTR1": (1.45, 1.15),
        "YAP1": (2.55, 1.65),
        "ITGB1": (1.25, 2.35),
        "TRPV4": (2.40, 0.25),
        "PIEZO1": (3.15, -0.75),
        "PIEZO2": (3.15, 0.90),
    }

    # Subtle rounded shaded regions for the 3 axes
    ax_b.add_patch(mpatches.Ellipse((-1.60, 1.38), 3.15, 2.85, angle=-12, facecolor=AXIS_COLORS["Synaptic"], alpha=0.07, edgecolor=AXIS_COLORS["Synaptic"], linestyle=":", lw=1.0, zorder=0))
    ax_b.add_patch(mpatches.Ellipse((-0.10, -1.55), 4.25, 2.75, angle=4, facecolor=AXIS_COLORS["Glymphatic-BBB"], alpha=0.07, edgecolor=AXIS_COLORS["Glymphatic-BBB"], linestyle=":", lw=1.0, zorder=0))
    ax_b.add_patch(mpatches.Ellipse((2.25, 0.92), 2.70, 3.80, angle=-8, facecolor=AXIS_COLORS["Mechanobiology"], alpha=0.07, edgecolor=AXIS_COLORS["Mechanobiology"], linestyle=":", lw=1.0, zorder=0))

    ax_b.text(-2.75, 2.95, "Axis 1: Synaptic", fontsize=8.0, fontweight="bold", color=AXIS_COLORS["Synaptic"], ha="left")
    ax_b.text(-2.05, -2.95, "Axis 2: Glymphatic-BBB", fontsize=8.0, fontweight="bold", color=AXIS_COLORS["Glymphatic-BBB"], ha="left")
    ax_b.text(1.30, 2.95, "Axis 3: Mechanobiology", fontsize=8.0, fontweight="bold", color=AXIS_COLORS["Mechanobiology"], ha="left")

    # Draw edges first
    for _, er in edges.iterrows():
        ga, gb = er["gene_a"], er["gene_b"]
        x1, y1 = coords[ga]; x2, y2 = coords[gb]
        sc = float(er["combined_score"])
        ver = er["string_version"]
        bridge = bool(er["is_cross_axis_bridge"])
        lw = 0.9 + (sc - 0.65) * 6.5

        if ver == "v12.5":
            if bridge:
                ax_b.plot([x1, x2], [y1, y2], color="#000000", linewidth=max(2.0, lw), alpha=0.92, zorder=2)
                mx, my = (x1 + x2) / 2, (y1 + y2) / 2
                # Slight perpendicular nudge for readability
                dx_e, dy_e = x2 - x1, y2 - y1
                if {ga, gb} == {"DLG4", "TJP1"}:
                    mx, my = mx - 0.16, my - 0.20
                elif {ga, gb} == {"GJA1", "ITGB1"}:
                    mx, my = mx - 0.05, my + 0.22
                elif {ga, gb} == {"TJP1", "WWTR1"}:
                    mx, my = mx + 0.22, my - 0.08
                elif {ga, gb} == {"GJA1", "TJP1"}:
                    mx, my = mx + 0.26, my + 0.06
                ax_b.text(mx, my, f"{sc:.3f}", fontsize=6.2, fontweight="bold", color="#000000",
                          ha="center", va="center", bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="#666666", lw=0.4), zorder=5)
            else:
                ax_b.plot([x1, x2], [y1, y2], color="#64748B", linewidth=1.35, alpha=0.68, zorder=1)
        else:
            # Archival v11.5 AQP4 edges (distinct dashed slate/amber)
            if bridge:
                ax_b.plot([x1, x2], [y1, y2], color="#B45309", linewidth=2.0, linestyle="--", alpha=0.92, zorder=2)
                mx, my = (x1 + x2) / 2, (y1 + y2) / 2
                if {ga, gb} == {"AQP4", "TRPV4"}:
                    mx, my = mx + 0.02, my + 0.28
                elif {ga, gb} == {"AQP4", "GJA1"}:
                    mx, my = mx - 0.42, my + 0.22
                ax_b.text(mx, my, f"{sc:.3f}", fontsize=6.1, fontweight="bold", color="#92400E",
                          ha="center", va="center", bbox=dict(boxstyle="round,pad=0.13", facecolor="#FFFBEB", edgecolor="#F59E0B", lw=0.4), zorder=5)
            else:
                ax_b.plot([x1, x2], [y1, y2], color="#64748B", linewidth=1.15, linestyle="--", alpha=0.65, zorder=1)

    # Nodes
    axis_lookup = {g: a for a, g in GENE_ORDER}
    tri_hubs = {"TJP1", "GJA1"}
    for g, (x, y) in coords.items():
        col = AXIS_COLORS[axis_lookup[g]]
        if g in tri_hubs:
            ax_b.scatter(x, y, s=1450, facecolor=col, edgecolor="#000000", linewidth=2.3, zorder=4)
            ax_b.scatter(x, y, s=1880, facecolor="none", edgecolor="#F59E0B", linewidth=1.7, zorder=3)
        elif g == "AQP4":
            ax_b.scatter(x, y, s=1300, facecolor=col, edgecolor="#B45309", linewidth=2.1, linestyle="--", zorder=4)
        else:
            ax_b.scatter(x, y, s=1180, facecolor=col, edgecolor="white", linewidth=1.4, zorder=4)
        ax_b.text(x, y, g, ha="center", va="center", fontsize=5.8 if len(g) >= 6 else 6.4, fontweight="bold", color="white", zorder=6)

    leg_n = [
        mlines.Line2D([], [], color="#000000", lw=2.3, label="v12.5 cross axis bridge (score ≥ 0.70)"),
        mlines.Line2D([], [], color="#64748B", lw=1.4, label="v12.5 intra axis edge"),
        mlines.Line2D([], [], color="#B45309", lw=2.0, ls="--", label="v11.5 archival AQP4 bridge"),
        mlines.Line2D([], [], color="#64748B", lw=1.2, ls="--", label="v11.5 archival AQP4 intra axis"),
        mlines.Line2D([], [], marker="o", color="w", label="Tri axis hub (GJA1, TJP1)", markerfacecolor="#64748B", markeredgecolor="#F59E0B", markeredgewidth=1.8, markersize=8.5),
    ]
    ax_b.legend(handles=leg_n, loc="lower center", bbox_to_anchor=(0.5, -0.10), ncol=2, frameon=False, fontsize=6.9, handlelength=2.2, columnspacing=1.0)
    ax_b.set_xlim(-3.25, 3.85)
    ax_b.set_ylim(-3.15, 3.30)
    ax_b.axis("off")
    ax_b.set_title("B. Cross-Axis STRING PPI Network (score ≥ 700; 17/18 v12.5 + v11.5 AQP4)", loc="left", fontweight="bold", pad=30, fontsize=9.8)

    fig.subplots_adjust(left=0.075, right=0.985, top=0.88, bottom=0.11)
    save_fig(fig, "Fig4_SingleCell_and_Network")


# =====================================================================
# FIGURE 5: Paired Forest Plot + Grade Progression + KM OS Curves
# =====================================================================
def make_fig5() -> None:
    tcga = sort_genes(pd.read_csv(PROC_DIR / "step5b_tcga_clinical_validation.csv"))
    ext = sort_genes(pd.read_csv(PROC_DIR / "step5b_external_validation.csv"))

    # Load raw TCGA PanCancer primary tumor data for Grade boxplots + KM curves
    lgg_pat = pd.read_csv(CBIO_DIR / "lgg_tcga_pan_can_atlas_2018_clinical_patient.tsv", sep="\t")
    lgg_sam = pd.read_csv(CBIO_DIR / "lgg_tcga_pan_can_atlas_2018_clinical_sample.tsv", sep="\t")
    lgg_mrna = pd.read_csv(CBIO_DIR / "lgg_tcga_pan_can_atlas_2018_mrna_rsem_18genes.tsv", sep="\t")
    lgg_w = lgg_mrna.pivot_table(index=["patientId", "sampleId"], columns="hugoGeneSymbol", values="value").reset_index()
    lgg_df = lgg_w.merge(lgg_sam[["sampleId", "SAMPLE_TYPE", "GRADE"]], on="sampleId", how="left").merge(lgg_pat[["patientId", "OS_MONTHS", "OS_STATUS"]], on="patientId", how="left")
    lgg_df = lgg_df[lgg_df["SAMPLE_TYPE"] == "Primary"].drop_duplicates("patientId").copy()
    lgg_df["who_grade"] = lgg_df["GRADE"].map({"G2": "II", "G3": "III"})

    gbm_pat = pd.read_csv(CBIO_DIR / "gbm_tcga_pan_can_atlas_2018_clinical_patient.tsv", sep="\t")
    gbm_sam = pd.read_csv(CBIO_DIR / "gbm_tcga_pan_can_atlas_2018_clinical_sample.tsv", sep="\t")
    gbm_mrna = pd.read_csv(CBIO_DIR / "gbm_tcga_pan_can_atlas_2018_mrna_rsem_18genes.tsv", sep="\t")
    gbm_w = gbm_mrna.pivot_table(index=["patientId", "sampleId"], columns="hugoGeneSymbol", values="value").reset_index()
    gbm_df = gbm_w.merge(gbm_sam[["sampleId", "SAMPLE_TYPE"]], on="sampleId", how="left").merge(gbm_pat[["patientId", "OS_MONTHS", "OS_STATUS"]], on="patientId", how="left")
    gbm_df = gbm_df[gbm_df["SAMPLE_TYPE"] == "Primary"].drop_duplicates("patientId").copy()
    gbm_df["who_grade"] = "IV"

    pan = pd.concat([lgg_df, gbm_df], ignore_index=True)
    pan["os_event"] = pan["OS_STATUS"].map({"1:DECEASED": 1, "0:LIVING": 0})
    pan["os_months"] = pd.to_numeric(pan["OS_MONTHS"], errors="coerce")

    grav = pd.read_csv(EXT_DIR / "GSE16011_18genes_extracted.tsv", sep="\t")

    fig = plt.figure(figsize=(15.0, 9.6))
    gs_main = gridspec.GridSpec(1, 2, width_ratios=[0.98, 1.32], wspace=0.22)

    # Panel A: Paired Forest Plot (TCGA vs REMBRANDT GSE68848)
    ax_a = fig.add_subplot(gs_main[0, 0])
    y_pos = np.arange(len(GENES))[::-1]
    ax_a.axvline(0.0, color="#000000", linestyle="--", linewidth=1.0, zorder=1)
    for div_i in (5, 11):
        ax_a.axhline((y_pos[div_i] + y_pos[div_i + 1]) / 2, color="#CBD5E1", linewidth=0.8, zorder=0)

    col_tcga = "#1E3A8A"
    col_rem = "#D97706"
    for i in range(len(GENES)):
        y = y_pos[i]
        tr = tcga.iloc[i]; er = ext.iloc[i]
        # TCGA (slight +0.16 offset)
        t_hr, t_lo, t_hi = np.log2(tr["pan_hr"]), np.log2(tr["pan_ci_low"]), np.log2(tr["pan_ci_high"])
        t_sig = tr["pan_logrank_fdr_q"] < 0.05
        ax_a.plot([t_lo, t_hi], [y + 0.16, y + 0.16], color=col_tcga, lw=1.7, zorder=2)
        ax_a.scatter(t_hr, y + 0.16, s=52, marker="o", facecolor=(col_tcga if t_sig else "white"), edgecolor=col_tcga, linewidth=1.2, zorder=4)
        # REMBRANDT (slight -0.16 offset)
        e_hr, e_lo, e_hi = np.log2(er["rem_pan_hr"]), np.log2(er["rem_pan_ci_low"]), np.log2(er["rem_pan_ci_high"])
        e_sig = er["rem_pan_logrank_fdr_q"] < 0.05
        ax_a.plot([e_lo, e_hi], [y - 0.16, y - 0.16], color=col_rem, lw=1.7, zorder=2)
        ax_a.scatter(e_hr, y - 0.16, s=46, marker="s", facecolor=(col_rem if e_sig else "white"), edgecolor=col_rem, linewidth=1.2, zorder=4)

    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels(GENES, fontsize=8.4, fontweight="bold")
    for lbl, (ax_name, _) in zip(ax_a.get_yticklabels(), GENE_ORDER):
        lbl.set_color(AXIS_COLORS[ax_name])
    ticks_hr = [0.125, 0.25, 0.5, 1.0, 2.0, 4.0]
    ax_a.set_xticks([np.log2(v) for v in ticks_hr])
    ax_a.set_xticklabels(["0.125", "0.25", "0.5", "1", "2", "4"], fontsize=8.0)
    ax_a.set_xlim(np.log2(0.11), np.log2(6.2))
    ax_a.set_ylim(-0.7, len(GENES) - 0.3)
    ax_a.grid(axis="x", color="#CBD5E1", linewidth=0.5, zorder=0)
    ax_a.set_xlabel("Pan-Glioma Hazard Ratio (median split; log2 scale, 95% CI)")
    ax_a.set_title("A. TCGA vs. REMBRANDT (GSE68848) Pan-Glioma OS\n    12/14 TCGA FDR-sig genes replicate (0 opposite)", loc="left", fontweight="bold", pad=10, fontsize=9.8)

    leg_f = [
        mlines.Line2D([], [], marker="o", color=col_tcga, lw=1.6, markerfacecolor=col_tcga, markersize=6.5, label="TCGA (n=665) FDR q<0.05"),
        mlines.Line2D([], [], marker="o", color=col_tcga, lw=1.6, markerfacecolor="white", markersize=6.5, label="TCGA NS"),
        mlines.Line2D([], [], marker="s", color=col_rem, lw=1.6, markerfacecolor=col_rem, markersize=6.0, label="REMBRANDT (n=427) FDR q<0.05"),
        mlines.Line2D([], [], marker="s", color=col_rem, lw=1.6, markerfacecolor="white", markersize=6.0, label="REMBRANDT NS"),
    ]
    ax_a.legend(handles=leg_f, loc="lower left", bbox_to_anchor=(0.0, -0.145), ncol=2, frameon=False, fontsize=7.0, handlelength=2.0)

    # Right column split with dedicated header slots so B/C titles never overlap subplots
    gs_right = gridspec.GridSpecFromSubplotSpec(4, 1, subplot_spec=gs_main[0, 1], height_ratios=[0.14, 1.05, 0.16, 1.48], hspace=0.24)
    ax_bhdr = fig.add_subplot(gs_right[0, 0]); ax_bhdr.axis("off")
    ax_bhdr.text(0.0, 0.25, "B. WHO Grade II → III → IV Progression (TCGA n=665 & Gravendeel GSE16011 n=268)", fontsize=9.8, fontweight="bold", color="#000000", va="center")
    gs_b = gridspec.GridSpecFromSubplotSpec(2, 4, subplot_spec=gs_right[1, 0], hspace=0.52, wspace=0.34)
    ax_chdr = fig.add_subplot(gs_right[2, 0]); ax_chdr.axis("off")
    ax_chdr.text(0.0, 0.10, "C. TCGA Pan-Glioma Kaplan-Meier Overall Survival (Median Split, with At-Risk Counts)", fontsize=9.8, fontweight="bold", color="#000000", va="center")
    gs_c = gridspec.GridSpecFromSubplotSpec(2, 2, subplot_spec=gs_right[3, 0], hspace=0.66, wspace=0.26)

    markers = ["GJA1", "AQP4", "TJP1", "PIEZO1"]
    grade_colors = ["#93C5FD", "#3B82F6", "#1E3A8A"]
    grav_colors = ["#FDE68A", "#F59E0B", "#B45309"]

    for col_i, g in enumerate(markers):
        # Row 0: TCGA Grade II -> III -> IV
        ax_gt = fig.add_subplot(gs_b[0, col_i])
        vals_t = [np.log2(np.maximum(pan.loc[pan["who_grade"] == gr, g].dropna().to_numpy(dtype=float), 0.0) + 1.0) for gr in ("II", "III", "IV")]
        bp = ax_gt.boxplot(vals_t, tick_labels=["II", "III", "IV"], patch_artist=True, widths=0.58, showfliers=False,
                           medianprops=dict(color="#000000", lw=1.2), whiskerprops=dict(color="#1A1A1A", lw=0.8), capprops=dict(color="#1A1A1A", lw=0.8))
        for patch, fc in zip(bp["boxes"], grade_colors):
            patch.set_facecolor(fc); patch.set_edgecolor("#334155"); patch.set_linewidth(0.7)
        qt = float(tcga.loc[tcga["gene"] == g, "kw_grade_fdr_q"].iloc[0])
        ax_gt.set_title(f"{g}  (TCGA)\nKW q={fmt_p(qt)}", fontsize=7.6, fontweight="bold", color=AXIS_COLORS[{g_: a_ for a_, g_ in GENE_ORDER}[g]], pad=4)
        ax_gt.tick_params(labelsize=6.9, length=2)
        if col_i == 0:
            ax_gt.set_ylabel("log2(RSEM+1)", fontsize=7.2)

        # Row 1: Gravendeel GSE16011 Grade II -> III -> IV
        ax_gg = fig.add_subplot(gs_b[1, col_i])
        vals_g = [grav.loc[grav["who_grade"] == gr, g].dropna().to_numpy(dtype=float) for gr in ("II", "III", "IV")]
        bp2 = ax_gg.boxplot(vals_g, tick_labels=["II", "III", "IV"], patch_artist=True, widths=0.58, showfliers=False,
                            medianprops=dict(color="#000000", lw=1.2), whiskerprops=dict(color="#1A1A1A", lw=0.8), capprops=dict(color="#1A1A1A", lw=0.8))
        for patch, fc in zip(bp2["boxes"], grav_colors):
            patch.set_facecolor(fc); patch.set_edgecolor("#334155"); patch.set_linewidth(0.7)
        qg = float(ext.loc[ext["gene"] == g, "grav_kw_grade_fdr_q"].iloc[0])
        ax_gg.set_title(f"GSE16011  KW q={fmt_p(qg)}", fontsize=6.9, fontweight="bold", color="#111111", pad=3)
        ax_gg.tick_params(labelsize=6.9, length=2)
        if col_i == 0:
            ax_gg.set_ylabel("log2 Expr.", fontsize=7.2)

    # Panel B & C headers drawn in dedicated GridSpec header axes above

    # Panel C: 2x2 KM OS curves (GJA1, AQP4, TJP1, PIEZO1)
    risk_times = [0, 36, 72, 108, 144]
    for idx_m, g in enumerate(markers):
        r_c, c_c = divmod(idx_m, 2)
        ax_km = fig.add_subplot(gs_c[r_c, c_c])
        sub = pan[[g, "os_months", "os_event"]].dropna().copy()
        sub = sub[sub["os_months"] > 0]
        vals = np.log2(np.maximum(sub[g].to_numpy(dtype=float), 0.0) + 1.0)
        med = float(np.median(vals))
        hi = vals >= med
        t_all = sub["os_months"].to_numpy(dtype=float)
        e_all = sub["os_event"].to_numpy(dtype=int)

        km_hi = KaplanMeierFitter().fit(t_all[hi], e_all[hi], label="High")
        km_lo = KaplanMeierFitter().fit(t_all[~hi], e_all[~hi], label="Low")
        km_hi.plot_survival_function(ax=ax_km, ci_show=True, color="#B2182B", lw=1.7, ci_alpha=0.14)
        km_lo.plot_survival_function(ax=ax_km, ci_show=True, color="#2166AC", lw=1.7, ci_alpha=0.14)

        tr = tcga.loc[tcga["gene"] == g].iloc[0]
        er = ext.loc[ext["gene"] == g].iloc[0]
        ax_km.set_title(f"{g}   (REM GSE68848 HR={er['rem_pan_hr']:.2f}*)", fontsize=8.3, fontweight="bold", color=AXIS_COLORS[{g_: a_ for a_, g_ in GENE_ORDER}[g]], loc="left", pad=4)
        ax_km.text(
            0.97, 0.95,
            f"HR={tr['pan_hr']:.2f} [{tr['pan_ci_low']:.2f}–{tr['pan_ci_high']:.2f}]\nLR q={fmt_p(tr['pan_logrank_fdr_q'])}",
            transform=ax_km.transAxes, ha="right", va="top", fontsize=6.8, color="#000000",
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#666666", lw=0.5, alpha=0.92),
        )
        ax_km.set_xlim(0, 150)
        ax_km.set_ylim(0, 1.03)
        ax_km.set_xticks(risk_times)
        ax_km.tick_params(labelsize=6.9, length=2)
        if c_c == 0:
            ax_km.set_ylabel("Survival Prob.", fontsize=7.6)
        ax_km.set_xlabel("Months" if r_c == 1 else "", fontsize=7.2, labelpad=1)
        ax_km.legend(loc="lower left", frameon=False, fontsize=6.8, handlelength=1.5)

        # Clean risk counts neatly below x-axis ticks
        n_hi_r = [int((t_all[hi] >= rt).sum()) for rt in risk_times]
        n_lo_r = [int((t_all[~hi] >= rt).sum()) for rt in risk_times]
        ax_km.text(-0.08, -0.25 if r_c == 0 else -0.30, "Hi:", transform=ax_km.transAxes, fontsize=5.9, fontweight="bold", color="#B2182B", ha="right")
        ax_km.text(-0.08, -0.33 if r_c == 0 else -0.38, "Lo:", transform=ax_km.transAxes, fontsize=5.9, fontweight="bold", color="#2166AC", ha="right")
        for rt, nh, nl in zip(risk_times, n_hi_r, n_lo_r):
            xf = rt / 150.0
            ax_km.text(xf, -0.25 if r_c == 0 else -0.30, str(nh), transform=ax_km.transAxes, fontsize=5.9, color="#B2182B", ha="center")
            ax_km.text(xf, -0.33 if r_c == 0 else -0.38, str(nl), transform=ax_km.transAxes, fontsize=5.9, color="#2166AC", ha="center")

    fig.suptitle(
        "Multi-Cohort Clinical Validation Across Grade, Overall Survival, and Independent Microarray Replication",
        fontsize=12.4, fontweight="bold", y=0.972, color="#000000",
    )
    fig.subplots_adjust(left=0.065, right=0.985, top=0.875, bottom=0.13)
    save_fig(fig, "Fig5_Clinical_Replication")


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    print("All 5 publication figures (PNG + SVG) generated successfully.")


if __name__ == "__main__":
    main()
