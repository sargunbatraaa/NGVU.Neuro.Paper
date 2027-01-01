#!/usr/bin/env python3
"""Upgrade Graphical Abstract (Fig0_NGVU_Schematic) with genuine Public Domain NIH/NIAID BioArt.

Legal Artwork Attribution (all verified US Government Public Domain):
  - Blood-Brain Barrier (#688): NIAID Visual & Medical Arts (bioart.niaid.nih.gov/bioart/688)
  - Healthy Neuron (#197):      Rose Perry-Gottschalk / NIAID (bioart.niaid.nih.gov/bioart/197)
  - Astrocyte (#40):            Ryan Kissinger / NIAID (bioart.niaid.nih.gov/bioart/40)

Outputs:
  - figures/Fig0_NGVU_Schematic.png (300 DPI, full color)
  - figures/Fig0_NGVU_Schematic.svg (editable vector labels + embedded BioArt rasters)
"""

from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import (
    Ellipse,
    FancyArrowPatch,
    FancyBboxPatch,
    PathPatch,
    Rectangle,
)
from matplotlib.path import Path as MplPath
from PIL import Image

REPO_ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = REPO_ROOT / "figures"
BIOART_DIR = REPO_ROOT / "data" / "raw" / "06_bioart"

# Consistent Okabe-Ito palette matching Figures 1-5
AXIS1 = "#D55E00"  # Synaptic (vermilion)
AXIS2 = "#0072B2"  # Glymphatic-BBB (blue)
AXIS3 = "#009E73"  # Mechanobiology (bluish green)
UP_COL = "#B2182B"
MASK_COL = "#B45309"
ND_BG = "#E2E8F0"
ND_EDGE = "#334155"
INK = "#000000"
MUTED = "#1A1A1A"
BRIDGE_DARK = "#000000"
BRIDGE_ARCH = "#B45309"


def setup_style() -> None:
    mpl.rcParams.update(
        {
            "font.family": "serif",
            "font.serif": ["Times New Roman", "Liberation Serif", "DejaVu Serif"],
            "svg.fonttype": "path",
            "text.color": "#000000",
            "figure.facecolor": "#FFFFFF",
            "axes.facecolor": "#FFFFFF",
        }
    )


def crop_transparent(img: Image.Image, pad: int = 8) -> Image.Image:
    """Trim outer transparent whitespace from RGBA PNG cleanly."""
    rgba = img.convert("RGBA")
    bbox = rgba.getbbox()
    if bbox:
        x0, y0, x1, y1 = bbox
        x0 = max(0, x0 - pad)
        y0 = max(0, y0 - pad)
        x1 = min(rgba.width, x1 + pad)
        y1 = min(rgba.height, y1 + pad)
        rgba = rgba.crop((x0, y0, x1, y1))
    return rgba


def place_image(ax: plt.Axes, img: Image.Image, x: float, y: float, w: float, h: float, zorder: float = 3.0, alpha: float = 1.0) -> None:
    """Place PIL image keeping aspect ratio centered inside box (x, y, w, h)."""
    iw, ih = img.size
    box_ar = w / h
    img_ar = iw / ih
    if img_ar > box_ar:
        dw = w
        dh = w / img_ar
    else:
        dh = h
        dw = h * img_ar
    ox = x + (w - dw) / 2.0
    oy = y + (h - dh) / 2.0
    ax.imshow(np.asarray(img), extent=(ox, ox + dw, oy, oy + dh), aspect="auto", zorder=zorder, alpha=alpha, interpolation="lanczos")


def rounded_box(
    ax: plt.Axes,
    x: float,
    y: float,
    w: float,
    h: float,
    fc: str,
    ec: str,
    lw: float = 1.0,
    rad: float = 0.14,
    alpha: float = 1.0,
    ls: str = "-",
    hatch: str | None = None,
    zorder: int = 2,
) -> FancyBboxPatch:
    box = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle=f"round,pad=0.02,rounding_size={rad}",
        facecolor=fc,
        edgecolor=ec,
        linewidth=lw,
        linestyle=ls,
        alpha=alpha,
        hatch=hatch,
        zorder=zorder,
    )
    ax.add_patch(box)
    return box


def gene_badge(
    ax: plt.Axes,
    cx: float,
    cy: float,
    w: float,
    h: float,
    gene: str,
    tag: str,
    line1: str,
    line2: str,
    accent: str,
    bg: str = "#FFFFFF",
    highlight: bool = False,
    tag_fs: float = 4.95,
    gene_fs: float = 7.5,
    zorder: int = 12,
) -> None:
    ec = "#D97706" if highlight else accent
    lw = 1.85 if highlight else 1.15
    rounded_box(ax, cx - w / 2, cy - h / 2, w, h, fc=bg, ec=ec, lw=lw, rad=0.10, zorder=zorder)
    hdr_h = h * 0.36
    hdr = FancyBboxPatch(
        (cx - w / 2 + 0.015, cy + h / 2 - hdr_h - 0.015),
        w - 0.03,
        hdr_h,
        boxstyle="round,pad=0.0,rounding_size=0.07",
        facecolor=accent,
        edgecolor="none",
        zorder=zorder + 1,
    )
    ax.add_patch(hdr)
    ax.add_patch(
        Rectangle(
            (cx - w / 2 + 0.015, cy + h / 2 - hdr_h - 0.015),
            w - 0.03,
            hdr_h * 0.38,
            facecolor=accent,
            edgecolor="none",
            zorder=zorder + 1,
        )
    )
    ax.text(cx - w / 2 + 0.08, cy + h / 2 - hdr_h / 2 - 0.015, gene, fontsize=gene_fs, fontweight="bold", fontstyle="italic", color="#FFFFFF", va="center", ha="left", zorder=zorder + 2)
    ax.text(cx + w / 2 - 0.07, cy + h / 2 - hdr_h / 2 - 0.015, tag, fontsize=tag_fs, fontweight="bold", color="#FFFFFF", va="center", ha="right", zorder=zorder + 2)
    ax.text(cx, cy - h * 0.055, line1, fontsize=5.95, color=INK, va="center", ha="center", zorder=zorder + 2)
    ax.text(cx, cy - h * 0.305, line2, fontsize=5.35, color=MUTED, va="center", ha="center", zorder=zorder + 2)


def mini_pill(
    ax: plt.Axes,
    cx: float,
    cy: float,
    w: float,
    h: float,
    title: str,
    subtitle: str,
    fc: str,
    ec: str,
    sub_fs: float = 4.95,
    zorder: int = 10,
) -> None:
    rounded_box(ax, cx - w / 2, cy - h / 2, w, h, fc=fc, ec=ec, lw=0.95, rad=0.08, zorder=zorder)
    ax.text(cx, cy + h * 0.21, title, fontsize=6.2, fontweight="bold", fontstyle="italic", color=INK, va="center", ha="center", zorder=zorder + 1)
    ax.text(cx, cy - h * 0.18, subtitle, fontsize=sub_fs, color=MUTED, va="center", ha="center", linespacing=1.22, zorder=zorder + 1)


def draw_bridge_label(ax: plt.Axes, lx: float, ly: float, label: str, color: str) -> None:
    ax.text(
        lx,
        ly,
        label,
        fontsize=5.0,
        fontweight="bold",
        color=color,
        ha="center",
        va="center",
        bbox=dict(boxstyle="round,pad=0.16", fc="#FFFFFF", ec=color, lw=0.8, alpha=0.98),
        zorder=18,
    )


def build_schematic() -> None:
    setup_style()

    # Load verified Public Domain NIH/NIAID BioArt assets
    bbb_img = Image.open(BIOART_DIR / "NIH_BioArt_688_BBB.png").convert("RGBA")
    neuron_img = crop_transparent(Image.open(BIOART_DIR / "NIH_BioArt_197_Neuron_1024.png"), pad=10)
    astro_img = crop_transparent(Image.open(BIOART_DIR / "NIH_BioArt_40_Astrocyte_purple.png"), pad=10)

    fig, ax = plt.subplots(figsize=(13.0, 6.65), dpi=300)
    ax.set_xlim(0, 13.0)
    ax.set_ylim(0, 10.2)
    ax.set_aspect("auto")
    ax.axis("off")

    # ── Top header band ───────────────────────────────────────────────────────
    rounded_box(ax, 0.20, 9.30, 12.60, 0.72, fc="#1B365D", ec="#1B365D", lw=0, rad=0.10, zorder=1)
    ax.text(6.50, 9.77, "Multi-Omic Regulatory Decoupling Across the Glioma Neuro-Glial-Vascular Unit (NGVU)", fontsize=12.4, fontweight="bold", color="#FFFFFF", ha="center", va="center", zorder=3)
    ax.text(6.50, 9.46, "18-gene panel  •  Xena Toil RNA-seq (GBM n=153 vs Norm n=1,157)  •  CPTAC-GBM Proteome & Phospho (n=99 vs 10)  •  TISCH2 scRNA (35,549 cells)  •  STRING v12.5/v11.5  •  TCGA & REMBRANDT", fontsize=6.45, color="#DBEAFE", ha="center", va="center", zorder=3)

    # ── Three anatomical axis zones (clean gutters for bridges) ───────────────
    rounded_box(ax, 0.20, 1.82, 3.60, 7.28, fc="#FFF8F4", ec=AXIS1, lw=1.45, rad=0.16, zorder=1)
    rounded_box(ax, 0.34, 8.68, 3.32, 0.30, fc=AXIS1, ec="none", lw=0, rad=0.07, zorder=2)
    ax.text(2.00, 8.83, "AXIS 1  •  SYNAPTIC HIJACKING (6 genes)", fontsize=6.55, fontweight="bold", color="#FFFFFF", ha="center", va="center", zorder=3)

    rounded_box(ax, 4.22, 1.82, 4.46, 7.28, fc="#F3F9FD", ec=AXIS2, lw=1.45, rad=0.16, zorder=1)
    rounded_box(ax, 4.36, 8.68, 4.18, 0.30, fc=AXIS2, ec="none", lw=0, rad=0.07, zorder=2)
    ax.text(6.45, 8.83, "AXIS 2  •  GLYMPHATIC & BBB POLARITY (6 genes)", fontsize=6.55, fontweight="bold", color="#FFFFFF", ha="center", va="center", zorder=3)

    rounded_box(ax, 8.90, 1.82, 3.90, 7.28, fc="#F2FBF7", ec=AXIS3, lw=1.45, rad=0.16, zorder=1)
    rounded_box(ax, 9.04, 8.68, 3.62, 0.30, fc=AXIS3, ec="none", lw=0, rad=0.07, zorder=2)
    ax.text(10.85, 8.83, "AXIS 3  •  MECHANOBIOLOGY (6 genes)", fontsize=6.55, fontweight="bold", color="#FFFFFF", ha="center", va="center", zorder=3)

    # ── AXIS 1: Real NIH BioArt #197 Neuron + glioma network pills ────────────
    # Soft white circular-rounded illustration card inside Axis 1 top
    rounded_box(ax, 0.36, 6.24, 2.28, 2.28, fc="#FFFFFF", ec="#FDBA74", lw=0.95, rad=0.14, zorder=2.2)
    place_image(ax, neuron_img, 0.42, 6.46, 2.16, 1.92, zorder=3.5)
    ax.text(1.50, 6.36, "Neuron (NIH BioArt #197, Public Domain)", fontsize=4.3, color="#9A3412", ha="center", va="center", style="italic", zorder=4)

    # Synaptic input arrow down into glioma cell badges
    ax.add_patch(FancyArrowPatch((2.10, 6.66), (2.26, 6.08), arrowstyle="-|>", mutation_scale=8.5, lw=1.4, color=AXIS1, zorder=8))
    ax.text(2.38, 6.40, "Synaptic\ninput", fontsize=4.5, fontweight="bold", color="#9A3412", ha="left", va="center", zorder=9)

    mini_pill(ax, 3.16, 8.05, 1.12, 0.62, "SYN1", "↓/↓  Neuron conf.\n(90% Neuron;\n9 Phos↓)", fc="#FFFFFF", ec="#94A3B8", sub_fs=4.6)
    mini_pill(ax, 3.16, 7.26, 1.12, 0.62, "GRIA2", "↓/↓  Neuron/OPC\n(90% Neuron;\nρ=0.58)", fc="#FFFFFF", ec="#94A3B8", sub_fs=4.6)
    mini_pill(ax, 0.96, 5.56, 1.06, 0.56, "DLG4", "↓/↓  ρ=0.31\nY237↓ (−2.60)", fc="#FFFFFF", ec=AXIS1, sub_fs=4.8)
    mini_pill(ax, 0.96, 4.78, 1.06, 0.56, "HOMER1", "Masked\nNS / −3.56↓", fc="#FFFBEB", ec=MASK_COL, sub_fs=4.8)

    # Postsynaptic glioma cell graphic strip linking NLGN3 & GJA1
    ax.add_patch(Ellipse((2.14, 4.22), width=2.84, height=1.22, fc="#FFEFE6", ec="#C2410C", lw=1.1, ls="-", zorder=2.5))
    ax.text(1.42, 4.02, "Glioma cell &\ntumor microtube\n(Cx43 network)", fontsize=4.85, fontweight="bold", color="#9A3412", ha="center", va="center", zorder=3.5)
    # Drawn Cx43 gap-junction hexamer barrels on right edge of glioma cell
    for gy in [3.55, 3.70]:
        ax.add_patch(Rectangle((2.52, gy - 0.03), 0.24, 0.06, fc=UP_COL, ec=INK, lw=0.65, zorder=6))
    ax.add_patch(Ellipse((3.08, 3.62), width=0.72, height=0.52, fc="#FFEFE6", ec="#C2410C", lw=1.0, zorder=2.6))
    ax.text(3.08, 3.62, "Tumor\nnetwork", fontsize=4.35, color="#9A3412", ha="center", va="center", zorder=3.6)
    ax.add_patch(FancyArrowPatch((2.32, 3.92), (2.54, 3.68), arrowstyle="-", lw=4.5, color="#FFEFE6", zorder=2.55))

    gene_badge(
        ax, cx=2.62, cy=5.48, w=1.90, h=0.84,
        gene="NLGN3", tag="OPPOSITE-DIR",
        line1="RNA +1.35↑  |  Prot −0.28↓",
        line2="ρ = 0.86  •  Survives (Malig+Glia)",
        accent=UP_COL, highlight=True,
    )
    gene_badge(
        ax, cx=1.74, cy=2.52, w=2.44, h=0.94,
        gene="GJA1 (Cx43)", tag="OPPOSITE + PTM",
        line1="RNA +1.09↑ | Prot −1.04↓ | S255↑ (+0.81)",
        line2="ρ=0.60 • Neuron=0 • Tri-axis hub (HR 1.56/1.57)",
        accent=UP_COL, highlight=True,
    )
    ax.add_patch(FancyArrowPatch((2.28, 3.00), (2.60, 3.50), arrowstyle="->", mutation_scale=7.5, lw=1.05, color=UP_COL, zorder=11))

    # ── AXIS 2: Real NIH BioArt #688 BBB + #40 Astrocyte illustrations ────────
    # Crisp framed BBB cross-section right in the center of Axis 2!
    rounded_box(ax, 4.46, 3.86, 2.86, 2.86, fc="#FFFFFF", ec="#0284C7", lw=1.15, rad=0.14, zorder=2.4)
    # Clip BBB PNG softly inside square frame
    im_bbb = ax.imshow(np.asarray(bbb_img), extent=(4.50, 7.28, 3.90, 6.68), aspect="auto", zorder=3.0, interpolation="lanczos")
    clip_rect = FancyBboxPatch((4.50, 3.90), 2.78, 2.78, boxstyle="round,pad=0.0,rounding_size=0.10", transform=ax.transData)
    im_bbb.set_clip_path(clip_rect)
    ax.text(4.48, 3.74, "BBB & Endfeet (#688, Public Domain)", fontsize=4.3, color="#075985", ha="left", va="center", style="italic", zorder=5)

    # Real NIH BioArt #40 Astrocyte neatly positioned top-right of Axis 2
    rounded_box(ax, 7.36, 6.72, 1.18, 1.18, fc="#FFFFFF", ec="#A78BFA", lw=0.85, rad=0.12, zorder=2.5)
    place_image(ax, astro_img, 7.40, 6.84, 1.10, 1.00, zorder=3.6)
    ax.text(7.95, 6.79, "Astrocyte (#40)", fontsize=4.15, color="#5B21B6", ha="center", va="center", style="italic", zorder=4)

    # AQP4 badge at top-left pointing straight to blue wrapping astrocyte endfoot in BBB #688
    gene_badge(
        ax, cx=5.42, cy=7.46, w=2.04, h=0.84,
        gene="AQP4", tag="OPPOSITE-DIR",
        line1="RNA +1.93↑  |  Prot −1.30↓",
        line2="ρ=0.72 • Neuron=0 • HR 1.45/1.27",
        accent=UP_COL, highlight=True,
    )
    ax.add_patch(FancyArrowPatch((5.36, 7.03), (5.36, 6.26), arrowstyle="-|>", mutation_scale=8, lw=1.2, color=UP_COL, zorder=11))

    # Dystrophin-syntrophin complex vertical stack right side of BBB illustration
    mini_pill(ax, 7.98, 5.96, 1.10, 0.62, "SNTA1", "Masked\nNS / −1.65↓", fc="#FFFBEB", ec=MASK_COL, sub_fs=4.9)
    mini_pill(ax, 7.98, 5.20, 1.10, 0.62, "DAG1", "Buffered\n+2.23 / NS", fc="#F1F5F9", ec="#64748B", sub_fs=4.9)
    mini_pill(ax, 7.98, 4.44, 1.10, 0.62, "DMD", "Unchanged\nNS / NS", fc="#F1F5F9", ec="#94A3B8", sub_fs=4.9)
    # Bracket pointer from SNTA1/DAG1/DMD to red basement membrane of BBB #688
    ax.add_patch(FancyArrowPatch((7.42, 5.45), (6.80, 5.06), arrowstyle="-|>", mutation_scale=7.5, lw=1.0, color=MUTED, zorder=11))

    # TJP1 (ZO-1) highlighted hub badge below BBB pointing directly to endothelial tight-junction seam
    gene_badge(
        ax, cx=5.66, cy=2.48, w=2.46, h=0.94,
        gene="TJP1 (ZO-1)", tag="MASKED + BIMODAL",
        line1="RNA +0.64 NS | Prot +0.74↑ | 5↑ / S368S370↓",
        line2="ρ=0.81 • Tri-axis hub • Pan-OS HR 0.42/0.74",
        accent=MASK_COL, highlight=True, tag_fs=4.75,
    )
    ax.add_patch(FancyArrowPatch((5.85, 2.96), (5.85, 4.30), arrowstyle="-|>", mutation_scale=8, lw=1.2, color=MASK_COL, zorder=11))

    # CLDN5 vascular-enriched badge pointing directly to endothelial wall
    mini_pill(ax, 7.80, 2.48, 1.48, 0.78, "CLDN5", "Vasc-Enriched\n(Endo 3.44 • ρ=0.39)\nUALCAN GBM N/A\nTCGA-only HR 1.42", fc="#FFFFFF", ec=AXIS2, sub_fs=4.65)
    ax.add_patch(FancyArrowPatch((7.20, 2.88), (6.52, 4.22), arrowstyle="-|>", mutation_scale=7.5, lw=1.0, color=AXIS2, zorder=11))

    # ── AXIS 3: Mechanobiology ECM -> PIEZO1 / ITGB1 -> YAP1/WWTR1 ────────────
    xs = np.linspace(9.22, 12.56, 160)
    for y0, amp, phase, lw in [(8.36, 0.07, 0.0, 2.2), (8.13, 0.06, 1.3, 1.9), (7.90, 0.065, 2.5, 2.3), (7.68, 0.055, 0.6, 1.7)]:
        ax.plot(xs, y0 + amp * np.sin(5.2 * (xs - 9.20) + phase), color="#059669", lw=lw, alpha=0.58, zorder=3)
    for xc in [9.62, 10.36, 11.14, 11.96]:
        ax.plot([xc, xc + 0.12], [7.72, 8.32], color="#065F46", lw=0.9, ls=":", alpha=0.7, zorder=3.1)
    ax.text(10.88, 8.54, "Stiffened Glioma ECM (Collagen Cross-Links)", fontsize=5.75, fontweight="bold", color="#065F46", ha="center", va="center", zorder=5)

    # Glioma cell cytoplasm body
    rounded_box(ax, 9.20, 3.16, 3.32, 3.80, fc="#E8F8F2", ec=AXIS3, lw=1.35, rad=0.40, zorder=3)
    ax.plot([9.56, 12.16], [6.89, 6.89], color="#047857", lw=2.2, zorder=4)

    # PIEZO1 dome channel
    t = np.linspace(0, np.pi, 40)
    ax.plot(10.04 + 0.28 * np.cos(t), 6.87 + 0.22 * np.sin(t), color="#0F766E", lw=3.0, zorder=5.8)
    ax.add_patch(Rectangle((9.93, 6.69), 0.08, 0.28, fc=AXIS3, ec=INK, lw=0.65, zorder=6))
    ax.add_patch(Rectangle((10.07, 6.69), 0.08, 0.28, fc=AXIS3, ec=INK, lw=0.65, zorder=6))
    ax.add_patch(FancyArrowPatch((10.04, 7.36), (10.04, 6.50), arrowstyle="-|>", mutation_scale=7.5, lw=1.1, color="#047857", zorder=6.5))
    ax.text(9.60, 7.28, r"Ca$^{2+}$", fontsize=5.8, fontweight="bold", color="#065F46", ha="center", va="center", zorder=6.5)

    # ITGB1 integrin heterodimer spanning membrane to collagen
    ax.add_patch(Rectangle((11.50, 6.61), 0.09, 0.92, fc="#047857", ec=INK, lw=0.65, zorder=6))
    ax.add_patch(Rectangle((11.64, 6.61), 0.09, 0.92, fc="#10B981", ec=INK, lw=0.65, zorder=6))
    ax.add_patch(Ellipse((11.61, 7.58), 0.34, 0.16, fc="#6EE7B7", ec="#065F46", lw=0.75, zorder=6.2))

    # Mechanical force arrow downward to nucleus
    ax.add_patch(FancyArrowPatch((10.86, 5.44), (10.86, 4.66), arrowstyle="-|>", mutation_scale=11, lw=2.0, color="#047857", zorder=6))
    ax.text(10.86, 5.08, "Mechanotransduction\n(tension → nucleus)", fontsize=4.9, color="#065F46", ha="center", va="center", fontweight="bold", bbox=dict(fc="#E8F8F2", ec="none", pad=0.8), zorder=7)

    # Glioma nucleus containing YAP1 / WWTR1
    ax.add_patch(Ellipse((10.86, 3.92), width=2.80, height=1.30, fc="#CCFBF1", ec="#0F766E", lw=1.35, ls="--", zorder=4))
    ax.text(10.86, 4.40, "Glioma Nucleus", fontsize=5.55, fontweight="bold", color="#115E59", ha="center", va="center", zorder=5)

    gene_badge(
        ax, cx=10.02, cy=6.04, w=1.74, h=0.84,
        gene="PIEZO1", tag="MASKED/BIMODAL",
        line1="RNA +0.92 NS | Prot +0.66↑",
        line2="S1391↓/S1646↑ • HR 1.76/1.65",
        accent=MASK_COL, highlight=True, tag_fs=4.55, gene_fs=7.2,
    )
    gene_badge(
        ax, cx=11.78, cy=6.04, w=1.52, h=0.84,
        gene="ITGB1", tag="CONCORDANT ↑",
        line1="RNA +2.16↑ | Prot +0.97↑",
        line2="T777↑ • HR 3.82/1.69",
        accent=AXIS3, highlight=False, tag_fs=4.65, gene_fs=7.2,
    )
    gene_badge(
        ax, cx=10.86, cy=3.78, w=2.26, h=0.78,
        gene="YAP1  &  WWTR1 (TAZ)", tag="CONCORDANT ↑",
        line1="Prot +1.29↑ / +1.64↑  (ρ = 0.81 / 0.84)",
        line2="HR 2.20/1.67 & 3.00/1.73  •  IDH-wt↑",
        accent=AXIS3, highlight=False, tag_fs=4.75, gene_fs=7.1,
    )

    # Hatched grey ND pill for PIEZO2 & TRPV4
    rounded_box(ax, 9.10, 2.04, 3.50, 0.64, fc=ND_BG, ec=ND_EDGE, lw=1.1, rad=0.09, hatch="///", zorder=9)
    rounded_box(ax, 9.36, 2.13, 2.98, 0.46, fc="#F8FAFC", ec="none", lw=0, rad=0.06, alpha=0.95, zorder=9.5)
    ax.text(10.85, 2.45, "PIEZO2  &  TRPV4   —   CPTAC Not Detected", fontsize=6.3, fontweight="bold", color="#334155", ha="center", va="center", zorder=10)
    ax.text(10.85, 2.25, "RNA-only (absent in mass spec; never imputed as 0)  •  TRPV4 TPM+1 LFC=+0.49", fontsize=4.9, color="#475569", ha="center", va="center", zorder=10)

    # ── Cross-axis STRING bridges routed cleanly in gutters ───────────────────
    ax.add_patch(FancyArrowPatch((2.98, 2.42), (4.41, 2.42), connectionstyle="arc3,rad=-0.10", arrowstyle="<->", mutation_scale=8.5, lw=1.8, color=BRIDGE_DARK, zorder=15))
    draw_bridge_label(ax, 4.01, 2.06, "v12.5\n0.999", BRIDGE_DARK)

    ax.add_patch(FancyArrowPatch((6.91, 2.90), (9.71, 3.68), connectionstyle="arc3,rad=0.14", arrowstyle="<->", mutation_scale=8.5, lw=1.7, color=BRIDGE_DARK, zorder=15))
    draw_bridge_label(ax, 8.79, 3.16, "v12.5  0.940", BRIDGE_DARK)

    aqp4_gja1_path = MplPath(
        [(4.38, 7.46), (4.01, 7.46), (4.01, 7.05), (4.01, 5.20), (4.01, 3.12), (4.01, 2.74), (2.98, 2.74)],
        [MplPath.MOVETO, MplPath.CURVE3, MplPath.CURVE3, MplPath.LINETO, MplPath.LINETO, MplPath.CURVE3, MplPath.CURVE3],
    )
    ax.add_patch(PathPatch(aqp4_gja1_path, fc="none", ec=BRIDGE_ARCH, lw=1.55, ls="--", zorder=14.5))
    ax.add_patch(FancyArrowPatch((4.24, 7.46), (4.40, 7.46), arrowstyle="-|>", mutation_scale=7.5, lw=1.3, color=BRIDGE_ARCH, zorder=15))
    ax.add_patch(FancyArrowPatch((3.12, 2.74), (2.96, 2.74), arrowstyle="-|>", mutation_scale=7.5, lw=1.3, color=BRIDGE_ARCH, zorder=15))
    draw_bridge_label(ax, 4.01, 5.05, "v11.5\n0.894", BRIDGE_ARCH)

    # ── Bottom summary strip ──────────────────────────────────────────────────
    rounded_box(ax, 0.20, 0.44, 12.60, 1.18, fc="#F8FAFC", ec="#CBD5E1", lw=1.0, rad=0.12, zorder=2)

    ax.text(0.44, 1.38, "DECOUPLING CLASSIFICATION KEY  (n = 18 genes)", fontsize=6.1, fontweight="bold", color="#1B365D", va="center", ha="left")
    key_items = [
        (0.44, 1.04, UP_COL, None, "Opposite Dir (3): AQP4, GJA1, NLGN3"),
        (0.44, 0.70, MASK_COL, None, "Masked Protein (4): TJP1, PIEZO1, SNTA1, HOMER1"),
        (2.94, 1.04, AXIS3, None, "Concordant (5): GRIA2, SYN1, YAP1, WWTR1, ITGB1"),
        (2.94, 0.70, ND_EDGE, "///", "Not Detected (2): PIEZO2, TRPV4  (+4: DLG4, DAG1, DMD, CLDN5)"),
    ]
    for kx, ky, kcol, kh, ktxt in key_items:
        ax.add_patch(Rectangle((kx, ky - 0.085), 0.18, 0.17, fc=ND_BG if kh else kcol, ec=kcol, lw=0.8, hatch=kh, zorder=4))
        ax.text(kx + 0.24, ky, ktxt, fontsize=5.1, color=INK, va="center", ha="left", zorder=4)

    ax.plot([6.36, 6.36], [0.56, 1.48], color="#CBD5E1", lw=0.9, zorder=3)
    ax.text(6.56, 1.38, "CROSS AXIS STRING BRIDGES  (score ≥ 700)", fontsize=6.1, fontweight="bold", color="#1B365D", va="center", ha="left")
    ax.plot([6.56, 6.88], [1.04, 1.04], color=BRIDGE_DARK, lw=1.7, zorder=4)
    ax.text(6.96, 1.04, "v12.5 (17/18, p=1.23e-14): GJA1 to TJP1 0.999, TJP1 to WWTR1 0.940", fontsize=5.0, color=INK, va="center", ha="left")
    ax.text(6.96, 0.82, "DLG4 to TJP1 0.724, GJA1 to ITGB1 0.705", fontsize=5.0, color=MUTED, va="center", ha="left")
    ax.plot([6.56, 6.88], [0.60, 0.60], color=BRIDGE_ARCH, lw=1.55, ls="--", zorder=4)
    ax.text(6.96, 0.60, "v11.5 archival (AQP4): AQP4 to TRPV4 0.991, AQP4 to GJA1 0.894", fontsize=4.9, color=MUTED, va="center", ha="left")

    ax.plot([9.78, 9.78], [0.56, 1.48], color="#CBD5E1", lw=0.9, zorder=3)
    ax.text(9.98, 1.38, "MULTI COHORT CLINICAL ANCHOR", fontsize=6.1, fontweight="bold", color="#1B365D", va="center", ha="left")
    ax.text(9.98, 1.07, "• Somatic mutations rare: 0.0 to 4.0% CPTAC  |  0.0 to 3.3% TCGA", fontsize=5.05, color=INK, va="center", ha="left")
    ax.text(9.98, 0.83, "• TCGA to REMBRANDT: 12/14 FDR sig replicated (0 opposite)", fontsize=5.05, fontweight="bold", color="#0F766E", va="center", ha="left")
    ax.text(9.98, 0.60, "• CPTAC-GBM OS (n=97): 0/18 mRNA & 0/16 prot FDR (exploratory)", fontsize=5.0, color=MUTED, va="center", ha="left")

    # Legal public-domain attribution line
    ax.text(
        6.50, 0.21,
        "Artwork credit (Public Domain): NIH/NIAID BioArt Source: Blood-Brain Barrier (#688), Astrocyte (#40, Ryan Kissinger), and Healthy Neuron (#197, Rose Perry-Gottschalk) via bioart.niaid.nih.gov & Wikimedia Commons.  Data visualizations: S. Batra (2026).",
        fontsize=4.9, color="#475569", ha="center", va="center", style="italic",
    )

    plt.subplots_adjust(left=0.0, right=1.0, top=1.0, bottom=0.0)
    png_out = FIG_DIR / "Fig0_NGVU_Schematic.png"
    svg_out = FIG_DIR / "Fig0_NGVU_Schematic.svg"
    fig.savefig(png_out, dpi=600, facecolor="#FFFFFF")
    fig.savefig(svg_out, dpi=600, facecolor="#FFFFFF")
    plt.close(fig)
    print(f"Saved {png_out} ({png_out.stat().st_size / 1024:.1f} KB)")
    print(f"Saved {svg_out} ({svg_out.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    build_schematic()
