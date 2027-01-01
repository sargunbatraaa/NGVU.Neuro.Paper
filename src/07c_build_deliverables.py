#!/usr/bin/env python3
"""Compile classic pure-white Times New Roman 1.5-spaced PDF, editable DOCX, and Excel copy.

Author: Sargunsingh Jasmeetsingh Batra
Running header (pages 2+): S. Batra (2026) | Multiomic Regulatory Decoupling in Glioma (NGVU)
Running footer (all pages): left "S. Batra"  |  right "Page X of Y"

Visuals (vector SVG embedded in PDF; 600 DPI lossless PNG embedded in DOCX):
  - Graphical Abstract (Fig0_NGVU_Schematic): composited with US Gov Public Domain
    NIH/NIAID BioArt Source (#688 BBB, #40 Astrocyte, #197 Neuron) via bioart.niaid.nih.gov
  - Figures 1 to 7 (figures/Fig1..7_*): generated directly from verified repository datasets
  - Supplementary Figure S1 (FigS1_STRING_v12_5.svg / string_network_700.png): official STRING
    v12.5 API graphic (CC BY 4.0, https://string-db.org)
"""

from __future__ import annotations

import hashlib
import re
import shutil
from datetime import datetime, timezone
from pathlib import Path

import markdown
import pymupdf
import weasyprint
from docx import Document
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Inches, Pt, RGBColor

REPO_ROOT = Path(__file__).resolve().parent.parent
PAPER_DIR = REPO_ROOT / "paper"
FIG_DIR = REPO_ROOT / "figures"
STRING_RAW_PNG = REPO_ROOT / "data" / "raw" / "05_string" / "string_network_700.png"
MD_PATH = PAPER_DIR / "manuscript_draft.md"
SUPP_SRC = REPO_ROOT / "reports" / "Supplementary_Tables.xlsx"
SUPP_DST = PAPER_DIR / "Supplementary_Tables.xlsx"
PDF_OUT = PAPER_DIR / "sargunsingh.NGVU.multiomics.pdf"
DOCX_OUT = PAPER_DIR / "sargunsingh.NGVU.multiomics.docx"

AUTHOR_NAME = "Sargunsingh Jasmeetsingh Batra"
CANONICAL_TITLE = "Multi-Omic Regulatory Decoupling Across the Neuro-Glial-Vascular Interface in Human Glioma"
META_SUBJECT = "Computational Neuro Oncology Multiomics Research Preprint (18 gene NGVU interface panel)"
META_KEYWORDS = "glioblastoma, glioma, neuro glial vascular unit, proteomics, phosphoproteomics, regulatory decoupling, single cell RNA-seq"
RUNNING_HEADER = "S. Batra (2026) | Multiomic Regulatory Decoupling in Glioma (NGVU)"
FOOTER_AUTHOR = "S. Batra"
CONTENT_WIDTH_IN = 6.8
CONTENT_WIDTH_DXA = int(round(CONTENT_WIDTH_IN * 1440))  # 9792 dxa (8.5 - 2*0.85 in)

FIG_FILES = {
    "Graphical Abstract.": "Fig0_NGVU_Schematic.png",
    "Figure 1.": "Fig1_MultiOmic_Landscape.png",
    "Figure 2.": "Fig2_Decoupling_Quadrant.png",
    "Figure 3.": "Fig3_CoExpression_and_Phospho.png",
    "Figure 4.": "Fig4_SingleCell_and_Network.png",
    "Figure 5.": "Fig5_Clinical_Replication.png",
    "Figure 6.": "Fig6_Mutations_and_IDH.png",
    "Figure 7.": "Fig7_RNA_Normal_vs_Tumor.png",
}
FIG_SVG_FILES = {k: v.replace(".png", ".svg") for k, v in FIG_FILES.items()}
STRING_SVG = FIG_DIR / "FigS1_STRING_v12_5.svg"

SUPP_FIG_CAPTION = (
    "**Supplementary Figure S1. Official STRING v12.5 protein-protein interaction graphic (score ≥ 700).** "
    "Direct API export downloaded from STRING (https://string-db.org/api/, CC BY 4.0) for the 17 mapped human symbols "
    "(17 edges vs. 1 expected; PPI enrichment *p*=1.23e-14). Node interiors display curated 3D protein structure thumbnails "
    "provided by STRING. *AQP4* is absent in STRING v12.5 and v12.0 and is shown separately from archival v11.5 in **Figure 4B**."
)

METHODOLOGICAL_NOTE_MD = (
    "**Methodological Scope & Data Provenance.** This preprint integrates public bulk transcriptomic "
    "(UCSC Xena Toil TCGA TARGET GTEx), proteogenomic (CPTAC-GBM via cBioPortal and UALCAN), single cell RNA-seq "
    "(TISCH2), protein interaction (STRING v12.5 and archival v11.5), and clinical survival (TCGA PanCancer Atlas, "
    "REMBRANDT GSE68848, and Gravendeel GSE16011) cohorts across a predefined 18 gene neuro glial vascular unit panel. "
    "Source downloads and SHA-256 checksums are archived in the data manifest; undetected mass spectrometry "
    "entries are recorded as Not Detected rather than zero; duplicated *SYN1* RefSeq isoforms are collapsed; "
    "probe misaligned GSE108474 expression data were replaced with GSE68848; and exploratory CPTAC-GBM survival "
    "analyses are interpreted under Benjamini-Hochberg FDR control."
)

TABLE1_COL_PCTS = [6.4, 6.8, 11.6, 5.8, 8.2, 10.8, 7.3, 9.3, 8.8, 7.3, 7.5, 10.2]  # sum = 100.0


def extract_figure_legends(md: str) -> dict[str, str]:
    sec = md.split("## Figure Legends", 1)[1].split("## References", 1)[0]
    legends: dict[str, str] = {}
    for prefix in FIG_FILES:
        m = re.search(rf"\*\*{re.escape(prefix)}\s+(.*?)(?=\n\n|\Z)", sec, flags=re.DOTALL)
        if m:
            legends[prefix] = m.group(0).strip()
    return legends


def split_sections(md: str) -> dict[str, str]:
    before_refs, refs_block = md.split("## References", 1)
    prose_main = before_refs.split("## Figure Legends", 1)[0].strip()

    lines = prose_main.splitlines()
    title_text = lines[0].lstrip("# ").strip()
    meta_lines = []
    idx = 1
    while idx < len(lines) and not lines[idx].strip().startswith("---"):
        if lines[idx].strip():
            meta_lines.append(lines[idx].strip())
        idx += 1
    body_md = "\n".join(lines[idx + 1 :]).strip()

    def cut(src: str, start_tok: str, end_tok: str | None) -> str:
        s = src.index(start_tok)
        if end_tok is None:
            return src[s:].strip()
        e = src.index(end_tok, s + len(start_tok))
        return src[s:e].strip()

    return {
        "title": title_text,
        "meta": "\n\n".join(meta_lines),
        "abstract": cut(body_md, "## Abstract", "---"),
        "intro_methods": cut(body_md, "## 1. Introduction", "## 3. Results"),
        "res_31": cut(body_md, "## 3. Results", "**Table 1."),
        "table_1": cut(body_md, "**Table 1.", "### 3.2 "),
        "res_32": cut(body_md, "### 3.2 ", "### 3.3 "),
        "res_33": cut(body_md, "### 3.3 ", "### 3.4 "),
        "res_34": cut(body_md, "### 3.4 ", "### 3.5 "),
        "res_35": cut(body_md, "### 3.5 ", "### 3.6 "),
        "res_36": cut(body_md, "### 3.6 ", "---"),
        "disc_end": cut(body_md, "## 4. Discussion and Limitations", None),
        "refs": "## References\n\n" + refs_block.strip(),
    }


def make_figure_html(img_path: Path, caption_md: str, md_ext: list[str], extra_cls: str = "") -> str:
    img_uri = img_path.resolve().as_uri()
    cap_html = markdown.markdown(caption_md, extensions=md_ext)
    return f"""
    <figure class="inline-fig{extra_cls}">
      <img src="{img_uri}" alt="figure" />
      <figcaption>{cap_html}</figcaption>
    </figure>
    """


def _transform_html_text_nodes(html: str, fn: object) -> str:
    parts = re.split(r"(<[^>]+>)", html)
    in_anchor = False
    out = []
    for tok in parts:
        if tok.startswith("<"):
            low = tok.lower()
            if low.startswith("<a ") or low == "<a>":
                in_anchor = True
            elif low == "</a>":
                in_anchor = False
            out.append(tok)
        elif in_anchor:
            out.append(tok)
        else:
            out.append(fn(tok))
    return "".join(out)


def linkify_meta_html(html: str) -> str:
    html = html.replace(
        "sargunbatraa@gmail.com",
        '<a class="data-link" href="mailto:sargunbatraa@gmail.com">sargunbatraa@gmail.com</a>',
    )
    html = html.replace(
        "0009-0002-8314-6947",
        '<a class="data-link" href="https://orcid.org/0009-0002-8314-6947">0009-0002-8314-6947</a>',
    )
    return html


def linkify_urls_html(html: str) -> str:
    url_pat = re.compile(r"(https?://[^\s<>\"')]+)")

    def repl(txt: str) -> str:
        def sub_url(m: re.Match[str]) -> str:
            raw = m.group(1)
            stripped = raw.rstrip(".,;:)")
            tail = raw[len(stripped) :]
            return f'<a class="data-link" href="{stripped}">{stripped}</a>{tail}'

        return url_pat.sub(sub_url, txt)

    return _transform_html_text_nodes(html, repl)


def linkify_citations_html(html: str) -> str:
    cit_pat = re.compile(r"\[(\d+(?:\s*,\s*\d+)*)\]")

    def repl(txt: str) -> str:
        def sub_cit(m: re.Match[str]) -> str:
            nums = [n.strip() for n in m.group(1).split(",")]
            if not all(n.isdigit() and 1 <= int(n) <= 32 for n in nums):
                return m.group(0)
            linked = ",".join(
                f'<a class="cit-link" href="http://internal-ref.invalid/{n}">{n}</a>'
                for n in nums
            )
            return f"[{linked}]"

        return cit_pat.sub(sub_cit, txt)

    return _transform_html_text_nodes(html, repl)


def linkify_refs_html(refs_html: str) -> str:
    refs_html = re.sub(
        r"doi:(10\.\d{4,9}/[^\s<]+?)(?=\.(?:\s|<|$)|(?:\s|<|$))",
        r'<a class="doi-link" href="https://doi.org/\1">doi:\1</a>',
        refs_html,
    )
    refs_html = re.sub(
        r"PMID:\s*(\d+)",
        r'<a class="pmid-link" href="https://pubmed.ncbi.nlm.nih.gov/\1/">PMID: \1</a>',
        refs_html,
    )
    return refs_html


def inject_exact_citation_gotos(doc_pdf: pymupdf.Document) -> tuple[int, int]:
    """Replace sentinel citation URIs with exact PDF GoTo links to Reference entries 1..32."""
    ref_page_start = None
    for idx, pg in enumerate(doc_pdf):
        if any(ln.strip() == "References" for ln in pg.get_text("text").splitlines()):
            ref_page_start = idx
            break
    if ref_page_start is None:
        raise RuntimeError("Could not locate References heading in PDF.")

    ref_coords: dict[int, tuple[int, float, float]] = {}
    mid_x = doc_pdf[ref_page_start].rect.width / 2.0
    for pidx in range(ref_page_start, len(doc_pdf)):
        pg = doc_pdf[pidx]
        supp_hits = pg.search_for("Supplementary Figure S1.")
        y_limit = supp_hits[0].y0 - 2.0 if supp_hits else pg.rect.height - 40.0
        # Collect lines in column order: left column top->bottom, then right column top->bottom
        left_lines: list[tuple[float, float, str]] = []
        right_lines: list[tuple[float, float, str]] = []
        for blk in pg.get_text("dict")["blocks"]:
            for ln in blk.get("lines", []):
                x0, y0, _, _ = ln["bbox"]
                if y0 < 52.0 or y0 > y_limit:
                    continue
                txt = "".join(sp["text"] for sp in ln["spans"]).strip()
                if not txt:
                    continue
                entry = (y0, x0, txt)
                (left_lines if x0 < mid_x else right_lines).append(entry)
        left_lines.sort(key=lambda t: (t[0], t[1]))
        right_lines.sort(key=lambda t: (t[0], t[1]))
        for y0, x0, txt in left_lines + right_lines:
            m = re.match(r"^(\d{1,2})\.(?:\s|$)", txt)
            if m:
                rnum = int(m.group(1))
                if 1 <= rnum <= 32 and rnum not in ref_coords:
                    ref_coords[rnum] = (pidx, x0, y0)

    missing = [n for n in range(1, 33) if n not in ref_coords]
    if missing:
        raise RuntimeError(f"Missing PDF reference coordinates for: {missing}")

    replaced = 0
    sentinel_pat = re.compile(r"^http://internal-ref\.invalid/(\d+)$")
    for pidx, pg in enumerate(doc_pdf):
        links = list(pg.get_links())
        for lnk in links:
            uri = lnk.get("uri", "")
            m = sentinel_pat.match(uri)
            if not m:
                continue
            rnum = int(m.group(1))
            rect = lnk["from"]
            t_pidx, tx, ty = ref_coords[rnum]
            pg.delete_link(lnk)
            pg.insert_link(
                {
                    "kind": pymupdf.LINK_GOTO,
                    "from": rect,
                    "page": t_pidx,
                    "to": pymupdf.Point(max(0.0, tx - 3.0), max(0.0, ty - 3.0)),
                    "zoom": 0,
                }
            )
            replaced += 1
    print(
        f"Linked {replaced} internal citation boxes to {len(ref_coords)} References "
        f"(pages {sorted({v[0] + 1 for v in ref_coords.values()})})"
    )
    return replaced, len(ref_coords)


def build_pdf(md: str) -> int:
    legends = extract_figure_legends(md)
    parts = split_sections(md)
    md_ext = ["tables", "fenced_code", "sane_lists"]

    scope_box_html = f'<div class="scope-box">{markdown.markdown(METHODOLOGICAL_NOTE_MD, extensions=md_ext)}</div>'

    html_meta = linkify_meta_html(markdown.markdown(parts["meta"], extensions=md_ext))
    html_abs = linkify_citations_html(markdown.markdown(parts["abstract"], extensions=md_ext))
    html_intro_methods = linkify_citations_html(linkify_urls_html(markdown.markdown(parts["intro_methods"], extensions=md_ext)))
    html_31 = linkify_citations_html(markdown.markdown(parts["res_31"], extensions=md_ext))
    html_t1 = markdown.markdown(parts["table_1"], extensions=md_ext)
    html_t1 = re.sub(r'\s*style="text-align:\s*[^"]*;"', "", html_t1)
    colgroup_html = "<colgroup>" + "".join(f'<col style="width:{w}%;" />' for w in TABLE1_COL_PCTS) + "</colgroup>"
    html_t1 = html_t1.replace("<table>", f"<table>{colgroup_html}", 1)
    html_32 = linkify_citations_html(markdown.markdown(parts["res_32"], extensions=md_ext))
    html_33 = linkify_citations_html(markdown.markdown(parts["res_33"], extensions=md_ext))
    html_34 = linkify_citations_html(markdown.markdown(parts["res_34"], extensions=md_ext))
    html_35 = linkify_citations_html(markdown.markdown(parts["res_35"], extensions=md_ext))
    html_36 = linkify_citations_html(markdown.markdown(parts["res_36"], extensions=md_ext))
    html_disc = linkify_citations_html(linkify_urls_html(markdown.markdown(parts["disc_end"], extensions=md_ext)))
    html_refs = linkify_refs_html(markdown.markdown(parts["refs"], extensions=md_ext))

    # Embed TRUE VECTOR SVGs directly into the PDF for zoom-proof sharpness
    fig0_html = make_figure_html(FIG_DIR / FIG_SVG_FILES["Graphical Abstract."], legends["Graphical Abstract."], md_ext, " ga-inline")
    fig1_html = make_figure_html(FIG_DIR / FIG_SVG_FILES["Figure 1."], legends["Figure 1."], md_ext, " fig1-inline")
    fig2_html = make_figure_html(FIG_DIR / FIG_SVG_FILES["Figure 2."], legends["Figure 2."], md_ext)
    fig3_html = make_figure_html(FIG_DIR / FIG_SVG_FILES["Figure 3."], legends["Figure 3."], md_ext)
    fig4_html = make_figure_html(FIG_DIR / FIG_SVG_FILES["Figure 4."], legends["Figure 4."], md_ext)
    fig5_html = make_figure_html(FIG_DIR / FIG_SVG_FILES["Figure 5."], legends["Figure 5."], md_ext)
    fig6_html = make_figure_html(FIG_DIR / FIG_SVG_FILES["Figure 6."], legends["Figure 6."], md_ext)
    fig7_html = make_figure_html(FIG_DIR / FIG_SVG_FILES["Figure 7."], legends["Figure 7."], md_ext)
    figs1_html = linkify_urls_html(make_figure_html(STRING_SVG, SUPP_FIG_CAPTION, md_ext, " supp-inline"))

    col_width_css = "\n".join(
        f"    .table-inline th:nth-child({i+1}), .table-inline td:nth-child({i+1}) {{ width: {w}%; }}"
        for i, w in enumerate(TABLE1_COL_PCTS)
    )

    css = f"""
    @page {{
      size: letter portrait;
      margin: 0.85in 0.85in 0.85in 0.85in;
      @top-left {{
        content: "{RUNNING_HEADER}";
        font-family: "Times New Roman", "Liberation Serif", serif;
        font-size: 8.0pt;
        color: #000000;
        width: 100%;
        text-align: left;
        border-bottom: 0.5pt solid #000000;
        padding-bottom: 3pt;
        margin-bottom: 8pt;
        vertical-align: bottom;
      }}
      @bottom-left {{
        content: "{FOOTER_AUTHOR}";
        font-family: "Times New Roman", "Liberation Serif", serif;
        font-size: 8.0pt;
        color: #000000;
        width: 50%;
        text-align: left;
        border-top: 0.5pt solid #000000;
        padding-top: 3pt;
        vertical-align: top;
      }}
      @bottom-right {{
        content: "Page " counter(page) " of " counter(pages);
        font-family: "Times New Roman", "Liberation Serif", serif;
        font-size: 8.0pt;
        color: #000000;
        width: 50%;
        text-align: right;
        border-top: 0.5pt solid #000000;
        padding-top: 3pt;
        vertical-align: top;
      }}
    }}
    @page :first {{
      @top-left {{ content: none; border: none; }}
    }}

    * {{
      font-family: "Times New Roman", "Liberation Serif", serif;
      hyphens: none;
      -webkit-hyphens: none;
      -moz-hyphens: none;
    }}

    body {{
      font-family: "Times New Roman", "Liberation Serif", serif;
      font-size: 10.5pt;
      line-height: 1.5;
      color: #000000;
      background-color: #FFFFFF;
      margin: 0;
    }}

    code {{
      font-family: "Times New Roman", "Liberation Serif", serif;
      font-size: inherit;
      background: none;
      background-color: transparent;
      border: none;
      padding: 0;
    }}

    .title-block {{
      border-top: 1.4pt solid #000000;
      border-bottom: 0.8pt solid #000000;
      padding: 6pt 0 5pt 0;
      margin-bottom: 8pt;
    }}
    .doc-kicker {{
      font-size: 8.0pt;
      font-weight: bold;
      letter-spacing: 0.7pt;
      text-transform: uppercase;
      color: #000000;
      text-align: left;
      margin-bottom: 3pt;
      line-height: 1.25;
    }}
    h1.paper-title {{
      font-size: 16pt;
      line-height: 1.2;
      font-weight: bold;
      color: #000000;
      text-align: left;
      margin: 0 0 5pt 0;
    }}
    .meta-block p {{
      font-size: 9.2pt;
      line-height: 1.38;
      color: #000000;
      margin: 1.5pt 0;
      text-align: left;
    }}

    .scope-box {{
      border: 0.6pt solid #000000;
      background-color: #FFFFFF;
      padding: 5.5pt 8.5pt;
      margin: 0 0 10pt 0;
      break-inside: avoid;
    }}
    .scope-box p {{
      font-size: 8.6pt;
      line-height: 1.42;
      color: #000000;
      margin: 0;
      text-align: justify;
    }}

    h2 {{
      font-size: 12pt;
      font-weight: bold;
      line-height: 1.3;
      color: #000000;
      text-align: left;
      border-bottom: 0.6pt solid #000000;
      padding-bottom: 1.5pt;
      margin: 13pt 0 5pt 0;
      break-after: avoid;
      page-break-after: avoid;
    }}
    h3 {{
      font-size: 10.8pt;
      font-weight: bold;
      font-style: italic;
      line-height: 1.3;
      color: #000000;
      text-align: left;
      margin: 10pt 0 3pt 0;
      break-after: avoid;
      page-break-after: avoid;
    }}

    p {{
      margin: 0 0 6.5pt 0;
      text-align: justify;
      overflow-wrap: break-word;
      orphans: 2;
      widows: 2;
    }}
    ul, ol {{
      margin: 2pt 0 6pt 18pt;
      padding: 0;
    }}
    li {{
      margin-bottom: 2.5pt;
      line-height: 1.5;
      text-align: justify;
      overflow-wrap: break-word;
    }}
    hr {{
      border: none;
      border-top: 0.5pt solid #000000;
      margin: 8pt 0;
    }}

    figure.inline-fig {{
      margin: 10pt 0 11pt 0;
      padding: 5pt 0 4pt 0;
      border-top: 0.6pt solid #000000;
      border-bottom: 0.6pt solid #000000;
      break-inside: avoid;
      page-break-inside: avoid;
      text-align: center;
      background-color: #FFFFFF;
    }}
    figure.inline-fig img {{
      width: 99%;
      max-width: 99%;
      height: auto;
      display: block;
      margin: 0 auto 4pt auto;
    }}
    figure.ga-inline img {{
      width: 99%;
      max-width: 99%;
    }}
    figure.fig1-inline img {{
      width: 97%;
      max-width: 97%;
    }}
    figure.supp-inline img {{
      width: 72%;
      max-width: 72%;
    }}
    figure.inline-fig figcaption p {{
      font-size: 8.4pt;
      line-height: 1.38;
      color: #000000;
      text-align: justify;
      margin: 2pt 0 2pt 0;
    }}

    .table-inline {{
      width: 100%;
      max-width: 100%;
      box-sizing: border-box;
      margin: 8pt 0 10pt 0;
      break-inside: avoid;
      page-break-inside: avoid;
      background-color: #FFFFFF;
    }}
    .table-inline p:first-child {{
      font-size: 9.2pt;
      line-height: 1.35;
      text-align: justify;
      margin: 0 0 3pt 0;
      break-after: avoid;
    }}
    .table-inline table {{
      width: 100%;
      max-width: 100%;
      table-layout: fixed;
      box-sizing: border-box;
      border-collapse: collapse;
      background-color: #FFFFFF;
      font-size: 6.5pt;
      line-height: 1.22;
      border: 0.75pt solid #000000;
      margin: 2pt 0 3pt 0;
    }}
    .table-inline tr {{
      background-color: #FFFFFF;
      break-inside: avoid;
      page-break-inside: avoid;
    }}
    .table-inline th {{
      background-color: #FFFFFF;
      color: #000000;
      font-weight: bold;
      padding: 2.2pt 1.5pt;
      border: 0.35pt solid #000000;
      border-bottom: 0.75pt solid #000000;
      text-align: center !important;
      vertical-align: middle !important;
      overflow-wrap: break-word;
      word-wrap: break-word;
    }}
{col_width_css}
    .table-inline td {{
      background-color: #FFFFFF;
      color: #000000;
      padding: 2.0pt 1.5pt;
      border: 0.35pt solid #000000;
      vertical-align: middle !important;
      text-align: center !important;
      overflow-wrap: break-word;
      word-wrap: break-word;
    }}
    .table-inline thead tr:first-child th {{
      border-top: 0.75pt solid #000000;
    }}
    .table-inline tr th:first-child,
    .table-inline tr td:first-child {{
      border-left: 0.75pt solid #000000;
    }}
    .table-inline tr th:last-child,
    .table-inline tr td:last-child {{
      border-right: 0.75pt solid #000000;
    }}
    .table-inline tbody tr:nth-child(6) td,
    .table-inline tbody tr:nth-child(12) td {{
      border-bottom: 0.65pt solid #000000;
    }}
    .table-inline tbody tr:last-child td {{
      border-bottom: 0.75pt solid #000000;
    }}
    .table-inline p:last-child {{
      font-size: 7.8pt;
      line-height: 1.35;
      color: #000000;
      margin: 3pt 0 0 0;
      text-align: justify;
    }}

    a.data-link {{
      color: #1155CC;
      text-decoration: underline;
      text-decoration-thickness: 0.45pt;
      text-underline-offset: 1pt;
      overflow-wrap: break-word;
    }}
    a.cit-link {{
      color: #1155CC;
      text-decoration: none;
    }}

    .refs-section {{
      margin-top: 10pt;
      break-inside: auto;
    }}
    .refs-section ol {{
      font-size: 8.4pt;
      line-height: 1.35;
      margin: 4pt 0 0 16pt;
      column-count: 2;
      column-gap: 16pt;
    }}
    .refs-section li {{
      line-height: 1.35;
      margin-bottom: 3pt;
      text-align: left;
      break-inside: avoid;
      overflow-wrap: break-word;
    }}
    .refs-section a.doi-link,
    .refs-section a.pmid-link {{
      color: #1155CC;
      text-decoration: underline;
      text-decoration-thickness: 0.45pt;
      text-underline-offset: 1pt;
    }}
    """

    full_html = f"""<!DOCTYPE html>
    <html lang="en">
    <head>
      <meta charset="utf-8" />
      <title>{CANONICAL_TITLE}</title>
      <meta name="author" content="{AUTHOR_NAME}" />
      <meta name="description" content="{META_SUBJECT}" />
      <meta name="keywords" content="{META_KEYWORDS}" />
      <style>{css}</style>
    </head>
    <body>
      <div class="title-block">
        <div class="doc-kicker">Computational Neuro Oncology &bull; Multiomics Research Article</div>
        <h1 class="paper-title">{parts['title']}</h1>
        <div class="meta-block">{html_meta}</div>
      </div>
      {scope_box_html}
      {html_abs}
      {fig0_html}
      {html_intro_methods}
      {html_31}
      {fig1_html}
      {html_32}
      <div class="table-inline">{html_t1}</div>
      {fig2_html}
      {html_33}
      {fig3_html}
      {html_34}
      {fig4_html}
      {html_35}
      {fig5_html}
      {html_36}
      {fig6_html}
      {fig7_html}
      {html_disc}
      <div class="refs-section">{html_refs}</div>
      {figs1_html}
    </body>
    </html>
    """

    tmp_pdf = PDF_OUT.with_suffix(".tmp.pdf")
    weasyprint.HTML(string=full_html, base_url=str(REPO_ROOT)).write_pdf(str(tmp_pdf))
    doc_pdf = pymupdf.open(str(tmp_pdf))
    inject_exact_citation_gotos(doc_pdf)
    doc_pdf.set_metadata(
        {
            "title": CANONICAL_TITLE,
            "author": AUTHOR_NAME,
            "subject": META_SUBJECT,
            "keywords": META_KEYWORDS,
            "creator": "",
            "producer": "",
            "creationDate": "D:20261229000000Z",
            "modDate": "D:20261229000000Z",
        }
    )
    doc_pdf.del_xml_metadata()
    n_pages = len(doc_pdf)
    doc_pdf.save(str(PDF_OUT), garbage=4, deflate=True, clean=True)
    doc_pdf.close()
    tmp_pdf.unlink(missing_ok=True)
    print(f"Saved PDF: {PDF_OUT} ({n_pages} pages, {PDF_OUT.stat().st_size / 1024:.1f} KB)")
    return n_pages


def set_run_tnr(run: object, font_size: float, bold: bool = False, italic: bool = False, color: tuple[int, int, int] = (0, 0, 0)) -> None:
    run.bold = bold
    run.italic = italic
    run.font.name = "Times New Roman"
    run.font.size = Pt(font_size)
    run.font.color.rgb = RGBColor(*color)
    rPr = run._r.get_or_add_rPr()
    rFonts = rPr.find(qn("w:rFonts"))
    if rFonts is None:
        rFonts = OxmlElement("w:rFonts")
        rPr.insert(0, rFonts)
    for attr in ("ascii", "hAnsi", "cs", "eastAsia"):
        rFonts.set(qn(f"w:{attr}"), "Times New Roman")


def add_internal_bookmark_docx(paragraph: object, bm_id: int, bm_name: str) -> None:
    p_el = paragraph._p
    bs = OxmlElement("w:bookmarkStart")
    bs.set(qn("w:id"), str(bm_id))
    bs.set(qn("w:name"), bm_name)
    be = OxmlElement("w:bookmarkEnd")
    be.set(qn("w:id"), str(bm_id))
    p_el.insert(0, bs)
    p_el.append(be)


def add_internal_hyperlink_docx(
    paragraph: object,
    anchor: str,
    text: str,
    font_name: str = "Times New Roman",
    font_size: float = 10.5,
    color_hex: str = "1155CC",
) -> None:
    hl = OxmlElement("w:hyperlink")
    hl.set(qn("w:anchor"), anchor)
    new_run = OxmlElement("w:r")
    rPr = OxmlElement("w:rPr")
    rFonts = OxmlElement("w:rFonts")
    for attr in ("ascii", "hAnsi", "cs", "eastAsia"):
        rFonts.set(qn(f"w:{attr}"), font_name)
    rPr.append(rFonts)
    col = OxmlElement("w:color"); col.set(qn("w:val"), color_hex); rPr.append(col)
    sz_val = str(int(round(font_size * 2)))
    sz = OxmlElement("w:sz"); sz.set(qn("w:val"), sz_val); rPr.append(sz)
    szCs = OxmlElement("w:szCs"); szCs.set(qn("w:val"), sz_val); rPr.append(szCs)
    new_run.append(rPr)
    t_el = OxmlElement("w:t"); t_el.text = text; new_run.append(t_el)
    hl.append(new_run)
    paragraph._p.append(hl)


def _add_plain_or_linked_docx_runs(
    paragraph: object,
    s: str,
    font_name: str,
    font_size: float,
    bold: bool,
    italic: bool,
    color: tuple[int, int, int],
    linkify_prose: bool,
) -> None:
    if not linkify_prose:
        run = paragraph.add_run(s)
        set_run_tnr(run, font_size=font_size, bold=bold, italic=italic, color=color)
        return
    pat = re.compile(
        r"(sargunbatraa@gmail\.com|0009-0002-8314-6947|https?://[^\s<>\"')]+|\[\d+(?:\s*,\s*\d+)*\])"
    )
    pos = 0
    for m in pat.finditer(s):
        if m.start() > pos:
            r = paragraph.add_run(s[pos : m.start()])
            set_run_tnr(r, font_size=font_size, bold=bold, italic=italic, color=color)
        tok = m.group(1)
        if tok == "sargunbatraa@gmail.com":
            add_hyperlink_docx(paragraph, f"mailto:{tok}", tok, font_name=font_name, font_size=font_size)
        elif tok == "0009-0002-8314-6947":
            add_hyperlink_docx(paragraph, f"https://orcid.org/{tok}", tok, font_name=font_name, font_size=font_size)
        elif tok.startswith("http"):
            stripped = tok.rstrip(".,;:)")
            tail = tok[len(stripped) :]
            add_hyperlink_docx(paragraph, stripped, stripped, font_name=font_name, font_size=font_size)
            if tail:
                rt = paragraph.add_run(tail)
                set_run_tnr(rt, font_size=font_size, bold=bold, italic=italic, color=color)
        else:
            nums = [n.strip() for n in tok[1:-1].split(",")]
            if all(n.isdigit() and 1 <= int(n) <= 32 for n in nums):
                rb = paragraph.add_run("["); set_run_tnr(rb, font_size=font_size, bold=bold, italic=italic, color=color)
                for idx_n, n in enumerate(nums):
                    if idx_n > 0:
                        rc = paragraph.add_run(","); set_run_tnr(rc, font_size=font_size, bold=bold, italic=italic, color=color)
                    add_internal_hyperlink_docx(paragraph, f"ref_{n}", n, font_name=font_name, font_size=font_size)
                re_ = paragraph.add_run("]"); set_run_tnr(re_, font_size=font_size, bold=bold, italic=italic, color=color)
            else:
                rr = paragraph.add_run(tok)
                set_run_tnr(rr, font_size=font_size, bold=bold, italic=italic, color=color)
        pos = m.end()
    if pos < len(s):
        r = paragraph.add_run(s[pos:])
        set_run_tnr(r, font_size=font_size, bold=bold, italic=italic, color=color)


def add_inline_markdown_runs(
    paragraph: object,
    text: str,
    font_name: str = "Times New Roman",
    font_size: float = 10.5,
    color: tuple[int, int, int] = (0, 0, 0),
    linkify_prose: bool = False,
) -> None:
    tokens = re.split(r"(\*\*[^*]+\*\*|\*[^*]+\*|`[^`]+`)", text)
    for tok in tokens:
        if not tok:
            continue
        bold = italic = False
        s = tok
        if tok.startswith("**") and tok.endswith("**"):
            bold = True; s = tok[2:-2]
        elif tok.startswith("*") and tok.endswith("*"):
            italic = True; s = tok[1:-1]
        elif tok.startswith("`") and tok.endswith("`"):
            # Render inline dataset IDs and file paths in plain Times New Roman (no box, no monospace)
            s = tok[1:-1]
        _add_plain_or_linked_docx_runs(paragraph, s, font_name, font_size, bold, italic, color, linkify_prose)


def add_hyperlink_docx(
    paragraph: object,
    url: str,
    text: str,
    font_name: str = "Times New Roman",
    font_size: float = 8.4,
    color_hex: str = "1155CC",
) -> None:
    part = paragraph.part
    r_id = part.relate_to(url, RT.HYPERLINK, is_external=True)
    hyperlink = OxmlElement("w:hyperlink")
    hyperlink.set(qn("r:id"), r_id)
    new_run = OxmlElement("w:r")
    rPr = OxmlElement("w:rPr")
    rFonts = OxmlElement("w:rFonts")
    for attr in ("ascii", "hAnsi", "cs", "eastAsia"):
        rFonts.set(qn(f"w:{attr}"), font_name)
    rPr.append(rFonts)
    col = OxmlElement("w:color"); col.set(qn("w:val"), color_hex); rPr.append(col)
    u = OxmlElement("w:u"); u.set(qn("w:val"), "single"); rPr.append(u)
    sz_val = str(int(round(font_size * 2)))
    sz = OxmlElement("w:sz"); sz.set(qn("w:val"), sz_val); rPr.append(sz)
    szCs = OxmlElement("w:szCs"); szCs.set(qn("w:val"), sz_val); rPr.append(szCs)
    new_run.append(rPr)
    t_el = OxmlElement("w:t"); t_el.text = text; new_run.append(t_el)
    hyperlink.append(new_run)
    paragraph._p.append(hyperlink)


def add_reference_runs_docx(paragraph: object, text: str, font_size: float = 8.4) -> None:
    ref_link_pat = re.compile(r"(doi:(10\.\d{4,9}/[^\s]+?)(?=\.(?:\s|$)|(?:\s|$))|PMID:\s*(\d+))")
    pos = 0
    for m in ref_link_pat.finditer(text):
        if m.start() > pos:
            add_inline_markdown_runs(paragraph, text[pos : m.start()], font_size=font_size)
        if m.group(2):
            doi_val = m.group(2)
            add_hyperlink_docx(paragraph, f"https://doi.org/{doi_val}", f"doi:{doi_val}", font_size=font_size)
        else:
            pmid_val = m.group(3)
            add_hyperlink_docx(paragraph, f"https://pubmed.ncbi.nlm.nih.gov/{pmid_val}/", f"PMID: {pmid_val}", font_size=font_size)
        pos = m.end()
    if pos < len(text):
        add_inline_markdown_runs(paragraph, text[pos:], font_size=font_size)


def set_cell_white_borders(cell: object, top_sz: str = "2", bottom_sz: str = "2", left_sz: str = "2", right_sz: str = "2") -> None:
    tcPr = cell._tc.get_or_add_tcPr()
    for tag in (qn("w:shd"), qn("w:tcBorders")):
        el = tcPr.find(tag)
        if el is not None:
            tcPr.remove(el)
    tcPr.append(parse_xml(f'<w:shd {nsdecls("w")} w:val="clear" w:color="auto" w:fill="FFFFFF"/>'))
    def b_tag(side: str, sz: str) -> str:
        if sz == "0":
            return f'<w:{side} w:val="none" w:sz="0" w:space="0" w:color="FFFFFF"/>'
        return f'<w:{side} w:val="single" w:sz="{sz}" w:space="0" w:color="000000"/>'
    tcPr.append(
        parse_xml(
            f'<w:tcBorders {nsdecls("w")}>'
            + b_tag("top", top_sz)
            + b_tag("left", left_sz)
            + b_tag("bottom", bottom_sz)
            + b_tag("right", right_sz)
            + "</w:tcBorders>"
        )
    )


def add_header_footer_docx(section: object) -> None:
    section.different_first_page_header_footer = True
    hp = section.header.paragraphs[0]
    hp.alignment = WD_ALIGN_PARAGRAPH.LEFT
    hp.text = ""
    hr = hp.add_run(RUNNING_HEADER)
    set_run_tnr(hr, font_size=8.0)
    hp._p.get_or_add_pPr().append(
        parse_xml(f'<w:pBdr {nsdecls("w")}><w:bottom w:val="single" w:sz="4" w:space="2" w:color="000000"/></w:pBdr>')
    )

    def append_styled_field(paragraph: object, instr_text: str) -> None:
        rb = paragraph.add_run(); set_run_tnr(rb, 8.0)
        fc_b = OxmlElement("w:fldChar"); fc_b.set(qn("w:fldCharType"), "begin"); rb._r.append(fc_b)
        ri = paragraph.add_run(); set_run_tnr(ri, 8.0)
        it = OxmlElement("w:instrText"); it.set(qn("xml:space"), "preserve"); it.text = f" {instr_text} "; ri._r.append(it)
        rs = paragraph.add_run(); set_run_tnr(rs, 8.0)
        fc_s = OxmlElement("w:fldChar"); fc_s.set(qn("w:fldCharType"), "separate"); rs._r.append(fc_s)
        re_ = paragraph.add_run(); set_run_tnr(re_, 8.0)
        fc_e = OxmlElement("w:fldChar"); fc_e.set(qn("w:fldCharType"), "end"); re_._r.append(fc_e)

    half_dxa = CONTENT_WIDTH_DXA // 2
    for ftr in (section.first_page_footer, section.footer):
        p0 = ftr.paragraphs[0]; p0.text = ""
        p0.paragraph_format.space_before = Pt(0); p0.paragraph_format.space_after = Pt(0)
        ftbl = ftr.add_table(rows=1, cols=2, width=Inches(CONTENT_WIDTH_IN))
        ftbl.alignment = WD_TABLE_ALIGNMENT.CENTER
        ftbl.autofit = False
        tblPr = ftbl._tbl.tblPr
        for existing in list(tblPr):
            if existing.tag in (qn("w:tblW"), qn("w:tblLayout"), qn("w:tblBorders")):
                tblPr.remove(existing)
        tblPr.append(parse_xml(f'<w:tblW {nsdecls("w")} w:w="{CONTENT_WIDTH_DXA}" w:type="dxa"/>'))
        tblPr.append(parse_xml(f'<w:tblLayout {nsdecls("w")} w:type="fixed"/>'))
        tblPr.append(
            parse_xml(
                f'<w:tblBorders {nsdecls("w")}>'
                f'<w:top w:val="single" w:sz="4" w:space="0" w:color="000000"/>'
                f'<w:left w:val="none" w:sz="0" w:space="0" w:color="FFFFFF"/>'
                f'<w:bottom w:val="none" w:sz="0" w:space="0" w:color="FFFFFF"/>'
                f'<w:right w:val="none" w:sz="0" w:space="0" w:color="FFFFFF"/>'
                f'<w:insideH w:val="none" w:sz="0" w:space="0" w:color="FFFFFF"/>'
                f'<w:insideV w:val="none" w:sz="0" w:space="0" w:color="FFFFFF"/>'
                f"</w:tblBorders>"
            )
        )
        old_grid = ftbl._tbl.find(qn("w:tblGrid"))
        if old_grid is not None:
            ftbl._tbl.remove(old_grid)
        tblPr.addnext(parse_xml(f'<w:tblGrid {nsdecls("w")}><w:gridCol w:w="{half_dxa}"/><w:gridCol w:w="{CONTENT_WIDTH_DXA - half_dxa}"/></w:tblGrid>'))

        c_left, c_right = ftbl.rows[0].cells[0], ftbl.rows[0].cells[1]
        for cell_obj, w_dxa in ((c_left, half_dxa), (c_right, CONTENT_WIDTH_DXA - half_dxa)):
            tcPr = cell_obj._tc.get_or_add_tcPr()
            for existing in list(tcPr):
                if existing.tag == qn("w:tcW"):
                    tcPr.remove(existing)
            tcPr.append(parse_xml(f'<w:tcW {nsdecls("w")} w:w="{w_dxa}" w:type="dxa"/>'))

        pl = c_left.paragraphs[0]; pl.alignment = WD_ALIGN_PARAGRAPH.LEFT
        pl.paragraph_format.space_before = Pt(2)
        rl = pl.add_run(FOOTER_AUTHOR); set_run_tnr(rl, 8.0)

        pr = c_right.paragraphs[0]; pr.alignment = WD_ALIGN_PARAGRAPH.RIGHT
        pr.paragraph_format.space_before = Pt(2)
        r1 = pr.add_run("Page "); set_run_tnr(r1, 8.0)
        append_styled_field(pr, "PAGE")
        r2 = pr.add_run(" of "); set_run_tnr(r2, 8.0)
        append_styled_field(pr, "NUMPAGES")


def add_inline_figure_docx(doc: Document, img_path: Path, caption_md: str, width_in: float = 6.72) -> None:
    pi = doc.add_paragraph()
    pi.alignment = WD_ALIGN_PARAGRAPH.CENTER
    pi.paragraph_format.space_before = Pt(8)
    pi.paragraph_format.space_after = Pt(2)
    pi.paragraph_format.keep_with_next = True
    pi._p.get_or_add_pPr().append(
        parse_xml(f'<w:pBdr {nsdecls("w")}><w:top w:val="single" w:sz="4" w:space="4" w:color="000000"/></w:pBdr>')
    )
    pi.add_run().add_picture(str(img_path), width=Inches(width_in))

    pc = doc.add_paragraph()
    pc.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    pc.paragraph_format.space_after = Pt(8)
    pc.paragraph_format.line_spacing = 1.38
    pc._p.get_or_add_pPr().append(
        parse_xml(f'<w:pBdr {nsdecls("w")}><w:bottom w:val="single" w:sz="4" w:space="4" w:color="000000"/></w:pBdr>')
    )
    add_inline_markdown_runs(pc, caption_md, font_size=8.4, linkify_prose=True)


def render_md_block_to_docx(doc: Document, block_md: str, font_size: float = 10.5, link_refs: bool = False) -> None:
    lines = block_md.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i].rstrip()
        if not line.strip() or line.strip() == "---":
            i += 1; continue
        if line.startswith("### "):
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.LEFT
            p.paragraph_format.space_before = Pt(10); p.paragraph_format.space_after = Pt(3)
            p.paragraph_format.line_spacing = 1.3; p.paragraph_format.keep_with_next = True
            r = p.add_run(line[4:].strip())
            set_run_tnr(r, font_size=10.8, bold=True, italic=True)
            i += 1; continue
        if line.startswith("## "):
            p = doc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.LEFT
            p.paragraph_format.space_before = Pt(12); p.paragraph_format.space_after = Pt(4)
            p.paragraph_format.line_spacing = 1.3; p.paragraph_format.keep_with_next = True
            r = p.add_run(line[3:].strip())
            set_run_tnr(r, font_size=12.0, bold=True)
            p._p.get_or_add_pPr().append(
                parse_xml(f'<w:pBdr {nsdecls("w")}><w:bottom w:val="single" w:sz="6" w:space="2" w:color="000000"/></w:pBdr>')
            )
            i += 1; continue
        if line.startswith("|"):
            tbl_lines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                tbl_lines.append(lines[i].strip()); i += 1
            hdr = [c.strip() for c in tbl_lines[0].strip("|").split("|")]
            body_rows = [[c.strip() for c in rl.strip("|").split("|")] for rl in tbl_lines[2:]]
            tbl = doc.add_table(rows=1 + len(body_rows), cols=len(hdr))
            tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
            tbl.autofit = False
            col_dxas = [int(round(p / 100.0 * CONTENT_WIDTH_DXA)) for p in TABLE1_COL_PCTS]
            col_dxas[-1] += CONTENT_WIDTH_DXA - sum(col_dxas)
            tblPr = tbl._tbl.tblPr
            for existing in list(tblPr):
                if existing.tag in (qn("w:tblW"), qn("w:tblLayout"), qn("w:tblBorders"), qn("w:tblCellMar")):
                    tblPr.remove(existing)
            tblPr.append(parse_xml(f'<w:tblW {nsdecls("w")} w:w="{CONTENT_WIDTH_DXA}" w:type="dxa"/>'))
            tblPr.append(parse_xml(f'<w:tblLayout {nsdecls("w")} w:type="fixed"/>'))
            tblPr.append(
                parse_xml(
                    f'<w:tblBorders {nsdecls("w")}>'
                    '<w:top w:val="single" w:sz="6" w:space="0" w:color="000000"/>'
                    '<w:left w:val="single" w:sz="6" w:space="0" w:color="000000"/>'
                    '<w:bottom w:val="single" w:sz="6" w:space="0" w:color="000000"/>'
                    '<w:right w:val="single" w:sz="6" w:space="0" w:color="000000"/>'
                    '<w:insideH w:val="single" w:sz="3" w:space="0" w:color="000000"/>'
                    '<w:insideV w:val="single" w:sz="3" w:space="0" w:color="000000"/>'
                    "</w:tblBorders>"
                )
            )
            tblPr.append(
                parse_xml(
                    f'<w:tblCellMar {nsdecls("w")}>'
                    '<w:top w:w="30" w:type="dxa"/>'
                    '<w:left w:w="28" w:type="dxa"/>'
                    '<w:bottom w:w="30" w:type="dxa"/>'
                    '<w:right w:w="28" w:type="dxa"/>'
                    "</w:tblCellMar>"
                )
            )
            old_grid = tbl._tbl.find(qn("w:tblGrid"))
            if old_grid is not None:
                tbl._tbl.remove(old_grid)
            tblPr.addnext(parse_xml(f'<w:tblGrid {nsdecls("w")}>' + "".join(f'<w:gridCol w:w="{w}"/>' for w in col_dxas) + "</w:tblGrid>"))

            for j, htxt in enumerate(hdr):
                cell = tbl.rows[0].cells[j]
                cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
                tcPr = cell._tc.get_or_add_tcPr()
                for existing in list(tcPr):
                    if existing.tag == qn("w:tcW"):
                        tcPr.remove(existing)
                tcPr.append(parse_xml(f'<w:tcW {nsdecls("w")} w:w="{col_dxas[j]}" w:type="dxa"/>'))
                l_sz = "6" if j == 0 else "3"
                r_sz = "6" if j == len(hdr) - 1 else "3"
                set_cell_white_borders(cell, top_sz="6", bottom_sz="6", left_sz=l_sz, right_sz=r_sz)
                cp = cell.paragraphs[0]; cp.alignment = WD_ALIGN_PARAGRAPH.CENTER
                cp.paragraph_format.space_before = Pt(1.5); cp.paragraph_format.space_after = Pt(1.5)
                cp.paragraph_format.line_spacing = 1.15
                add_inline_markdown_runs(cp, htxt, font_size=6.5)
                for r in cp.runs:
                    r.bold = True

            for ri, rvals in enumerate(body_rows):
                is_last = ri == len(body_rows) - 1; is_div = ri in (5, 11)
                bsz = "6" if is_last else ("5" if is_div else "3")
                for j, vtxt in enumerate(rvals):
                    cell = tbl.rows[ri + 1].cells[j]
                    cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
                    tcPr = cell._tc.get_or_add_tcPr()
                    for existing in list(tcPr):
                        if existing.tag == qn("w:tcW"):
                            tcPr.remove(existing)
                    tcPr.append(parse_xml(f'<w:tcW {nsdecls("w")} w:w="{col_dxas[j]}" w:type="dxa"/>'))
                    l_sz = "6" if j == 0 else "3"
                    r_sz = "6" if j == len(hdr) - 1 else "3"
                    set_cell_white_borders(cell, top_sz="3", bottom_sz=bsz, left_sz=l_sz, right_sz=r_sz)
                    cp = cell.paragraphs[0]; cp.alignment = WD_ALIGN_PARAGRAPH.CENTER
                    cp.paragraph_format.space_before = Pt(1.2); cp.paragraph_format.space_after = Pt(1.2)
                    cp.paragraph_format.line_spacing = 1.15
                    add_inline_markdown_runs(cp, vtxt, font_size=6.5)
            continue
        if line.startswith("- "):
            p = doc.add_paragraph(style="List Bullet")
            p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
            p.paragraph_format.space_after = Pt(3.0); p.paragraph_format.line_spacing = 1.5
            add_inline_markdown_runs(p, line[2:].strip(), font_size=font_size, linkify_prose=True)
            i += 1; continue
        m_num = re.match(r"^(\d+)\.\s+", line)
        if m_num:
            ref_num = int(m_num.group(1))
            txt_item = re.sub(r"^\d+\.\s+", "", line).strip()
            p = doc.add_paragraph(style="List Number")
            if link_refs:
                p.alignment = WD_ALIGN_PARAGRAPH.LEFT
                p.paragraph_format.space_after = Pt(2.5); p.paragraph_format.line_spacing = 1.35
                add_reference_runs_docx(p, txt_item, font_size=8.4)
                add_internal_bookmark_docx(p, ref_num, f"ref_{ref_num}")
            else:
                p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
                p.paragraph_format.space_after = Pt(3.0); p.paragraph_format.line_spacing = 1.5
                add_inline_markdown_runs(p, txt_item, font_size=font_size, linkify_prose=True)
            i += 1; continue
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        p.paragraph_format.space_after = Pt(6.0); p.paragraph_format.line_spacing = 1.5
        add_inline_markdown_runs(p, line.strip(), font_size=font_size, linkify_prose=True)
        i += 1


def build_docx(md: str) -> None:
    legends = extract_figure_legends(md)
    parts = split_sections(md)

    doc = Document()
    # Set Normal style explicitly to Times New Roman 10.5 pt, 1.5 line spacing, autoHyphenation off
    normal_style = doc.styles["Normal"]
    normal_style.font.name = "Times New Roman"
    normal_style.font.size = Pt(10.5)
    normal_style.font.color.rgb = RGBColor(0, 0, 0)
    normal_style.paragraph_format.line_spacing = 1.5
    doc.settings.element.append(parse_xml(f'<w:autoHyphenation {nsdecls("w")} w:val="0"/>'))

    doc.core_properties.author = AUTHOR_NAME
    doc.core_properties.title = CANONICAL_TITLE
    doc.core_properties.subject = META_SUBJECT
    doc.core_properties.keywords = META_KEYWORDS
    doc.core_properties.comments = ""
    doc.core_properties.last_modified_by = AUTHOR_NAME
    doc.core_properties.created = datetime(2026, 12, 29, 0, 0, 0, tzinfo=timezone.utc)
    doc.core_properties.modified = datetime(2026, 12, 29, 0, 0, 0, tzinfo=timezone.utc)

    s0 = doc.sections[0]
    s0.page_width = Inches(8.5); s0.page_height = Inches(11.0)
    s0.top_margin = Inches(0.85); s0.bottom_margin = Inches(0.85)
    s0.left_margin = Inches(0.85); s0.right_margin = Inches(0.85)
    add_header_footer_docx(s0)

    pk = doc.add_paragraph(); pk.paragraph_format.space_after = Pt(3)
    pk._p.get_or_add_pPr().append(
        parse_xml(f'<w:pBdr {nsdecls("w")}><w:top w:val="single" w:sz="12" w:space="4" w:color="000000"/></w:pBdr>')
    )
    rk = pk.add_run("COMPUTATIONAL NEURO ONCOLOGY  •  MULTIOMICS RESEARCH ARTICLE")
    set_run_tnr(rk, font_size=8.0, bold=True)

    pt = doc.add_paragraph(); pt.paragraph_format.space_after = Pt(5); pt.paragraph_format.line_spacing = 1.2
    rt = pt.add_run(parts["title"])
    set_run_tnr(rt, font_size=16.0, bold=True)

    for ml in parts["meta"].split("\n\n"):
        pm = doc.add_paragraph(); pm.paragraph_format.space_after = Pt(2.0); pm.paragraph_format.line_spacing = 1.38
        add_inline_markdown_runs(pm, ml.strip(), font_size=9.2, linkify_prose=True)

    psep = doc.add_paragraph()
    psep._p.get_or_add_pPr().append(
        parse_xml(f'<w:pBdr {nsdecls("w")}><w:bottom w:val="single" w:sz="8" w:space="2" w:color="000000"/></w:pBdr>')
    )
    psep.paragraph_format.space_after = Pt(8)

    pn = doc.add_paragraph()
    pn.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    pn.paragraph_format.space_before = Pt(2); pn.paragraph_format.space_after = Pt(9); pn.paragraph_format.line_spacing = 1.42
    pn_pPr = pn._p.get_or_add_pPr()
    pn_pPr.append(parse_xml(f'<w:shd {nsdecls("w")} w:val="clear" w:color="auto" w:fill="FFFFFF"/>'))
    pn_pPr.append(
        parse_xml(
            f'<w:pBdr {nsdecls("w")}>'
            f'<w:top w:val="single" w:sz="4" w:space="5" w:color="000000"/>'
            f'<w:left w:val="single" w:sz="4" w:space="6" w:color="000000"/>'
            f'<w:bottom w:val="single" w:sz="4" w:space="5" w:color="000000"/>'
            f'<w:right w:val="single" w:sz="4" w:space="6" w:color="000000"/>'
            f"</w:pBdr>"
        )
    )
    add_inline_markdown_runs(pn, METHODOLOGICAL_NOTE_MD, font_size=8.6)

    render_md_block_to_docx(doc, parts["abstract"], font_size=10.5)
    add_inline_figure_docx(doc, FIG_DIR / FIG_FILES["Graphical Abstract."], legends["Graphical Abstract."], width_in=6.72)
    render_md_block_to_docx(doc, parts["intro_methods"], font_size=10.5)
    render_md_block_to_docx(doc, parts["res_31"], font_size=10.5)
    add_inline_figure_docx(doc, FIG_DIR / FIG_FILES["Figure 1."], legends["Figure 1."], width_in=6.62)
    render_md_block_to_docx(doc, parts["res_32"], font_size=10.5)
    render_md_block_to_docx(doc, parts["table_1"], font_size=7.8)
    add_inline_figure_docx(doc, FIG_DIR / FIG_FILES["Figure 2."], legends["Figure 2."], width_in=6.72)
    render_md_block_to_docx(doc, parts["res_33"], font_size=10.5)
    add_inline_figure_docx(doc, FIG_DIR / FIG_FILES["Figure 3."], legends["Figure 3."], width_in=6.72)
    render_md_block_to_docx(doc, parts["res_34"], font_size=10.5)
    add_inline_figure_docx(doc, FIG_DIR / FIG_FILES["Figure 4."], legends["Figure 4."], width_in=6.72)
    render_md_block_to_docx(doc, parts["res_35"], font_size=10.5)
    add_inline_figure_docx(doc, FIG_DIR / FIG_FILES["Figure 5."], legends["Figure 5."], width_in=6.72)
    render_md_block_to_docx(doc, parts["res_36"], font_size=10.5)
    add_inline_figure_docx(doc, FIG_DIR / FIG_FILES["Figure 6."], legends["Figure 6."], width_in=6.72)
    add_inline_figure_docx(doc, FIG_DIR / FIG_FILES["Figure 7."], legends["Figure 7."], width_in=6.72)
    render_md_block_to_docx(doc, parts["disc_end"], font_size=10.5)
    render_md_block_to_docx(doc, parts["refs"], font_size=8.4, link_refs=True)
    add_inline_figure_docx(doc, STRING_RAW_PNG, SUPP_FIG_CAPTION, width_in=5.0)

    doc.save(str(DOCX_OUT))
    print(f"Saved DOCX: {DOCX_OUT} ({DOCX_OUT.stat().st_size / 1024:.1f} KB)")


def copy_supp_excel() -> None:
    shutil.copy2(SUPP_SRC, SUPP_DST)
    h1 = hashlib.sha256(SUPP_SRC.read_bytes()).hexdigest()
    h2 = hashlib.sha256(SUPP_DST.read_bytes()).hexdigest()
    assert h1 == h2, "SHA-256 mismatch copying Supplementary_Tables.xlsx!"
    print(f"Synced Excel: {SUPP_DST} ({SUPP_DST.stat().st_size / 1024:.1f} KB, SHA-256={h2[:16]}...)")


def render_pdf_preview_pngs() -> Path:
    out_dir = Path("/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/e7cb973f-d4d4-4fdc-89b0-dd83e6bc2bbf/scratch/pdf_final_check")
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    doc_pdf = pymupdf.open(str(PDF_OUT))
    for i, page in enumerate(doc_pdf, start=1):
        pix = page.get_pixmap(dpi=115)
        pix.save(str(out_dir / f"page_{i:02d}.png"))
    print(f"Rendered {len(doc_pdf)} PDF preview PNGs to {out_dir}")
    doc_pdf.close()
    return out_dir


def main() -> None:
    md = MD_PATH.read_text(encoding="utf-8")
    build_pdf(md)
    build_docx(md)
    copy_supp_excel()
    render_pdf_preview_pngs()


if __name__ == "__main__":
    main()
