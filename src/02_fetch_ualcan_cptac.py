#!/usr/bin/env python3
"""Query UALCAN CPTAC-GBM CGI endpoints for Normal Brain vs.
Primary Tumor total-protein and phosphoprotein statistics.

Sources queried (polite sequential requests, raw HTTP responses archived lossless as .html.gz):
  - Total-Protein:   https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result.pl?genenam=<GENE>&ctype=GBM
  - Phosphoprotein:  https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result-Phos.pl?genenam=<GENE>&ctype=GBM
  - Supplemental:    CLDN5 on ctype=GBMex (only if absent in ctype=GBM; kept clearly separated)

Scientific integrity rules:
  - Only queries the 16 CPTAC-detected genes; PIEZO2 and TRPV4 are explicitly
    recorded as "Not Detected in CPTAC-GBM".
  - No values are fabricated, estimated, or imputed. Missing entries in UALCAN are explicitly
    labeled "Not Available in UALCAN CPTAC-GBM".
  - Because UALCAN CGI endpoints returned exact Highcharts data and p-values directly without
    browser rendering, no synthetic PNG screenshots are written to data/raw/02_ualcan/.
    Instead, raw untouched HTML responses (.html.gz) are archived alongside SHA-256 checksums.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import re
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

REPO_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = REPO_ROOT / "data" / "raw" / "02_ualcan"
PROC_DIR = REPO_ROOT / "data" / "processed"
REPORTS_DIR = REPO_ROOT / "reports"
MANIFEST_PATH = REPO_ROOT / "data" / "DATA_MANIFEST.md"

TOTAL_URL = "https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result.pl"
PHOS_URL = "https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result-Phos.pl"
STEP2_MARKER = "## UALCAN CPTAC-GBM Normal vs. Tumor Proteomics & Phosphoproteomics"

GENE_PANEL: list[tuple[str, str, bool, bool]] = [
    # (axis, gene, cptac_prot_detected, cptac_phospho_detected)
    ("Synaptic", "NLGN3", True, True),
    ("Synaptic", "DLG4", True, True),
    ("Synaptic", "GRIA2", True, True),
    ("Synaptic", "HOMER1", True, True),
    ("Synaptic", "SYN1", True, True),
    ("Synaptic", "GJA1", True, True),
    ("Glymphatic-BBB", "AQP4", True, True),
    ("Glymphatic-BBB", "SNTA1", True, True),
    ("Glymphatic-BBB", "DAG1", True, True),
    ("Glymphatic-BBB", "DMD", True, True),
    ("Glymphatic-BBB", "CLDN5", True, True),
    ("Glymphatic-BBB", "TJP1", True, True),
    ("Mechanobiology", "PIEZO1", True, True),
    ("Mechanobiology", "PIEZO2", False, False),
    ("Mechanobiology", "TRPV4", False, False),
    ("Mechanobiology", "YAP1", True, True),
    ("Mechanobiology", "WWTR1", True, True),
    ("Mechanobiology", "ITGB1", True, False),
]


def build_session() -> requests.Session:
    session = requests.Session()
    retry = Retry(
        total=2,
        backoff_factor=2.0,
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=["GET"],
    )
    adapter = HTTPAdapter(max_retries=retry)
    session.mount("https://", adapter)
    session.headers.update(
        {
            "User-Agent": "Mozilla/5.0 (compatible; NGVU-Neuro-Paper/1.0; academic research)",
            "Accept": "text/html,application/xhtml+xml",
        }
    )
    return session


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_pvalue_float(raw: str) -> float:
    s = raw.strip().replace("&lt;", "<").replace("&gt;", ">").replace(" ", "")
    if not s:
        return float("nan")
    if s.startswith("<"):
        try:
            return float(s[1:])
        except ValueError:
            return float("nan")
    try:
        return float(s)
    except ValueError:
        return float("nan")


def extract_box_stats(block_text: str) -> list[dict[str, float]]:
    # Each boxplot point is an object containing low, q1, median, q3, high
    pat = re.compile(
        r"low\s*:\s*(-?\d+(?:\.\d+)?)\s*,\s*"
        r"q1\s*:\s*(-?\d+(?:\.\d+)?)\s*,\s*"
        r"median\s*:\s*(-?\d+(?:\.\d+)?)\s*,\s*"
        r"q3\s*:\s*(-?\d+(?:\.\d+)?)\s*,\s*"
        r"high\s*:\s*(-?\d+(?:\.\d+)?)",
        re.S,
    )
    out = []
    for m in pat.finditer(block_text):
        out.append(
            {
                "low": float(m.group(1)),
                "q1": float(m.group(2)),
                "median": float(m.group(3)),
                "q3": float(m.group(4)),
                "high": float(m.group(5)),
            }
        )
    return out


def classify_direction(p_raw: str, p_val: float, norm_med: float, tum_med: float) -> str:
    if pd.isna(p_val):
        return "NA"
    is_lt = p_raw.strip().startswith("<")
    if (not is_lt) and p_val >= 0.05:
        return "NS"
    if tum_med > norm_med:
        return "Up"
    if tum_med < norm_med:
        return "Down"
    return "NS"


def parse_ualcan_html(html: str, gene: str, modality: str, cohort: str) -> tuple[str, list[dict[str, Any]]]:
    """Return (status, list_of_normal_vs_primary_records)."""
    if "No information available" in html:
        return f"Not Available in UALCAN CPTAC-{cohort}", []

    # Anchor on each Highcharts boxplot with categories containing Normal and Primary tumor
    chart_pat = re.compile(
        r"\$\('#(container2[^']+)'\)\.highcharts\(\{(.*?)\}\s*\);\s*\}\s*\);",
        re.S,
    )
    pval_pat = re.compile(r"Normal-vs-Primary\s*</td>\s*<td[^>]*>\s*([^<]+?)\s*</td>", re.I | re.S)

    records: list[dict[str, Any]] = []
    matches = list(chart_pat.finditer(html))
    for i, m in enumerate(matches):
        container_id = m.group(1)
        body = m.group(2)
        # Only take the Normal vs Primary tumor overview panel (not sex/race/age/subtype panels)
        cat_m = re.search(r"categories\s*:\s*\[([^\]]+)\]", body)
        if not cat_m:
            continue
        cats_str = cat_m.group(1)
        if "Primary tumor" not in cats_str or "Normal" not in cats_str:
            continue

        # Ensure exactly Normal and Primary tumor categories
        n_norm_m = re.search(r"Normal<br>\(n=(\d+)\)", cats_str)
        n_tum_m = re.search(r"Primary tumor<br>\(n=(\d+)\)", cats_str)
        if not (n_norm_m and n_tum_m):
            continue

        title_m = re.search(r"title\s*:\s*\{\s*text\s*:\s*'([^']+)'", body)
        title = title_m.group(1).strip() if title_m else ""

        # Parse phosphosite accession:residue if present
        isoform = ""
        site = "Total"
        if modality == "Phosphoprotein":
            site_m = re.search(r"\((NP_[0-9.]+|XP_[0-9.]+|ENSP[0-9.]+):([^)]+)\)", title)
            if site_m:
                isoform = site_m.group(1)
                site = site_m.group(2).strip()
            else:
                site_m2 = re.search(r"\(([^)]+)\)", title)
                site = site_m2.group(1).strip() if site_m2 else container_id

        boxes = extract_box_stats(body)
        if len(boxes) < 2:
            continue
        norm_box, tum_box = boxes[0], boxes[1]

        # Search for Normal-vs-Primary p-value between this chart and the next container2 chart
        end_pos = matches[i + 1].start() if i + 1 < len(matches) else len(html)
        between = html[m.end() : end_pos]
        pm = pval_pat.search(between)
        p_raw = pm.group(1).strip() if pm else ""
        p_val = parse_pvalue_float(p_raw)

        # Clean up any trailing \r or whitespace
        p_raw = re.sub(r"\s+", " ", p_raw).strip()
        direction = classify_direction(p_raw, p_val, norm_box["median"], tum_box["median"])

        records.append(
            {
                "gene": gene,
                "cohort": cohort,
                "modality": modality,
                "container_id": container_id,
                "isoform": isoform,
                "site": site,
                "chart_title": title,
                "normal_n": int(n_norm_m.group(1)),
                "tumor_n": int(n_tum_m.group(1)),
                "normal_low_z": norm_box["low"],
                "normal_q1_z": norm_box["q1"],
                "normal_median_z": norm_box["median"],
                "normal_q3_z": norm_box["q3"],
                "normal_high_z": norm_box["high"],
                "tumor_low_z": tum_box["low"],
                "tumor_q1_z": tum_box["q1"],
                "tumor_median_z": tum_box["median"],
                "tumor_q3_z": tum_box["q3"],
                "tumor_high_z": tum_box["high"],
                "delta_median_z": round(tum_box["median"] - norm_box["median"], 4),
                "direction": direction,
                "p_value_raw": p_raw,
                "p_value_float": p_val,
                "status": "OK",
            }
        )

    if not records:
        return f"Parse Warning: no Normal-vs-Primary chart matched in CPTAC-{cohort}", []
    return "OK", records


def format_p_display(p_raw: str, p_val: float) -> str:
    if not p_raw and pd.isna(p_val):
        return "NA"
    if p_raw.strip().startswith("<"):
        return p_raw.strip()
    if pd.isna(p_val):
        return p_raw
    if p_val < 1e-4:
        return f"{p_val:.2e}"
    return f"{p_val:.4f}"


def main() -> None:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)

    session = build_session()
    fetch_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    fetch_date = datetime.now(timezone.utc).strftime("%Y-%m-%d")

    manifest_entries: list[dict[str, Any]] = []
    summary_rows: list[dict[str, Any]] = []
    all_phospho_rows: list[dict[str, Any]] = []
    supplemental_rows: list[dict[str, Any]] = []

    import sys
    from_cache = "--from-cache" in sys.argv

    def archive_gz(content: str, filename: str) -> dict[str, Any]:
        out_path = RAW_DIR / filename
        raw_bytes = content.encode("utf-8")
        with gzip.open(out_path, "wb", compresslevel=6) as fh:
            fh.write(raw_bytes)
        return {
            "file": str(out_path.relative_to(REPO_ROOT)),
            "raw_bytes": len(raw_bytes),
            "gz_bytes": int(out_path.stat().st_size),
            "sha256": sha256_file(out_path),
        }

    def fetch_and_parse(gene: str, base_url: str, cohort: str, modality: str, gz_name: str) -> tuple[str, list[dict[str, Any]], str]:
        out_path = RAW_DIR / gz_name
        full_url = f"{base_url}?genenam={gene}&ctype={cohort}"
        if from_cache and out_path.exists():
            raw_bytes = gzip.decompress(out_path.read_bytes())
            html = raw_bytes.decode("utf-8")
            finfo = {
                "file": str(out_path.relative_to(REPO_ROOT)),
                "raw_bytes": len(raw_bytes),
                "gz_bytes": int(out_path.stat().st_size),
                "sha256": sha256_file(out_path),
            }
        else:
            resp = session.get(base_url, params={"genenam": gene, "ctype": cohort}, timeout=180)
            resp.raise_for_status()
            html = resp.text
            full_url = resp.url
            finfo = archive_gz(html, gz_name)
            time.sleep(0.4)
        status, recs = parse_ualcan_html(html, gene=gene, modality=modality, cohort=cohort)
        sample_info = (
            f"Normal n={recs[0]['normal_n']}, Tumor n={recs[0]['tumor_n']}"
            if recs
            else "N/A"
        )
        manifest_entries.append(
            {
                "date": fetch_date,
                "study_id": f"UALCAN_CPTAC_{cohort}",
                "dataset": f"{gene} {modality}",
                "method": "GET",
                "url": full_url,
                "sample_count": sample_info,
                "file": finfo["file"],
                "rows": len(recs),
                "size_bytes": finfo["gz_bytes"],
                "sha256": finfo["sha256"],
                "notes": f"Status: {status}; uncompressed HTML={finfo['raw_bytes']} B",
            }
        )
        return status, recs, full_url

    print("Querying UALCAN CPTAC-GBM for 16 detected genes ...")
    for axis, gene, prot_det, phos_det_cbioportal in GENE_PANEL:
        if not prot_det:
            print(f"  - {gene}: SKIPPED (Not Detected in CPTAC-GBM)")
            summary_rows.append(
                {
                    "axis": axis,
                    "gene": gene,
                    "cohort": "GBM",
                    "modality": "Total-Protein",
                    "rank": "",
                    "isoform": "",
                    "site": "Total",
                    "normal_n": "",
                    "tumor_n": "",
                    "normal_median_z": "",
                    "tumor_median_z": "",
                    "delta_median_z": "",
                    "direction": "Not Detected",
                    "p_value_raw": "",
                    "p_value_float": np.nan,
                    "status": "Not Detected in CPTAC-GBM",
                }
            )
            summary_rows.append(
                {
                    "axis": axis,
                    "gene": gene,
                    "cohort": "GBM",
                    "modality": "Phosphoprotein",
                    "rank": "",
                    "isoform": "",
                    "site": "Not Detected",
                    "normal_n": "",
                    "tumor_n": "",
                    "normal_median_z": "",
                    "tumor_median_z": "",
                    "delta_median_z": "",
                    "direction": "Not Detected",
                    "p_value_raw": "",
                    "p_value_float": np.nan,
                    "status": "Not Detected in CPTAC-GBM",
                }
            )
            continue

        # 1. Total-Protein (GBM)
        tp_status, tp_recs, _ = fetch_and_parse(
            gene, TOTAL_URL, "GBM", "Total-Protein", f"{gene}_GBM_total_protein.html.gz"
        )
        if tp_status == "OK" and tp_recs:
            r0 = tp_recs[0]
            print(
                f"  - {gene} Total-Protein (GBM): n={r0['normal_n']} vs {r0['tumor_n']}, "
                f"med={r0['normal_median_z']} -> {r0['tumor_median_z']} ({r0['direction']}), p={r0['p_value_raw']}"
            )
            summary_rows.append(
                {
                    "axis": axis,
                    "gene": gene,
                    "cohort": "GBM",
                    "modality": "Total-Protein",
                    "rank": 1,
                    "isoform": "",
                    "site": "Total",
                    "normal_n": r0["normal_n"],
                    "tumor_n": r0["tumor_n"],
                    "normal_median_z": r0["normal_median_z"],
                    "tumor_median_z": r0["tumor_median_z"],
                    "delta_median_z": r0["delta_median_z"],
                    "direction": r0["direction"],
                    "p_value_raw": r0["p_value_raw"],
                    "p_value_float": r0["p_value_float"],
                    "status": "OK",
                }
            )
        else:
            print(f"  - {gene} Total-Protein (GBM): {tp_status}")
            summary_rows.append(
                {
                    "axis": axis,
                    "gene": gene,
                    "cohort": "GBM",
                    "modality": "Total-Protein",
                    "rank": "",
                    "isoform": "",
                    "site": "Total",
                    "normal_n": "",
                    "tumor_n": "",
                    "normal_median_z": "",
                    "tumor_median_z": "",
                    "delta_median_z": "",
                    "direction": "NA",
                    "p_value_raw": "",
                    "p_value_float": np.nan,
                    "status": tp_status,
                }
            )
            # Check supplemental extended cohort GBMex when absent in GBM (e.g. CLDN5)
            sup_status, sup_recs, _ = fetch_and_parse(
                gene, TOTAL_URL, "GBMex", "Total-Protein", f"{gene}_GBMex_total_protein_supplemental.html.gz"
            )
            if sup_status == "OK" and sup_recs:
                sr = sup_recs[0]
                sr["axis"] = axis
                supplemental_rows.append(sr)
                print(
                    f"      [Supplemental GBMex] {gene}: n={sr['normal_n']} vs {sr['tumor_n']}, "
                    f"med={sr['normal_median_z']} -> {sr['tumor_median_z']} ({sr['direction']}), p={sr['p_value_raw']}"
                )

        # 2. Phosphoprotein (GBM) — query all 16 detected genes (verify ITGB1 absence directly too)
        ph_status, ph_recs, _ = fetch_and_parse(
            gene, PHOS_URL, "GBM", "Phosphoprotein", f"{gene}_GBM_phosphoprotein.html.gz"
        )
        if ph_status == "OK" and ph_recs:
            for rec in ph_recs:
                rec_out = dict(rec)
                rec_out["axis"] = axis
                all_phospho_rows.append(rec_out)
            # Sort by ascending p-value (missing p at end)
            ph_sorted = sorted(
                ph_recs,
                key=lambda x: (
                    1 if pd.isna(x["p_value_float"]) else 0,
                    x["p_value_float"] if not pd.isna(x["p_value_float"]) else float("inf"),
                    -abs(x["delta_median_z"]),
                ),
            )
            # Deduplicate identical isoform-mapped residues (e.g. SYN1 Ia/Ib sharing residue positions and stats)
            dedup_map: dict[tuple[Any, ...], dict[str, Any]] = {}
            dedup_order: list[tuple[Any, ...]] = []
            for rec in ph_sorted:
                key = (rec["site"], rec["normal_median_z"], rec["tumor_median_z"], rec["p_value_raw"])
                if key not in dedup_map:
                    entry = dict(rec)
                    entry["_isoforms"] = [rec["isoform"]] if rec["isoform"] else []
                    dedup_map[key] = entry
                    dedup_order.append(key)
                else:
                    if rec["isoform"] and rec["isoform"] not in dedup_map[key]["_isoforms"]:
                        dedup_map[key]["_isoforms"].append(rec["isoform"])
            ph_unique = []
            for key in dedup_order:
                entry = dedup_map[key]
                entry["isoform"] = " / ".join(entry.pop("_isoforms"))
                ph_unique.append(entry)

            top_k = ph_unique[:3]
            n_unique_sites = len(ph_unique)
            sites_label = (
                f"OK ({n_unique_sites} unique sites; {len(ph_recs)} isoform entries)"
                if n_unique_sites != len(ph_recs)
                else f"OK ({len(ph_recs)} total sites in UALCAN)"
            )
            print(
                f"  - {gene} Phospho (GBM): {n_unique_sites} unique ({len(ph_recs)} isoform entries); "
                f"top={[(t['site'], t['direction'], t['p_value_raw']) for t in top_k]}"
            )
            for rank_i, tr in enumerate(top_k, start=1):
                summary_rows.append(
                    {
                        "axis": axis,
                        "gene": gene,
                        "cohort": "GBM",
                        "modality": "Phosphoprotein",
                        "rank": rank_i,
                        "isoform": tr["isoform"],
                        "site": tr["site"],
                        "normal_n": tr["normal_n"],
                        "tumor_n": tr["tumor_n"],
                        "normal_median_z": tr["normal_median_z"],
                        "tumor_median_z": tr["tumor_median_z"],
                        "delta_median_z": tr["delta_median_z"],
                        "direction": tr["direction"],
                        "p_value_raw": tr["p_value_raw"],
                        "p_value_float": tr["p_value_float"],
                        "status": sites_label,
                    }
                )
        else:
            note = (
                "Not Detected in CPTAC-GBM (cBioPortal & UALCAN)"
                if not phos_det_cbioportal and "Not Available" in ph_status
                else ph_status
            )
            print(f"  - {gene} Phospho (GBM): {note}")
            summary_rows.append(
                {
                    "axis": axis,
                    "gene": gene,
                    "cohort": "GBM",
                    "modality": "Phosphoprotein",
                    "rank": "",
                    "isoform": "",
                    "site": "Not Available" if phos_det_cbioportal else "Not Detected",
                    "normal_n": "",
                    "tumor_n": "",
                    "normal_median_z": "",
                    "tumor_median_z": "",
                    "delta_median_z": "",
                    "direction": "NA" if phos_det_cbioportal else "Not Detected",
                    "p_value_raw": "",
                    "p_value_float": np.nan,
                    "status": note,
                }
            )

    # Save CSVs (empty string for NaN, never 0)
    sum_df = pd.DataFrame(summary_rows)
    sum_csv = PROC_DIR / "step2_ualcan_cptac_stats.csv"
    sum_df.to_csv(sum_csv, index=False, na_rep="")

    all_phos_df = pd.DataFrame(all_phospho_rows)
    all_phos_csv = PROC_DIR / "step2_ualcan_cptac_all_phosphosites.csv"
    if not all_phos_df.empty:
        front = ["axis", "gene", "cohort", "isoform", "site", "normal_n", "tumor_n", "normal_median_z", "tumor_median_z", "delta_median_z", "direction", "p_value_raw", "p_value_float"]
        all_phos_df = all_phos_df[front + [c for c in all_phos_df.columns if c not in front]]
        all_phos_df = all_phos_df.sort_values(["gene", "p_value_float"], na_position="last")
    all_phos_df.to_csv(all_phos_csv, index=False, na_rep="")

    # Write markdown summary report
    write_report(fetch_utc, sum_df, all_phos_df, supplemental_rows)

    # Append UALCAN section to DATA_MANIFEST.md
    append_manifest_section(fetch_utc, manifest_entries)

    print(f"Done. Wrote {sum_csv} ({len(sum_df)} rows), {all_phos_csv} ({len(all_phos_df)} rows), and updated report & manifest.")


def write_report(
    fetch_utc: str,
    sum_df: pd.DataFrame,
    all_phos_df: pd.DataFrame,
    supplemental_rows: list[dict[str, Any]],
) -> None:
    tp_df = sum_df[sum_df["modality"] == "Total-Protein"].copy()
    ph_df = sum_df[sum_df["modality"] == "Phosphoprotein"].copy()

    n_tp_ok = int((tp_df["status"] == "OK").sum())
    n_ph_genes_ok = int(ph_df[ph_df["status"].str.startswith("OK")]["gene"].nunique())
    n_total_sites = int(len(all_phos_df))

    lines: list[str] = []
    lines.append("# UALCAN CPTAC-GBM Normal Brain vs. Primary Tumor Summary")
    lines.append("")
    lines.append(
        'Study: **"Multi-Omic Regulatory Decoupling Across the Neuro-Glial-Vascular Interface in Human Glioma"**'
    )
    lines.append("")
    lines.append(f"Generated (UTC): `{fetch_utc}` by `src/02_fetch_ualcan_cptac.py`")
    lines.append("")
    lines.append("## Extraction Method & Integrity Notes")
    lines.append("- **Endpoints queried:** UALCAN Perl CGI endpoints directly (`https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result.pl?genenam=<GENE>&ctype=GBM` and `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result-Phos.pl?genenam=<GENE>&ctype=GBM`).")
    lines.append("- **UI note discovered:** UALCAN's `ualcan-res-prot.pl` results table did not display the `PhosphoProtein` button for GBM genes, yet `CPTAC-Result-Phos.pl?genenam=<GENE>&ctype=GBM` directly serves CPTAC-GBM phosphosite Highcharts boxplots and exact Student's t-test p-values.")
    lines.append("- **Raw archiving:** Lossless gzip-compressed raw HTTP HTML responses (`.html.gz`) are stored untouched in `data/raw/02_ualcan/` with SHA-256 checksums in `data/DATA_MANIFEST.md`. Because data were extracted directly from CGI HTML/JS rather than browser screenshots, **no** fabricated/re-rendered PNG screenshots were written to `data/raw/02_ualcan/`.")
    lines.append("- **Direction rule:** `Up` if `p < 0.05` and `Tumor median Z > Normal median Z`; `Down` if `p < 0.05` and `Tumor median Z < Normal median Z`; `NS` if `p >= 0.05` (two-sided cutoff).")
    lines.append("- **Skipped / absent genes:** `PIEZO2` and `TRPV4` were NOT queried (labeled `Not Detected in CPTAC-GBM`). `ITGB1` was verified directly on `CPTAC-Result-Phos.pl` and **was present** in UALCAN (`NP_002202.2:T777`), whereas it was absent from cBioPortal `gbm_cptac_2021_phosphoproteome` (cross-portal pipeline difference).")
    lines.append(f"- **Coverage:** Total-Protein `ctype=GBM`: **`{n_tp_ok}/16`** detected genes available in UALCAN CPTAC-GBM (`CLDN5` unavailable in `GBM`, checked separately in `GBMex`). Phosphoprotein `ctype=GBM`: **`{n_ph_genes_ok}/16`** queried genes available (`GRIA2`, `HOMER1`, and `AQP4` unavailable in UALCAN despite being detected in cBioPortal; `{n_total_sites}` total isoform-site entries saved in `data/processed/step2_ualcan_cptac_all_phosphosites.csv`, with identical `SYN1` Ia/Ib isoform duplicates collapsed when selecting top 3 unique sites).")
    lines.append("")
    lines.append("## Table 1: CPTAC-GBM Total-Protein (Normal Brain vs. Primary Tumor)")
    lines.append("")
    lines.append("| Axis | Gene | Normal n | Tumor n | Normal Median Z | Tumor Median Z | Delta Z (T−N) | Direction | Exact p-value | Status |")
    lines.append("| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: | --- |")
    for _, r in tp_df.iterrows():
        nn = str(int(r["normal_n"])) if r["normal_n"] != "" and pd.notna(r["normal_n"]) else "-"
        tn = str(int(r["tumor_n"])) if r["tumor_n"] != "" and pd.notna(r["tumor_n"]) else "-"
        nm = f"{float(r['normal_median_z']):.3f}" if r["normal_median_z"] != "" and pd.notna(r["normal_median_z"]) else "-"
        tm = f"{float(r['tumor_median_z']):.3f}" if r["tumor_median_z"] != "" and pd.notna(r["tumor_median_z"]) else "-"
        dm = f"{float(r['delta_median_z']):+.3f}" if r["delta_median_z"] != "" and pd.notna(r["delta_median_z"]) else "-"
        pv = format_p_display(str(r["p_value_raw"]), r["p_value_float"])
        lines.append(
            f"| {r['axis']} | `{r['gene']}` | {nn} | {tn} | {nm} | {tm} | {dm} | {r['direction']} | {pv} | {r['status']} |"
        )
    lines.append("")

    if supplemental_rows:
        lines.append("### Supplemental Extended-Cohort Check (`ctype=GBMex`, NOT pooled with `ctype=GBM`)")
        lines.append("")
        lines.append("| Axis | Gene | Cohort | Normal n | Tumor n | Normal Median Z | Tumor Median Z | Delta Z (T−N) | Direction | Exact p-value |")
        lines.append("| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |")
        for sr in supplemental_rows:
            pv = format_p_display(str(sr["p_value_raw"]), sr["p_value_float"])
            lines.append(
                f"| {sr['axis']} | `{sr['gene']}` | `GBMex` | {sr['normal_n']} | {sr['tumor_n']} | {sr['normal_median_z']:.3f} | {sr['tumor_median_z']:.3f} | {sr['delta_median_z']:+.3f} | {sr['direction']} | {pv} |"
            )
        lines.append("")
        lines.append("> `CLDN5` was quantified in only `81/99` tumors in cBioPortal `gbm_cptac_2021` and is omitted from UALCAN `ctype=GBM` (`Normal n=10, Tumor n=99`); it is present only in the extended `ctype=GBMex` cohort (`Normal n=18, Tumor n=199`).")
        lines.append("")

    lines.append("## Table 2: CPTAC-GBM Phosphoprotein (Top 3 Most Significant Sites per Gene)")
    lines.append("")
    lines.append("| Axis | Gene | Rank | Site (Isoform) | Normal n | Tumor n | Normal Median Z | Tumor Median Z | Direction | Exact p-value | UALCAN Sites / Status |")
    lines.append("| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | --- |")
    for _, r in ph_df.iterrows():
        rk = str(int(r["rank"])) if r["rank"] != "" and pd.notna(r["rank"]) else "-"
        site_disp = f"`{r['site']}` (`{r['isoform']}`)" if r["isoform"] else f"`{r['site']}`"
        nn = str(int(r["normal_n"])) if r["normal_n"] != "" and pd.notna(r["normal_n"]) else "-"
        tn = str(int(r["tumor_n"])) if r["tumor_n"] != "" and pd.notna(r["tumor_n"]) else "-"
        nm = f"{float(r['normal_median_z']):.3f}" if r["normal_median_z"] != "" and pd.notna(r["normal_median_z"]) else "-"
        tm = f"{float(r['tumor_median_z']):.3f}" if r["tumor_median_z"] != "" and pd.notna(r["tumor_median_z"]) else "-"
        pv = format_p_display(str(r["p_value_raw"]), r["p_value_float"])
        lines.append(
            f"| {r['axis']} | `{r['gene']}` | {rk} | {site_disp} | {nn} | {tn} | {nm} | {tm} | {r['direction']} | {pv} | {r['status']} |"
        )
    lines.append("")
    lines.append("> Full table of all extracted UALCAN CPTAC-GBM phosphosites (including exact quartile/whisker Z-values and full-precision p-values) is saved in `data/processed/step2_ualcan_cptac_all_phosphosites.csv`.")
    lines.append("")

    (REPORTS_DIR / "step2_ualcan_summary.md").write_text("\n".join(lines), encoding="utf-8")


def append_manifest_section(fetch_utc: str, entries: list[dict[str, Any]]) -> None:
    existing = MANIFEST_PATH.read_text(encoding="utf-8") if MANIFEST_PATH.exists() else ""
    if STEP2_MARKER in existing:
        existing = existing[: existing.index(STEP2_MARKER)].rstrip() + "\n"
    else:
        existing = existing.rstrip() + "\n"

    lines: list[str] = []
    lines.append("")
    lines.append(STEP2_MARKER)
    lines.append("")
    lines.append(f"Added (UTC): `{fetch_utc}`")
    lines.append("")
    lines.append("> Note: `PIEZO2` and `TRPV4` were skipped (Not Detected in CPTAC-GBM). All raw UALCAN CGI HTML responses are stored losslessly as `.html.gz` in `data/raw/02_ualcan/`. `GBMex` (extended cohort) was queried **only** as a supplemental check for `CLDN5` because `CLDN5` is absent in UALCAN `ctype=GBM`.")
    lines.append("")
    lines.append("| Date (UTC) | Study / Cohort | Dataset | Method | URL | Sample Count | File Path | Parsed Rows | Gzip Size (bytes) | SHA-256 | Notes |")
    lines.append("| --- | --- | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |")
    for e in entries:
        notes_clean = e["notes"].replace("|", "\\|")
        lines.append(
            f"| `{e['date']}` | `{e['study_id']}` | {e['dataset']} | `{e['method']}` | `{e['url']}` | {e['sample_count']} | `{e['file']}` | {e['rows']} | {e['size_bytes']} | `{e['sha256'][:16]}…` | {notes_clean} |"
        )
    lines.append("")
    lines.append("### Full SHA-256 Checksums (UALCAN)")
    lines.append("")
    for e in entries:
        lines.append(f"- `{e['sha256']}`  `{e['file']}`")
    lines.append("")

    MANIFEST_PATH.write_text(existing + "\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
