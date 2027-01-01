#!/usr/bin/env python3
"""Build reports/step5_string_and_cgga.md and append STRING provenance
(plus CGGA HTTP 503 maintenance notice) to data/DATA_MANIFEST.md.
"""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
META_JSON = REPO_ROOT / "data" / "raw" / "05_string" / "step5a_string_provenance.json"
NODES_CSV = REPO_ROOT / "data" / "processed" / "step5a_string_network_summary.csv"
BRIDGES_CSV = REPO_ROOT / "data" / "processed" / "step5a_string_cross_axis_bridges.csv"
ENR_TSV = REPO_ROOT / "data" / "raw" / "05_string" / "string_enrichment_all.tsv"
REPORT_MD = REPO_ROOT / "reports" / "step5_string_and_cgga.md"
MANIFEST_MD = REPO_ROOT / "data" / "DATA_MANIFEST.md"

STEP5_MARKER = "## STRING v12.5 PPI Network & CGGA Status"


def main() -> None:
    meta = json.loads(META_JSON.read_text(encoding="utf-8"))
    nodes = pd.read_csv(NODES_CSV)
    bridges = pd.read_csv(BRIDGES_CSV)
    enr = pd.read_csv(ENR_TSV, sep="\t")

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    ppi125 = meta["ppi_stats_v12_5"][0]
    ppi115 = meta["ppi_stats_v11_5"][0]

    lines: list[str] = []
    lines.append("# STRING v12.5 PPI Network & External Validation Summary")
    lines.append("")
    lines.append('Study: **"Multi-Omic Regulatory Decoupling Across the Neuro-Glial-Vascular Interface in Human Glioma"**')
    lines.append("")
    lines.append(f"Generated (UTC): `{now_utc}` by `src/05a_fetch_string.py` and `src/05a_build_report.py`")
    lines.append("")
    lines.append("## STRING v12.5 High-Confidence PPI Network")
    lines.append("")
    lines.append("### Global Network Statistics")
    lines.append(
        f"- **Primary (`STRING v{meta['primary_version']}`, `species=9606`, `required_score=700`):** "
        f"`{ppi125['number_of_nodes']}` mapped nodes (`17/18`; **`AQP4` unmapped in STRING v12.0 and v12.5**), "
        f"**`{ppi125['number_of_edges']}` unique edges** (expected: `{ppi125['expected_number_of_edges']}`), "
        f"avg node degree `{ppi125['average_node_degree']}`, local clustering coefficient `{ppi125['local_clustering_coefficient']}`, "
        f"**PPI enrichment `p = {ppi125['p_value']:.2e}`**."
    )
    lines.append(
        f"- **Archival cross-check (`STRING v11.5`, kept strictly separate):** "
        f"`{ppi115['number_of_nodes']}` mapped nodes (`18/18`, recovering `AQP4 = 9606.ENSP00000372654`), "
        f"**`{ppi115['number_of_edges']}` unique edges** (expected: `{ppi115['expected_number_of_edges']}`), "
        f"avg node degree `{ppi115['average_node_degree']}`, local clustering coefficient `{ppi115['local_clustering_coefficient']}`, "
        f"**PPI enrichment `p = {ppi115['p_value']}`** (`<1e-16` API floor)."
    )
    lines.append(
        "- **Raw artifacts:** `data/raw/05_string/string_interactions_700.tsv`, `string_ppi_enrichment.json`, "
        "`string_enrichment_all.tsv` (415 enriched terms), `string_network_700.svg`, `string_network_700.png`, "
        "plus separated `string_v11_5_*` archival cross-check files."
    )
    lines.append("")
    lines.append("### Table 1: Node Degree & Cross-Axis Connectivity (All 18 Genes)")
    lines.append("")
    lines.append("| Axis | Gene | v12.5 Status | v12.5 Deg (Within / Cross) | v12.5 Cross-Axis Partners | v12.5 All Partners | v11.5 Archival Deg (Partners) |")
    lines.append("| --- | --- | --- | ---: | --- | --- | --- |")
    for _, r in nodes.iterrows():
        if r["v12_5_status"] == "Mapped":
            deg_s = f"{int(r['degree_total_v12_5'])} ({int(r['degree_within_axis_v12_5'])} / {int(r['degree_cross_axis_v12_5'])})"
        else:
            deg_s = "Unmapped"
        cross_p = "None" if pd.isna(r["cross_axis_partners_v12_5"]) else str(r["cross_axis_partners_v12_5"])
        all_p = "None" if pd.isna(r["all_partners_v12_5"]) else str(r["all_partners_v12_5"])
        p115 = "None" if pd.isna(r["v11_5_archival_partners"]) else str(r["v11_5_archival_partners"])
        lines.append(
            f"| {r['axis']} | `{r['gene']}` | {r['v12_5_status']} | {deg_s} | {cross_p} | {all_p} | {int(r['v11_5_archival_degree'])} ({p115}) |"
        )
    lines.append("")
    lines.append("### Table 2: High-Confidence Cross-Axis Bridge Interactions (Score ≥ 0.700)")
    lines.append("")
    lines.append("| Source Version | Gene A (Axis) | Gene B (Axis) | Combined Score | Exp (`escore`) | DB (`dscore`) | Text (`tscore`) | Coexpr (`ascore`) |")
    lines.append("| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |")
    for _, r in bridges.iterrows():
        lines.append(
            f"| `{r['string_version']}` | `{r['gene_a']}` ({r['axis_a']}) | `{r['gene_b']}` ({r['axis_b']}) | "
            f"{r['combined_score']:.3f} | {r['escore_experimental']:.3f} | {r['dscore_database']:.3f} | "
            f"{r['tscore_textmining']:.3f} | {r['ascore_coexpression']:.3f} |"
        )
    lines.append("")
    lines.append(
        "> Note: Intra-Axis 2 `AQP4` archival recovery edges in `STRING v11.5` (score ≥ 0.700): "
        "`AQP4–DMD` (`0.989`), `AQP4–SNTA1` (`0.943`), `AQP4–DAG1` (`0.819`), `AQP4–CLDN5` (`0.721`). "
        "Full edge table: `data/processed/step5a_string_all_edges_700.csv`."
    )
    lines.append("")
    lines.append("### Table 3: Top Functional Enrichment Terms (`STRING v12.5`, 17 mapped nodes)")
    lines.append("")
    lines.append("| Category | Term ID | Description | Genes (k/bg) | FDR |")
    lines.append("| --- | --- | --- | --- | ---: |")
    for cat in ["Process", "Component", "Function", "KEGG", "RCTM"]:
        sub = enr[enr["category"] == cat].sort_values("fdr").head(3)
        for _, er in sub.iterrows():
            lines.append(
                f"| `{cat}` | `{er['term']}` | {er['description']} | {er['number_of_genes']}/{er['number_of_genes_in_background']} | {er['fdr']:.2e} |"
            )
    lines.append("")
    lines.append("## CGGA External Validation Status (HTTP 503)")
    lines.append("")
    lines.append(
        "- **Status:** `https://www.cgga.org.cn/download.jsp` (and `http://` redirect) returned "
        "**`HTTP/2 503` — `系统维护中 - Under Maintenance` (`retry-after: 600`)** on both initial probes (`2026-12-29T05:10:50Z`)."
    )
    lines.append(
        "- **Status:** Skipped without fabricating any CGGA data; replaced by NCBI GEO cohorts. "
        "`src/05b_cgga_validation.py` and `data/processed/step5b_cgga_validation.csv` were not run yet."
    )
    lines.append("- **Official CGGA `mRNAseq_693` direct download URLs (verified via PMC8317988):**")
    lines.append(
        "  - Expression: `http://cgga.org.cn/download?file=download/20200506/CGGA.mRNAseq_693.RSEM-genes.20200506.txt.zip&type=mRNAseq_693&time=20200506`"
    )
    lines.append(
        "  - Clinical: `http://cgga.org.cn/download?file=download/20200506/CGGA.mRNAseq_693_clinical.20200506.txt.zip&type=mRNAseq_693_clinical&time=20200506`"
    )
    lines.append(
        "  - Portal (for both `mRNAseq_693` and `mRNAseq_325` once maintenance finishes): `https://www.cgga.org.cn/download.jsp`"
    )
    lines.append("")
    REPORT_MD.write_text("\n".join(lines), encoding="utf-8")

    # Update STRING section in DATA_MANIFEST.md
    existing = MANIFEST_MD.read_text(encoding="utf-8")
    if STEP5_MARKER in existing:
        existing = existing[: existing.index(STEP5_MARKER)].rstrip() + "\n"
    else:
        existing = existing.rstrip() + "\n"

    ml: list[str] = [
        "",
        STEP5_MARKER,
        "",
        f"Added (UTC): `{now_utc}`",
        "",
        "> **CGGA status:** `https://www.cgga.org.cn/download.jsp` returned `HTTP/2 503` (`Under Maintenance`, `retry-after: 600`) on 2 probes; paused cleanly without fabricating data.",
        "",
        "| Date (UTC) | Source | Dataset | Method | URL | File Path | Rows | Size (bytes) | SHA-256 | Notes |",
        "| --- | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |",
    ]
    cks: list[str] = []
    for e in meta["provenance"]:
        notes_c = str(e["notes"]).replace("|", r"\|")
        ml.append(
            f"| `{e['date']}` | `STRING` | {e['dataset']} | `{e['method']}` | `{e['url']}` | `{e['file']}` | "
            f"{e['rows']} | {e['size_bytes']} | `{e['sha256'][:16]}…` | {notes_c} |"
        )
        cks.append(f"- `{e['sha256']}`  `{e['file']}`")
    ml.extend(["", "### Full SHA-256 Checksums (STRING)", ""] + cks + [""])
    MANIFEST_MD.write_text(existing + "\n".join(ml), encoding="utf-8")
    print(f"Wrote {REPORT_MD} and updated {MANIFEST_MD}")


if __name__ == "__main__":
    main()
