#!/usr/bin/env python3
"""Fetch STRING v12.5 high-confidence PPI network and functional
enrichment for the exact 18-gene NGVU panel via the official REST API.

Primary API: https://string-db.org/api/ (verified v12.5, species=9606, required_score=700)
Archival cross-check: https://version-11-5.string-db.org/api/ (specifically recovers
  AQP4 = 9606.ENSP00000372654, which is absent from STRING v12.0 and v12.5 symbol/ID
  indices — kept strictly separated from primary v12.5 files and clearly labeled).

Untouched outputs in data/raw/05_string/:
  - string_version.json
  - string_ids_18genes.tsv
  - string_interactions_700.tsv
  - string_ppi_enrichment.json
  - string_enrichment_all.tsv
  - string_network_700.svg
  - string_network_700.png
  - string_v11_5_ids_18genes.tsv (archival cross-check)
  - string_v11_5_interactions_700.tsv (archival cross-check incl. AQP4)
  - string_v11_5_ppi_enrichment.json (archival cross-check incl. AQP4)

Processed summaries:
  - data/processed/step5a_string_network_summary.csv
  - data/processed/step5a_string_cross_axis_bridges.csv
"""

from __future__ import annotations

import hashlib
import io
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd
import requests

REPO_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = REPO_ROOT / "data" / "raw" / "05_string"
PROC_DIR = REPO_ROOT / "data" / "processed"

API_BASE = "https://string-db.org/api"
API_V115 = "https://version-11-5.string-db.org/api"
SPECIES = 9606
REQUIRED_SCORE = 700
CALLER_ID = "NGVU_Neuro_Paper"

GENE_PANEL: list[tuple[str, str]] = [
    ("Axis1_Synaptic", "NLGN3"),
    ("Axis1_Synaptic", "DLG4"),
    ("Axis1_Synaptic", "GRIA2"),
    ("Axis1_Synaptic", "HOMER1"),
    ("Axis1_Synaptic", "SYN1"),
    ("Axis1_Synaptic", "GJA1"),
    ("Axis2_Glymphatic_BBB", "AQP4"),
    ("Axis2_Glymphatic_BBB", "SNTA1"),
    ("Axis2_Glymphatic_BBB", "DAG1"),
    ("Axis2_Glymphatic_BBB", "DMD"),
    ("Axis2_Glymphatic_BBB", "CLDN5"),
    ("Axis2_Glymphatic_BBB", "TJP1"),
    ("Axis3_Mechanobiology", "PIEZO1"),
    ("Axis3_Mechanobiology", "PIEZO2"),
    ("Axis3_Mechanobiology", "TRPV4"),
    ("Axis3_Mechanobiology", "YAP1"),
    ("Axis3_Mechanobiology", "WWTR1"),
    ("Axis3_Mechanobiology", "ITGB1"),
]
GENE_SYMBOLS = [g for _, g in GENE_PANEL]
GENE_TO_AXIS = {g: ax for ax, g in GENE_PANEL}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_edges(net_df: pd.DataFrame, id_to_query: dict[str, str], source_version: str) -> tuple[pd.DataFrame, dict[str, set[str]]]:
    adj: dict[str, set[str]] = {g: set() for g in GENE_SYMBOLS}
    seen_pairs: set[tuple[str, str]] = set()
    rows: list[dict[str, Any]] = []
    if not net_df.empty:
        for _, row in net_df.iterrows():
            ga = id_to_query.get(str(row["stringId_A"]), str(row["preferredName_A"]))
            gb = id_to_query.get(str(row["stringId_B"]), str(row["preferredName_B"]))
            if ga == gb or ga not in GENE_TO_AXIS or gb not in GENE_TO_AXIS:
                continue
            pair = tuple(sorted((ga, gb)))
            if pair in seen_pairs:
                continue
            seen_pairs.add(pair)
            adj[ga].add(gb)
            adj[gb].add(ga)
            axa, axb = GENE_TO_AXIS[ga], GENE_TO_AXIS[gb]
            is_cross = axa != axb
            rows.append(
                {
                    "string_version": source_version,
                    "gene_a": pair[0],
                    "axis_a": GENE_TO_AXIS[pair[0]],
                    "gene_b": pair[1],
                    "axis_b": GENE_TO_AXIS[pair[1]],
                    "is_cross_axis_bridge": is_cross,
                    "bridge_pair": f"{GENE_TO_AXIS[pair[0]]} <-> {GENE_TO_AXIS[pair[1]]}" if is_cross else f"Intra-{GENE_TO_AXIS[pair[0]]}",
                    "combined_score": float(row["score"]),
                    "escore_experimental": float(row.get("escore", 0.0)),
                    "dscore_database": float(row.get("dscore", 0.0)),
                    "tscore_textmining": float(row.get("tscore", 0.0)),
                    "ascore_coexpression": float(row.get("ascore", 0.0)),
                    "nscore": float(row.get("nscore", 0.0)),
                    "fscore": float(row.get("fscore", 0.0)),
                    "pscore": float(row.get("pscore", 0.0)),
                }
            )
    return pd.DataFrame(rows), adj


def main() -> None:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)

    fetch_date = datetime.now(timezone.utc).strftime("%Y-%m-%d")
    ids_param = "\r".join(GENE_SYMBOLS)
    session = requests.Session()
    provenance: list[dict[str, Any]] = []

    def log_file(dataset: str, method: str, url: str, path: Path, rows: int | str, notes: str) -> None:
        provenance.append(
            {
                "date": fetch_date,
                "dataset": dataset,
                "method": method,
                "url": url,
                "file": str(path.relative_to(REPO_ROOT)),
                "rows": rows,
                "size_bytes": int(path.stat().st_size),
                "sha256": sha256_file(path),
                "notes": notes,
            }
        )

    # 1. Version verification
    print("[1/7] Checking STRING API version ...")
    rv = session.get(f"{API_BASE}/json/version", timeout=30)
    rv.raise_for_status()
    ver_path = RAW_DIR / "string_version.json"
    ver_path.write_text(rv.text, encoding="utf-8")
    ver_info = rv.json()
    ver_str = str(ver_info[0].get("string_version", "unknown"))
    log_file("STRING version metadata", "GET", rv.url, ver_path, len(ver_info), f"version={ver_str}")
    print(f"  - STRING primary version: {ver_str}")

    # 2. Resolve 18 HGNC symbols in STRING v12.5
    print("[2/7] Mapping 18 HGNC symbols in STRING v12.5 ...")
    rid = session.post(
        f"{API_BASE}/tsv/get_string_ids",
        data={"identifiers": ids_param, "species": SPECIES, "limit": 1, "echo_query": 1, "caller_identity": CALLER_ID},
        timeout=60,
    )
    rid.raise_for_status()
    ids_path = RAW_DIR / "string_ids_18genes.tsv"
    ids_path.write_text(rid.text, encoding="utf-8")
    ids_df = pd.read_csv(io.StringIO(rid.text), sep="\t")
    resolved_genes = set(ids_df["queryItem"].astype(str).tolist())
    unmapped_v125 = [g for g in GENE_SYMBOLS if g not in resolved_genes]
    print(f"  - Resolved {len(ids_df)}/18 symbols; unmapped in v{ver_str}: {unmapped_v125}")
    log_file(
        f"STRING v{ver_str} ID mapping",
        "POST",
        rid.url,
        ids_path,
        len(ids_df),
        f"species=9606; {len(ids_df)}/18 resolved; unmapped={unmapped_v125}",
    )

    string_ids = ids_df["stringId"].tolist()
    id_to_query = dict(zip(ids_df["stringId"].astype(str), ids_df["queryItem"].astype(str)))
    string_ids_param = "\r".join(string_ids)

    # 3. High-confidence PPI network (v12.5, required_score=700)
    print("[3/7] Fetching STRING v12.5 PPI network (score >= 700) ...")
    rnet = session.post(
        f"{API_BASE}/tsv/network",
        data={"identifiers": string_ids_param, "species": SPECIES, "required_score": REQUIRED_SCORE, "caller_identity": CALLER_ID},
        timeout=60,
    )
    rnet.raise_for_status()
    net_path = RAW_DIR / "string_interactions_700.tsv"
    net_path.write_text(rnet.text, encoding="utf-8")
    net_df = pd.read_csv(io.StringIO(rnet.text), sep="\t") if rnet.text.strip() else pd.DataFrame()
    log_file(f"STRING v{ver_str} PPI interactions (score>=700)", "POST", rnet.url, net_path, len(net_df), f"species=9606; required_score={REQUIRED_SCORE}; {len(ids_df)} mapped nodes")
    print(f"  - Retrieved {len(net_df)} interaction edge(s)")

    # 4. PPI Enrichment (v12.5)
    print("[4/7] Fetching STRING v12.5 PPI enrichment stats ...")
    re_ppi = session.post(
        f"{API_BASE}/json/ppi_enrichment",
        data={"identifiers": string_ids_param, "species": SPECIES, "required_score": REQUIRED_SCORE, "caller_identity": CALLER_ID},
        timeout=60,
    )
    re_ppi.raise_for_status()
    ppi_json_path = RAW_DIR / "string_ppi_enrichment.json"
    ppi_json_path.write_text(re_ppi.text, encoding="utf-8")
    ppi_stats = re_ppi.json()
    log_file(f"STRING v{ver_str} PPI enrichment (score>=700)", "POST", re_ppi.url, ppi_json_path, len(ppi_stats), json.dumps(ppi_stats[0]) if ppi_stats else "")
    print(f"  - PPI enrichment (v{ver_str}): {ppi_stats}")

    # 5. Functional enrichment (v12.5)
    print("[5/7] Fetching STRING v12.5 functional enrichment (GO, KEGG, Reactome, all) ...")
    renr = session.post(
        f"{API_BASE}/tsv/enrichment",
        data={"identifiers": string_ids_param, "species": SPECIES, "caller_identity": CALLER_ID},
        timeout=120,
    )
    renr.raise_for_status()
    enr_path = RAW_DIR / "string_enrichment_all.tsv"
    enr_path.write_text(renr.text, encoding="utf-8")
    enr_df = pd.read_csv(io.StringIO(renr.text), sep="\t") if renr.text.strip() else pd.DataFrame()
    cat_counts = enr_df["category"].value_counts().to_dict() if (not enr_df.empty and "category" in enr_df.columns) else {}
    log_file(f"STRING v{ver_str} functional enrichment (all categories)", "POST", renr.url, enr_path, len(enr_df), f"categories={cat_counts}")
    print(f"  - Retrieved {len(enr_df)} enriched term(s); categories={cat_counts}")

    # 6. Network SVG and PNG (v12.5)
    print("[6/7] Downloading STRING v12.5 network SVG and PNG (score >= 700) ...")
    rsvg = session.post(
        f"{API_BASE}/svg/network",
        data={"identifiers": string_ids_param, "species": SPECIES, "required_score": REQUIRED_SCORE, "network_flavor": "confidence", "caller_identity": CALLER_ID},
        timeout=60,
    )
    rsvg.raise_for_status()
    svg_path = RAW_DIR / "string_network_700.svg"
    svg_path.write_bytes(rsvg.content)
    log_file(f"STRING v{ver_str} network SVG (score>=700)", "POST", rsvg.url, svg_path, "-", "network_flavor=confidence; 17 mapped nodes")

    rpng = session.post(
        f"{API_BASE}/highres_image/network",
        data={"identifiers": string_ids_param, "species": SPECIES, "required_score": REQUIRED_SCORE, "network_flavor": "confidence", "caller_identity": CALLER_ID},
        timeout=60,
    )
    rpng.raise_for_status()
    png_path = RAW_DIR / "string_network_700.png"
    png_path.write_bytes(rpng.content)
    log_file(f"STRING v{ver_str} network PNG (score>=700)", "POST", rpng.url, png_path, "-", "network_flavor=confidence; 17 mapped nodes")

    # 7. Archival STRING v11.5 cross-check strictly to recover unmapped AQP4
    print("[7/7] Running archival STRING v11.5 cross-check (recovers AQP4=9606.ENSP00000372654) ...")
    rid115 = session.post(
        f"{API_V115}/tsv/get_string_ids",
        data={"identifiers": ids_param, "species": SPECIES, "limit": 1, "echo_query": 1, "caller_identity": CALLER_ID},
        timeout=60,
    )
    rid115.raise_for_status()
    ids115_path = RAW_DIR / "string_v11_5_ids_18genes.tsv"
    ids115_path.write_text(rid115.text, encoding="utf-8")
    ids115_df = pd.read_csv(io.StringIO(rid115.text), sep="\t")
    id115_map = dict(zip(ids115_df["stringId"].astype(str), ids115_df["queryItem"].astype(str)))
    sids115_param = "\r".join(ids115_df["stringId"].tolist())
    log_file("STRING v11.5 archival ID mapping (18/18 incl. AQP4)", "POST", rid115.url, ids115_path, len(ids115_df), f"Archival check for unmapped {unmapped_v125}")

    rnet115 = session.post(
        f"{API_V115}/tsv/network",
        data={"identifiers": sids115_param, "species": SPECIES, "required_score": REQUIRED_SCORE, "caller_identity": CALLER_ID},
        timeout=60,
    )
    rnet115.raise_for_status()
    net115_path = RAW_DIR / "string_v11_5_interactions_700.tsv"
    net115_path.write_text(rnet115.text, encoding="utf-8")
    net115_df = pd.read_csv(io.StringIO(rnet115.text), sep="\t") if rnet115.text.strip() else pd.DataFrame()
    log_file("STRING v11.5 archival PPI (score>=700, 18/18 incl. AQP4)", "POST", rnet115.url, net115_path, len(net115_df), "Archival cross-check only; kept separate from v12.5")

    re_ppi115 = session.post(
        f"{API_V115}/json/ppi_enrichment",
        data={"identifiers": sids115_param, "species": SPECIES, "required_score": REQUIRED_SCORE, "caller_identity": CALLER_ID},
        timeout=60,
    )
    re_ppi115.raise_for_status()
    ppi115_path = RAW_DIR / "string_v11_5_ppi_enrichment.json"
    ppi115_path.write_text(re_ppi115.text, encoding="utf-8")
    ppi115_stats = re_ppi115.json()
    log_file("STRING v11.5 archival PPI enrichment (score>=700)", "POST", re_ppi115.url, ppi115_path, len(ppi115_stats), json.dumps(ppi115_stats[0]) if ppi115_stats else "")
    print(f"  - STRING v11.5: {len(ids115_df)}/18 mapped, {len(net115_df)} edges, ppi={ppi115_stats}")

    # Parse edges & cross-axis bridges
    edges_v125, adj_v125 = parse_edges(net_df, id_to_query, f"v{ver_str}")
    edges_v115, adj_v115 = parse_edges(net115_df, id115_map, "v11.5_archival")

    bridges_v125 = edges_v125[edges_v125["is_cross_axis_bridge"]].sort_values("combined_score", ascending=False) if not edges_v125.empty else pd.DataFrame()
    aqp4_edges_v115 = edges_v115[(edges_v115["gene_a"] == "AQP4") | (edges_v115["gene_b"] == "AQP4")] if not edges_v115.empty else pd.DataFrame()

    all_bridges = pd.concat(
        [bridges_v125, aqp4_edges_v115[aqp4_edges_v115["is_cross_axis_bridge"]]],
        ignore_index=True,
    ) if (not bridges_v125.empty or (not aqp4_edges_v115.empty and aqp4_edges_v115["is_cross_axis_bridge"].any())) else pd.DataFrame()
    bridges_out = PROC_DIR / "step5a_string_cross_axis_bridges.csv"
    all_bridges.to_csv(bridges_out, index=False)

    # Also save v12.5 full edges + v11.5 AQP4 recovery edges
    edges_out = PROC_DIR / "step5a_string_all_edges_700.csv"
    combined_edges = pd.concat([edges_v125, aqp4_edges_v115], ignore_index=True)
    combined_edges.to_csv(edges_out, index=False)

    node_rows = []
    for axis, gene in GENE_PANEL:
        mapped_v125 = gene in resolved_genes
        if mapped_v125:
            sid = str(ids_df.loc[ids_df["queryItem"] == gene, "stringId"].iloc[0])
            pref = str(ids_df.loc[ids_df["queryItem"] == gene, "preferredName"].iloc[0])
            partners = sorted(adj_v125[gene])
            within = [p for p in partners if GENE_TO_AXIS[p] == axis]
            cross = [p for p in partners if GENE_TO_AXIS[p] != axis]
            v125_status = "Mapped"
        else:
            sid = "Not mapped in v12.5"
            pref = "Not mapped in v12.5"
            partners, within, cross = [], [], []
            v125_status = "Unmapped in STRING v12.5 (see v11.5)"

        p115 = sorted(adj_v115[gene])
        node_rows.append(
            {
                "axis": axis,
                "gene": gene,
                "v12_5_status": v125_status,
                "string_id_v12_5": sid,
                "preferred_name_v12_5": pref,
                "degree_total_v12_5": len(partners) if mapped_v125 else "",
                "degree_within_axis_v12_5": len(within) if mapped_v125 else "",
                "degree_cross_axis_v12_5": len(cross) if mapped_v125 else "",
                "is_cross_axis_bridge_node_v12_5": (len(cross) > 0) if mapped_v125 else "",
                "within_axis_partners_v12_5": (";".join(within) if within else "None") if mapped_v125 else "NA",
                "cross_axis_partners_v12_5": (";".join(cross) if cross else "None") if mapped_v125 else "NA",
                "all_partners_v12_5": (";".join(partners) if partners else "None") if mapped_v125 else "NA",
                "v11_5_archival_degree": len(p115),
                "v11_5_archival_partners": ";".join(p115) if p115 else "None",
            }
        )
    summary_df = pd.DataFrame(node_rows)
    sum_out = PROC_DIR / "step5a_string_network_summary.csv"
    summary_df.to_csv(sum_out, index=False)

    meta_out = RAW_DIR / "step5a_string_provenance.json"
    meta_out.write_text(
        json.dumps(
            {
                "fetch_date": fetch_date,
                "primary_version": ver_str,
                "unmapped_in_v12_5": unmapped_v125,
                "provenance": provenance,
                "ppi_stats_v12_5": ppi_stats,
                "ppi_stats_v11_5": ppi115_stats,
                "n_unique_edges_v12_5": len(edges_v125),
                "n_cross_axis_bridges_v12_5": len(bridges_v125),
                "aqp4_edges_v11_5": aqp4_edges_v115.to_dict(orient="records"),
            },
            indent=2,
        ),
        encoding="utf-8",
    )

    print(f"Done. v{ver_str} unique edges={len(edges_v125)}, cross-axis bridges={len(bridges_v125)}, AQP4 v11.5 recovery edges={len(aqp4_edges_v115)}")
    if not bridges_v125.empty:
        print("\nCross-axis bridges (STRING v12.5, score>=700):")
        print(bridges_v125[["gene_a", "axis_a", "gene_b", "axis_b", "combined_score"]].to_string(index=False))
    if not aqp4_edges_v115.empty:
        print("\nArchival AQP4 edges (STRING v11.5, score>=700):")
        print(aqp4_edges_v115[["gene_a", "axis_a", "gene_b", "axis_b", "combined_score", "is_cross_axis_bridge"]].to_string(index=False))


if __name__ == "__main__":
    main()
