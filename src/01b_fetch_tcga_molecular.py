#!/usr/bin/env python3
"""Fetch raw mRNA expression and mutations for the 18-gene NGVU panel
from lgg_tcga_pan_can_atlas_2018 and gbm_tcga_pan_can_atlas_2018 via the public
cBioPortal REST API, save untouched tables into data/raw/01_cbioportal/, and
append provenance entries to data/DATA_MANIFEST.md.

Also saves sample-list metadata (exact sample IDs for sequenced/CNA/mRNA lists)
for CPTAC-GBM, TCGA-LGG, and TCGA-GBM so all downstream denominators are exact
and auditable.
"""

from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

BASE_URL = "https://www.cbioportal.org/api"
REPO_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = REPO_ROOT / "data" / "raw" / "01_cbioportal"
MANIFEST_PATH = REPO_ROOT / "data" / "DATA_MANIFEST.md"
PANEL_IDS_PATH = RAW_DIR / "gene_panel_cbioportal_ids.tsv"

STEP1B_MARKER = "## TCGA PanCancer Atlas Molecular Fetch (cBioPortal REST API)"


def build_session() -> requests.Session:
    session = requests.Session()
    retry = Retry(
        total=5,
        backoff_factor=1.0,
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=["GET", "POST"],
    )
    adapter = HTTPAdapter(max_retries=retry)
    session.mount("https://", adapter)
    session.headers.update(
        {
            "Accept": "application/json",
            "Content-Type": "application/json",
            "User-Agent": "NGVU-Neuro-Paper/1.0 (reproducible research fetch script)",
        }
    )
    return session


def api_get(session: requests.Session, path: str, params: dict[str, Any] | None = None) -> tuple[str, Any]:
    resp = session.get(f"{BASE_URL}{path}", params=params, timeout=120)
    resp.raise_for_status()
    return resp.url, resp.json()


def api_post(
    session: requests.Session,
    path: str,
    body: dict[str, Any] | list[Any],
    params: dict[str, Any] | None = None,
) -> tuple[str, Any]:
    resp = session.post(f"{BASE_URL}{path}", params=params, json=body, timeout=180)
    resp.raise_for_status()
    return resp.url, resp.json()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def save_tsv(df: pd.DataFrame, path: Path) -> dict[str, Any]:
    df.to_csv(path, sep="\t", index=False, na_rep="")
    return {
        "file": str(path.relative_to(REPO_ROOT)),
        "rows": int(len(df)),
        "size_bytes": int(path.stat().st_size),
        "sha256": sha256_file(path),
    }


def save_json(obj: Any, path: Path) -> dict[str, Any]:
    with path.open("w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=2)
    return {
        "file": str(path.relative_to(REPO_ROOT)),
        "rows": len(obj) if isinstance(obj, list) else len(obj.keys()),
        "size_bytes": int(path.stat().st_size),
        "sha256": sha256_file(path),
    }


def main() -> None:
    if not PANEL_IDS_PATH.exists():
        raise FileNotFoundError(f"Missing {PANEL_IDS_PATH}; run src/01_fetch_cbioportal.py first.")
    panel_df = pd.read_csv(PANEL_IDS_PATH, sep="\t")
    entrez_ids = panel_df["entrezGeneId"].astype(int).tolist()
    entrez_to_symbol = dict(zip(panel_df["entrezGeneId"].astype(int), panel_df["hugoGeneSymbol"]))

    session = build_session()
    fetch_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    fetch_date = datetime.now(timezone.utc).strftime("%Y-%m-%d")

    entries: list[dict[str, Any]] = []

    def log_entry(
        study_id: str,
        dataset: str,
        method: str,
        url: str,
        sample_count: str,
        info: dict[str, Any],
        notes: str,
    ) -> None:
        entries.append(
            {
                "date": fetch_date,
                "study_id": study_id,
                "dataset": dataset,
                "method": method,
                "url": url,
                "sample_count": sample_count,
                "file": info["file"],
                "rows": info["rows"],
                "size_bytes": info["size_bytes"],
                "sha256": info["sha256"],
                "notes": notes,
            }
        )

    # Save exact sample list counts and IDs for audited denominators across all 3 studies
    print("[1/3] Fetching sample-list IDs for denominator auditing ...")
    sample_list_targets = {
        "gbm_cptac_2021": [
            "gbm_cptac_2021_all",
            "gbm_cptac_2021_sequenced",
            "gbm_cptac_2021_cna",
            "gbm_cptac_2021_cnaseq",
            "gbm_cptac_2021_rna_seq_mrna",
            "gbm_cptac_2021_protein_quantification",
            "gbm_cptac_2021_phosphoprotein_quantification",
        ],
        "lgg_tcga_pan_can_atlas_2018": [
            "lgg_tcga_pan_can_atlas_2018_all",
            "lgg_tcga_pan_can_atlas_2018_sequenced",
            "lgg_tcga_pan_can_atlas_2018_cna",
            "lgg_tcga_pan_can_atlas_2018_cnaseq",
            "lgg_tcga_pan_can_atlas_2018_rna_seq_v2_mrna",
        ],
        "gbm_tcga_pan_can_atlas_2018": [
            "gbm_tcga_pan_can_atlas_2018_all",
            "gbm_tcga_pan_can_atlas_2018_sequenced",
            "gbm_tcga_pan_can_atlas_2018_cna",
            "gbm_tcga_pan_can_atlas_2018_cnaseq",
            "gbm_tcga_pan_can_atlas_2018_rna_seq_v2_mrna",
        ],
    }
    sl_payload: dict[str, dict[str, Any]] = {}
    sl_counts: dict[str, int] = {}
    for study_id, sl_ids in sample_list_targets.items():
        sl_payload[study_id] = {}
        for sl_id in sl_ids:
            _, sids = api_get(session, f"/sample-lists/{sl_id}/sample-ids")
            sl_payload[study_id][sl_id] = {"count": len(sids), "sampleIds": sids}
            sl_counts[sl_id] = len(sids)
    sl_info = save_json(sl_payload, RAW_DIR / "cbioportal_sample_lists_audit.json")
    log_entry(
        study_id="global",
        dataset="Sample-list IDs for exact denominators (CPTAC-GBM, TCGA-LGG, TCGA-GBM)",
        method="GET",
        url=f"{BASE_URL}/sample-lists/{{sampleListId}}/sample-ids",
        sample_count=f"CPTAC seq={sl_counts['gbm_cptac_2021_sequenced']}; LGG seq={sl_counts['lgg_tcga_pan_can_atlas_2018_sequenced']}; GBM seq={sl_counts['gbm_tcga_pan_can_atlas_2018_sequenced']}",
        info=sl_info,
        notes="17 sample lists across 3 studies saved verbatim for reproducible denominators",
    )

    # Fetch mRNA expression and mutations for LGG and GBM TCGA PanCancer Atlas
    tcga_studies = ["lgg_tcga_pan_can_atlas_2018", "gbm_tcga_pan_can_atlas_2018"]
    for idx, study_id in enumerate(tcga_studies, start=2):
        print(f"[{idx}/3] Fetching mRNA expression & mutations for {study_id} ...")

        # Molecular profiles metadata
        mp_url, mp_list = api_get(session, f"/studies/{study_id}/molecular-profiles")
        mp_info = save_json(mp_list, RAW_DIR / f"{study_id}_molecular_profiles.json")
        log_entry(
            study_id=study_id,
            dataset="Molecular profiles metadata",
            method="GET",
            url=mp_url,
            sample_count=f"{sl_counts[f'{study_id}_all']} all",
            info=mp_info,
            notes=f"{len(mp_list)} profiles in study",
        )

        # mRNA RSEM (batch normalized, CONTINUOUS)
        mrna_sl = f"{study_id}_rna_seq_v2_mrna"
        for profile_id, suffix, label in [
            (
                f"{study_id}_rna_seq_v2_mrna",
                "mrna_rsem_18genes.tsv",
                f"mRNA expression RSEM batch-normalized ({study_id}_rna_seq_v2_mrna)",
            ),
            (
                f"{study_id}_rna_seq_v2_mrna_median_all_sample_Zscores",
                "mrna_zscores_all_18genes.tsv",
                f"mRNA expression z-scores all samples ({study_id}_rna_seq_v2_mrna_median_all_sample_Zscores)",
            ),
        ]:
            url, records = api_post(
                session,
                f"/molecular-profiles/{profile_id}/molecular-data/fetch",
                body={"entrezGeneIds": entrez_ids, "sampleListId": mrna_sl},
                params={"projection": "DETAILED"},
            )
            rows = []
            for rec in records:
                row = dict(rec)
                gene_obj = row.pop("gene", None)
                row["hugoGeneSymbol"] = (
                    gene_obj.get("hugoGeneSymbol", "")
                    if isinstance(gene_obj, dict)
                    else entrez_to_symbol.get(int(row.get("entrezGeneId", -1)), "")
                )
                rows.append(row)
            df = pd.DataFrame(rows)
            if not df.empty:
                front = [c for c in ["hugoGeneSymbol", "entrezGeneId", "patientId", "sampleId", "value", "molecularProfileId", "studyId"] if c in df.columns]
                df = df[front + [c for c in df.columns if c not in front]]
            info = save_tsv(df, RAW_DIR / f"{study_id}_{suffix}")
            n_genes = int(df.dropna(subset=["value"])["hugoGeneSymbol"].nunique()) if not df.empty else 0
            n_samp = int(df["sampleId"].nunique()) if not df.empty else 0
            log_entry(
                study_id=study_id,
                dataset=label,
                method="POST",
                url=url,
                sample_count=f"{sl_counts[mrna_sl]} in list ({n_samp} with records)",
                info=info,
                notes=f"sampleListId={mrna_sl}; 18 entrezGeneIds; {n_genes}/18 genes with non-null values; missing left empty/NaN",
            )
            print(f"  - {suffix}: {len(df)} rows, {n_genes}/18 genes, {n_samp}/{sl_counts[mrna_sl]} samples")

        # Mutations (MAF)
        mut_sl = f"{study_id}_sequenced"
        mut_url, mut_records = api_post(
            session,
            f"/molecular-profiles/{study_id}_mutations/mutations/fetch",
            body={"entrezGeneIds": entrez_ids, "sampleListId": mut_sl},
            params={"projection": "DETAILED"},
        )
        flat_muts = []
        for rec in mut_records:
            row = dict(rec)
            gene_obj = row.pop("gene", None)
            if isinstance(gene_obj, dict):
                row["hugoGeneSymbol"] = gene_obj.get("hugoGeneSymbol", "")
                row["geneType"] = gene_obj.get("type", "")
            else:
                row["hugoGeneSymbol"] = entrez_to_symbol.get(int(row.get("entrezGeneId", -1)), "")
            flat_muts.append(row)
        mut_cols_front = ["hugoGeneSymbol", "entrezGeneId", "patientId", "sampleId", "proteinChange", "mutationType"]
        if flat_muts:
            mut_df = pd.DataFrame(flat_muts)
            front = [c for c in mut_cols_front if c in mut_df.columns]
            mut_df = mut_df[front + [c for c in mut_df.columns if c not in front]]
        else:
            mut_df = pd.DataFrame(columns=mut_cols_front)
        mut_info = save_tsv(mut_df, RAW_DIR / f"{study_id}_mutations_18genes.tsv")
        n_mut_samp = int(mut_df["sampleId"].nunique()) if not mut_df.empty else 0
        n_mut_genes = int(mut_df["hugoGeneSymbol"].nunique()) if not mut_df.empty else 0
        log_entry(
            study_id=study_id,
            dataset=f"Mutations ({study_id}_mutations)",
            method="POST",
            url=mut_url,
            sample_count=f"{sl_counts[mut_sl]} sequenced samples ({n_mut_samp} mutated)",
            info=mut_info,
            notes=f"sampleListId={mut_sl}; 18 entrezGeneIds; {len(mut_df)} mutation records across {n_mut_genes} genes",
        )
        print(f"  - mutations: {len(mut_df)} records across {n_mut_genes} genes ({n_mut_samp}/{sl_counts[mut_sl]} mutated samples)")

    # Append/update TCGA molecular section in data/DATA_MANIFEST.md
    append_manifest_section(fetch_utc, entries)
    print(f"Done. Updated {MANIFEST_PATH} with {len(entries)} TCGA molecular entries.")


def append_manifest_section(fetch_utc: str, entries: list[dict[str, Any]]) -> None:
    existing = MANIFEST_PATH.read_text(encoding="utf-8") if MANIFEST_PATH.exists() else ""
    if STEP1B_MARKER in existing:
        existing = existing[: existing.index(STEP1B_MARKER)].rstrip() + "\n"
    else:
        existing = existing.rstrip() + "\n"

    lines: list[str] = []
    lines.append("")
    lines.append(STEP1B_MARKER)
    lines.append("")
    lines.append(f"Added (UTC): `{fetch_utc}`")
    lines.append("")
    lines.append("> Note: Fetched mRNA expression (RSEM batch-normalized + all-sample z-scores) and somatic mutations (MAF) for the exact 18-gene panel from `lgg_tcga_pan_can_atlas_2018` and `gbm_tcga_pan_can_atlas_2018`, plus exact sample-list IDs across all 3 studies. TCGA discrete CNA was **not** retrieved.")
    lines.append("")
    lines.append("| Date (UTC) | Study ID | Dataset | Method | API URL | Sample Count | File Path | Rows | Size (bytes) | SHA-256 | Notes |")
    lines.append("| --- | --- | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |")
    for e in entries:
        notes_clean = e["notes"].replace("|", "\\|")
        lines.append(
            f"| `{e['date']}` | `{e['study_id']}` | {e['dataset']} | `{e['method']}` | `{e['url']}` | {e['sample_count']} | `{e['file']}` | {e['rows']} | {e['size_bytes']} | `{e['sha256'][:16]}…` | {notes_clean} |"
        )
    lines.append("")
    lines.append("### Full SHA-256 Checksums (TCGA Molecular)")
    lines.append("")
    for e in entries:
        lines.append(f"- `{e['sha256']}`  `{e['file']}`")
    lines.append("")

    MANIFEST_PATH.write_text(existing + "\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
