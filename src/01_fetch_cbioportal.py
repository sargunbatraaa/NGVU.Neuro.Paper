#!/usr/bin/env python3
"""Fetch raw multi-omic and clinical data from the public cBioPortal REST API.

Study: "Multi-Omic Regulatory Decoupling Across the Neuro-Glial-Vascular Interface in Human Glioma"

Downloads untouched raw tables into data/raw/01_cbioportal/ for the exact 18-gene panel:
  - Axis 1 (Synaptic Hijacking):        NLGN3, DLG4, GRIA2, HOMER1, SYN1, GJA1
  - Axis 2 (Glymphatic & BBB Polarity): AQP4, SNTA1, DAG1, DMD, CLDN5, TJP1
  - Axis 3 (Mechanobiology):            PIEZO1, PIEZO2, TRPV4, YAP1, WWTR1, ITGB1

Studies fetched:
  - gbm_cptac_2021: clinical (patient + sample), mutations, discrete CNA,
    mRNA expression (FPKM-UQ + z-scores), mass-spec total protein abundance
    (log2 ratio + z-scores), and phosphoprotein abundance (generic assay).
  - lgg_tcga_pan_can_atlas_2018: clinical (patient + sample).
  - gbm_tcga_pan_can_atlas_2018: clinical (patient + sample).

Scientific integrity rules enforced:
  - No fabrication, estimation, or imputation.
  - Missing mass-spec / phosphoproteome values are NEVER replaced with 0;
    missing numeric entries remain empty/NaN in raw tables, and genes absent
    from a profile (or with 0 quantified samples) are explicitly labeled
    "Not Detected" in data/DATA_MANIFEST.md.
  - Every API URL, HTTP method, request payload, study ID, sample count,
    file size, SHA-256 hash, and UTC date is logged in data/DATA_MANIFEST.md.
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

GENE_PANEL: list[tuple[str, str]] = [
    # Axis 1: Synaptic Hijacking
    ("Axis 1 (Synaptic Hijacking)", "NLGN3"),
    ("Axis 1 (Synaptic Hijacking)", "DLG4"),
    ("Axis 1 (Synaptic Hijacking)", "GRIA2"),
    ("Axis 1 (Synaptic Hijacking)", "HOMER1"),
    ("Axis 1 (Synaptic Hijacking)", "SYN1"),
    ("Axis 1 (Synaptic Hijacking)", "GJA1"),
    # Axis 2: Glymphatic & BBB Polarity
    ("Axis 2 (Glymphatic & BBB Polarity)", "AQP4"),
    ("Axis 2 (Glymphatic & BBB Polarity)", "SNTA1"),
    ("Axis 2 (Glymphatic & BBB Polarity)", "DAG1"),
    ("Axis 2 (Glymphatic & BBB Polarity)", "DMD"),
    ("Axis 2 (Glymphatic & BBB Polarity)", "CLDN5"),
    ("Axis 2 (Glymphatic & BBB Polarity)", "TJP1"),
    # Axis 3: Mechanobiology
    ("Axis 3 (Mechanobiology)", "PIEZO1"),
    ("Axis 3 (Mechanobiology)", "PIEZO2"),
    ("Axis 3 (Mechanobiology)", "TRPV4"),
    ("Axis 3 (Mechanobiology)", "YAP1"),
    ("Axis 3 (Mechanobiology)", "WWTR1"),
    ("Axis 3 (Mechanobiology)", "ITGB1"),
]
GENE_SYMBOLS = [symbol for _, symbol in GENE_PANEL]
GENE_TO_AXIS = {symbol: axis for axis, symbol in GENE_PANEL}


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
    url = f"{BASE_URL}{path}"
    resp = session.get(url, params=params, timeout=120)
    resp.raise_for_status()
    return resp.url, resp.json()


def api_post(
    session: requests.Session,
    path: str,
    body: dict[str, Any] | list[Any],
    params: dict[str, Any] | None = None,
) -> tuple[str, Any]:
    url = f"{BASE_URL}{path}"
    resp = session.post(url, params=params, json=body, timeout=180)
    resp.raise_for_status()
    return resp.url, resp.json()


def api_get_all_pages(
    session: requests.Session,
    path: str,
    params: dict[str, Any] | None = None,
    page_size: int = 100000,
) -> tuple[str, list[Any]]:
    all_rows: list[Any] = []
    page_number = 0
    first_url = ""
    while True:
        p = dict(params or {})
        p["pageSize"] = page_size
        p["pageNumber"] = page_number
        url, data = api_get(session, path, params=p)
        if page_number == 0:
            first_url = url
        if not data:
            break
        all_rows.extend(data)
        if len(data) < page_size:
            break
        page_number += 1
    return first_url, all_rows


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def save_tsv(df: pd.DataFrame, path: Path) -> dict[str, Any]:
    # Preserve NaN as empty string — NEVER replace missing biological values with 0.
    df.to_csv(path, sep="\t", index=False, na_rep="")
    return {
        "file": str(path.relative_to(REPO_ROOT)),
        "rows": int(len(df)),
        "cols": int(len(df.columns)),
        "size_bytes": int(path.stat().st_size),
        "sha256": sha256_file(path),
    }


def save_json(obj: Any, path: Path) -> dict[str, Any]:
    with path.open("w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=2)
    return {
        "file": str(path.relative_to(REPO_ROOT)),
        "rows": len(obj) if isinstance(obj, list) else 1,
        "cols": "-",
        "size_bytes": int(path.stat().st_size),
        "sha256": sha256_file(path),
    }


def pivot_clinical_long(records: list[dict[str, Any]], entity_type: str) -> pd.DataFrame:
    if not records:
        return pd.DataFrame()
    df_long = pd.DataFrame(records)
    if entity_type == "PATIENT":
        index_cols = ["studyId", "patientId"]
    else:
        index_cols = ["studyId", "patientId", "sampleId"]
    df_wide = (
        df_long.pivot_table(
            index=index_cols,
            columns="clinicalAttributeId",
            values="value",
            aggfunc=lambda s: "|".join(dict.fromkeys(str(v) for v in s if pd.notna(v))),
        )
        .reset_index()
    )
    df_wide.columns.name = None
    return df_wide


def main() -> None:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    fetch_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    fetch_date = datetime.now(timezone.utc).strftime("%Y-%m-%d")

    session = build_session()
    manifest_entries: list[dict[str, Any]] = []
    study_summaries: list[dict[str, Any]] = []

    def log_entry(
        study_id: str,
        dataset: str,
        method: str,
        url: str,
        sample_count: int | str,
        file_info: dict[str, Any],
        notes: str = "",
    ) -> None:
        manifest_entries.append(
            {
                "date": fetch_date,
                "study_id": study_id,
                "dataset": dataset,
                "method": method,
                "url": url,
                "sample_count": sample_count,
                "file": file_info["file"],
                "rows": file_info["rows"],
                "size_bytes": file_info["size_bytes"],
                "sha256": file_info["sha256"],
                "notes": notes,
            }
        )

    # 1. Resolve exact HGNC symbols to Entrez Gene IDs via cBioPortal
    print("[1/6] Resolving 18-gene panel HGNC symbols via cBioPortal /genes/fetch ...")
    genes_url, genes_raw = api_post(
        session,
        "/genes/fetch",
        GENE_SYMBOLS,
        params={"geneIdType": "HUGO_GENE_SYMBOL"},
    )
    gene_rows = []
    for g in genes_raw:
        symbol = g["hugoGeneSymbol"]
        gene_rows.append(
            {
                "axis": GENE_TO_AXIS.get(symbol, ""),
                "hugoGeneSymbol": symbol,
                "entrezGeneId": int(g["entrezGeneId"]),
                "type": g.get("type", ""),
            }
        )
    genes_df = pd.DataFrame(gene_rows)
    # Order rows to match the exact 18-gene panel order
    order_map = {sym: idx for idx, sym in enumerate(GENE_SYMBOLS)}
    genes_df["_order"] = genes_df["hugoGeneSymbol"].map(order_map)
    genes_df = genes_df.sort_values("_order").drop(columns=["_order"]).reset_index(drop=True)

    missing_symbols = [s for s in GENE_SYMBOLS if s not in set(genes_df["hugoGeneSymbol"])]
    if missing_symbols:
        raise RuntimeError(f"Unresolved HGNC gene symbols in cBioPortal: {missing_symbols}")

    entrez_ids = genes_df["entrezGeneId"].tolist()
    entrez_to_symbol = dict(zip(genes_df["entrezGeneId"], genes_df["hugoGeneSymbol"]))

    genes_info = save_tsv(genes_df, RAW_DIR / "gene_panel_cbioportal_ids.tsv")
    log_entry(
        study_id="global",
        dataset="18-gene panel HGNC-to-Entrez mapping",
        method="POST",
        url=genes_url,
        sample_count="-",
        file_info=genes_info,
        notes=f"Payload: geneIdType=HUGO_GENE_SYMBOL, 18 symbols ({', '.join(GENE_SYMBOLS)})",
    )

    # 2. Study metadata + clinical survival data for all 3 studies
    print("[2/6] Fetching study metadata and clinical data (PATIENT + SAMPLE) for 3 studies ...")
    studies = [
        "gbm_cptac_2021",
        "lgg_tcga_pan_can_atlas_2018",
        "gbm_tcga_pan_can_atlas_2018",
    ]
    for study_id in studies:
        s_url, s_meta = api_get(session, f"/studies/{study_id}")
        s_info = save_json(s_meta, RAW_DIR / f"{study_id}_study_metadata.json")
        log_entry(
            study_id=study_id,
            dataset="Study metadata",
            method="GET",
            url=s_url,
            sample_count=s_meta.get("allSampleCount", ""),
            file_info=s_info,
            notes=f"Name: {s_meta.get('name', '')}; PMID: {s_meta.get('pmid', '')}; Citation: {s_meta.get('citation', '')}",
        )

        # Clinical attributes dictionary (documents exact column meanings)
        a_url, attrs = api_get(session, f"/studies/{study_id}/clinical-attributes")
        attrs_df = pd.DataFrame(attrs)
        attrs_info = save_tsv(attrs_df, RAW_DIR / f"{study_id}_clinical_attributes.tsv")
        log_entry(
            study_id=study_id,
            dataset="Clinical attributes dictionary",
            method="GET",
            url=a_url,
            sample_count=s_meta.get("allSampleCount", ""),
            file_info=attrs_info,
            notes=f"{len(attrs_df)} attribute definitions",
        )

        # Patient clinical data (long untouched + wide pivoted untouched)
        p_url, pat_records = api_get_all_pages(
            session,
            f"/studies/{study_id}/clinical-data",
            params={"clinicalDataType": "PATIENT", "projection": "DETAILED"},
        )
        pat_wide = pivot_clinical_long(pat_records, "PATIENT")
        pat_info = save_tsv(pat_wide, RAW_DIR / f"{study_id}_clinical_patient.tsv")
        n_patients = int(pat_wide["patientId"].nunique()) if not pat_wide.empty else 0
        log_entry(
            study_id=study_id,
            dataset="Clinical data (PATIENT, pivoted wide untouched)",
            method="GET",
            url=p_url,
            sample_count=f"{n_patients} patients",
            file_info=pat_info,
            notes=f"From {len(pat_records)} raw key-value records; no imputation or filtering",
        )

        # Sample clinical data (long untouched + wide pivoted untouched)
        sam_url, sam_records = api_get_all_pages(
            session,
            f"/studies/{study_id}/clinical-data",
            params={"clinicalDataType": "SAMPLE", "projection": "DETAILED"},
        )
        sam_wide = pivot_clinical_long(sam_records, "SAMPLE")
        sam_info = save_tsv(sam_wide, RAW_DIR / f"{study_id}_clinical_sample.tsv")
        n_samples = int(sam_wide["sampleId"].nunique()) if not sam_wide.empty else 0
        log_entry(
            study_id=study_id,
            dataset="Clinical data (SAMPLE, pivoted wide untouched)",
            method="GET",
            url=sam_url,
            sample_count=f"{n_samples} samples",
            file_info=sam_info,
            notes=f"From {len(sam_records)} raw key-value records; no imputation or filtering",
        )

        study_summaries.append(
            {
                "study_id": study_id,
                "name": s_meta.get("name", ""),
                "citation": s_meta.get("citation", ""),
                "pmid": s_meta.get("pmid", ""),
                "reference_genome": s_meta.get("referenceGenome", ""),
                "all_sample_count": s_meta.get("allSampleCount", ""),
                "clinical_patients": n_patients,
                "clinical_samples": n_samples,
            }
        )
        print(f"  - {study_id}: {n_patients} patients, {n_samples} samples")

    # Fetch gbm_cptac_2021 molecular profiles metadata
    mp_url, mp_list = api_get(session, "/studies/gbm_cptac_2021/molecular-profiles")
    mp_info = save_json(mp_list, RAW_DIR / "gbm_cptac_2021_molecular_profiles.json")
    log_entry(
        study_id="gbm_cptac_2021",
        dataset="Molecular profiles metadata",
        method="GET",
        url=mp_url,
        sample_count=99,
        file_info=mp_info,
        notes=f"{len(mp_list)} profiles in study",
    )

    # Fetch sample IDs for each CPTAC sample list used
    def get_sample_ids(sample_list_id: str) -> list[str]:
        _, sids = api_get(session, f"/sample-lists/{sample_list_id}/sample-ids")
        return list(sids)

    # 3. CPTAC Mutations (gbm_cptac_2021_mutations)
    print("[3/6] Fetching gbm_cptac_2021 mutations for 18 genes ...")
    mut_sl = "gbm_cptac_2021_sequenced"
    mut_sids = get_sample_ids(mut_sl)
    mut_url, mut_records = api_post(
        session,
        "/molecular-profiles/gbm_cptac_2021_mutations/mutations/fetch",
        body={"entrezGeneIds": entrez_ids, "sampleListId": mut_sl},
        params={"projection": "DETAILED"},
    )
    # Flatten nested gene dict while preserving all original fields
    flat_muts = []
    for rec in mut_records:
        row = dict(rec)
        gene_obj = row.pop("gene", None)
        if isinstance(gene_obj, dict):
            row["hugoGeneSymbol"] = gene_obj.get("hugoGeneSymbol", "")
            row["geneType"] = gene_obj.get("type", "")
        else:
            row["hugoGeneSymbol"] = entrez_to_symbol.get(row.get("entrezGeneId"), "")
        flat_muts.append(row)
    mut_cols_front = ["hugoGeneSymbol", "entrezGeneId", "patientId", "sampleId", "proteinChange", "mutationType"]
    if flat_muts:
        mut_df = pd.DataFrame(flat_muts)
        front = [c for c in mut_cols_front if c in mut_df.columns]
        rest = [c for c in mut_df.columns if c not in front]
        mut_df = mut_df[front + rest]
    else:
        mut_df = pd.DataFrame(columns=mut_cols_front)
    mut_info = save_tsv(mut_df, RAW_DIR / "gbm_cptac_2021_mutations_18genes.tsv")
    log_entry(
        study_id="gbm_cptac_2021",
        dataset="Mutations (gbm_cptac_2021_mutations)",
        method="POST",
        url=mut_url,
        sample_count=f"{len(mut_sids)} sequenced samples ({mut_df['sampleId'].nunique() if not mut_df.empty else 0} mutated)",
        file_info=mut_info,
        notes=f"sampleListId={mut_sl}; 18 entrezGeneIds; {len(mut_df)} mutation records",
    )
    print(f"  - mutations: {len(mut_df)} records across {mut_df['hugoGeneSymbol'].nunique() if not mut_df.empty else 0} genes (in {len(mut_sids)} sequenced samples)")

    # 4. CPTAC Discrete CNA (gbm_cptac_2021_gistic)
    print("[4/6] Fetching gbm_cptac_2021 discrete CNA (ALL values) for 18 genes ...")
    cna_sl = "gbm_cptac_2021_cna"
    cna_sids = get_sample_ids(cna_sl)
    cna_url, cna_records = api_post(
        session,
        "/molecular-profiles/gbm_cptac_2021_gistic/discrete-copy-number/fetch",
        body={"entrezGeneIds": entrez_ids, "sampleListId": cna_sl},
        params={"discreteCopyNumberEventType": "ALL", "projection": "DETAILED"},
    )
    flat_cna = []
    for rec in cna_records:
        row = dict(rec)
        gene_obj = row.pop("gene", None)
        row["hugoGeneSymbol"] = (
            gene_obj.get("hugoGeneSymbol", "") if isinstance(gene_obj, dict) else entrez_to_symbol.get(row.get("entrezGeneId"), "")
        )
        flat_cna.append(row)
    cna_df = pd.DataFrame(flat_cna)
    if not cna_df.empty:
        front = [c for c in ["hugoGeneSymbol", "entrezGeneId", "patientId", "sampleId", "alteration", "molecularProfileId", "studyId"] if c in cna_df.columns]
        cna_df = cna_df[front + [c for c in cna_df.columns if c not in front]]
    cna_info = save_tsv(cna_df, RAW_DIR / "gbm_cptac_2021_discrete_cna_18genes.tsv")
    log_entry(
        study_id="gbm_cptac_2021",
        dataset="Discrete CNA (gbm_cptac_2021_gistic, eventType=ALL)",
        method="POST",
        url=cna_url,
        sample_count=f"{len(cna_sids)} CNA samples",
        file_info=cna_info,
        notes=f"sampleListId={cna_sl}; 18 entrezGeneIds; {cna_df['hugoGeneSymbol'].nunique() if not cna_df.empty else 0}/18 genes returned",
    )
    print(f"  - discrete CNA: {len(cna_df)} rows across {cna_df['hugoGeneSymbol'].nunique() if not cna_df.empty else 0}/18 genes ({len(cna_sids)} samples)")

    # Helper for molecular-data/fetch profiles (mRNA & Protein)
    def fetch_molecular_profile(
        profile_id: str,
        sample_list_id: str,
        out_filename: str,
        label: str,
    ) -> tuple[pd.DataFrame, int]:
        sids = get_sample_ids(sample_list_id)
        url, records = api_post(
            session,
            f"/molecular-profiles/{profile_id}/molecular-data/fetch",
            body={"entrezGeneIds": entrez_ids, "sampleListId": sample_list_id},
            params={"projection": "DETAILED"},
        )
        rows = []
        for rec in records:
            row = dict(rec)
            gene_obj = row.pop("gene", None)
            row["hugoGeneSymbol"] = (
                gene_obj.get("hugoGeneSymbol", "")
                if isinstance(gene_obj, dict)
                else entrez_to_symbol.get(row.get("entrezGeneId"), "")
            )
            rows.append(row)
        df = pd.DataFrame(rows)
        if not df.empty:
            front = [c for c in ["hugoGeneSymbol", "entrezGeneId", "patientId", "sampleId", "value", "molecularProfileId", "studyId"] if c in df.columns]
            df = df[front + [c for c in df.columns if c not in front]]
        else:
            df = pd.DataFrame(columns=["hugoGeneSymbol", "entrezGeneId", "patientId", "sampleId", "value", "molecularProfileId", "studyId"])
        info = save_tsv(df, RAW_DIR / out_filename)
        n_genes_nonnull = int(df.dropna(subset=["value"])["hugoGeneSymbol"].nunique()) if not df.empty else 0
        n_samp_returned = int(df["sampleId"].nunique()) if not df.empty else 0
        log_entry(
            study_id="gbm_cptac_2021",
            dataset=label,
            method="POST",
            url=url,
            sample_count=f"{len(sids)} in list ({n_samp_returned} with records)",
            file_info=info,
            notes=f"sampleListId={sample_list_id}; 18 entrezGeneIds; {n_genes_nonnull}/18 genes with non-null values; missing left empty/NaN (never 0)",
        )
        return df, len(sids)

    # 5. CPTAC mRNA expression & Total Mass-Spec Protein abundance
    print("[5/6] Fetching gbm_cptac_2021 mRNA expression and mass-spec total protein abundance ...")
    mrna_df, mrna_n = fetch_molecular_profile(
        profile_id="gbm_cptac_2021_mrna",
        sample_list_id="gbm_cptac_2021_rna_seq_mrna",
        out_filename="gbm_cptac_2021_mrna_fpkm_uq_18genes.tsv",
        label="mRNA expression FPKM-UQ (gbm_cptac_2021_mrna)",
    )
    mrna_z_df, mrna_z_n = fetch_molecular_profile(
        profile_id="gbm_cptac_2021_mrna_seq_fpkm_all_sample_Zscores",
        sample_list_id="gbm_cptac_2021_rna_seq_mrna",
        out_filename="gbm_cptac_2021_mrna_zscores_all_18genes.tsv",
        label="mRNA expression z-scores all samples (gbm_cptac_2021_mrna_seq_fpkm_all_sample_Zscores)",
    )
    prot_df, prot_n = fetch_molecular_profile(
        profile_id="gbm_cptac_2021_protein_quantification",
        sample_list_id="gbm_cptac_2021_protein_quantification",
        out_filename="gbm_cptac_2021_protein_quantification_log2_18genes.tsv",
        label="Mass-spec total protein abundance log2 ratio (gbm_cptac_2021_protein_quantification)",
    )
    prot_z_df, prot_z_n = fetch_molecular_profile(
        profile_id="gbm_cptac_2021_protein_quantification_zscores",
        sample_list_id="gbm_cptac_2021_protein_quantification",
        out_filename="gbm_cptac_2021_protein_quantification_zscores_18genes.tsv",
        label="Mass-spec total protein abundance z-scores (gbm_cptac_2021_protein_quantification_zscores)",
    )
    print(f"  - mRNA (FPKM-UQ): {len(mrna_df)} rows, {mrna_df.dropna(subset=['value'])['hugoGeneSymbol'].nunique()}/18 genes detected ({mrna_n} samples)")
    print(f"  - mRNA (z-score): {len(mrna_z_df)} rows, {mrna_z_df.dropna(subset=['value'])['hugoGeneSymbol'].nunique()}/18 genes detected ({mrna_z_n} samples)")
    print(f"  - Total protein (log2): {len(prot_df)} rows, {prot_df.dropna(subset=['value'])['hugoGeneSymbol'].nunique()}/18 genes detected ({prot_n} samples)")
    print(f"  - Total protein (z-score): {len(prot_z_df)} rows, {prot_z_df.dropna(subset=['value'])['hugoGeneSymbol'].nunique()}/18 genes detected ({prot_z_n} samples)")

    # 6. CPTAC Phosphoproteome (GENERIC_ASSAY)
    print("[6/6] Fetching gbm_cptac_2021 phosphoproteome metadata and site-level data for 18 genes ...")
    phospho_profile = "gbm_cptac_2021_phosphoproteome"
    phospho_sl = "gbm_cptac_2021_phosphoprotein_quantification"
    phospho_sids = get_sample_ids(phospho_sl)

    pmeta_url, pmeta_all = api_get(
        session,
        f"/generic-assay-meta/{phospho_profile}",
        params={"projection": "DETAILED"},
    )
    gene_set = set(GENE_SYMBOLS)
    matched_meta_rows = []
    stable_to_gene: dict[str, str] = {}
    for entry in pmeta_all:
        props = entry.get("genericEntityMetaProperties") or {}
        sym = str(props.get("GENE_SYMBOL", "")).strip()
        if sym in gene_set:
            sid = entry["stableId"]
            stable_to_gene[sid] = sym
            matched_meta_rows.append(
                {
                    "axis": GENE_TO_AXIS[sym],
                    "hugoGeneSymbol": sym,
                    "stableId": sid,
                    "name": props.get("NAME", ""),
                    "description": props.get("DESCRIPTION", ""),
                    "entityType": entry.get("entityType", ""),
                }
            )
    pmeta_df = pd.DataFrame(matched_meta_rows)
    if not pmeta_df.empty:
        pmeta_df = pmeta_df.sort_values(["hugoGeneSymbol", "stableId"]).reset_index(drop=True)
    else:
        pmeta_df = pd.DataFrame(columns=["axis", "hugoGeneSymbol", "stableId", "name", "description", "entityType"])
    pmeta_info = save_tsv(pmeta_df, RAW_DIR / "gbm_cptac_2021_phosphoproteome_meta_18genes.tsv")
    log_entry(
        study_id="gbm_cptac_2021",
        dataset="Phosphoproteome metadata filtered to 18 genes (exact GENE_SYMBOL match)",
        method="GET",
        url=pmeta_url,
        sample_count=f"{len(phospho_sids)} in list",
        file_info=pmeta_info,
        notes=f"Scanned {len(pmeta_all)} total phosphosites; matched {len(pmeta_df)} sites across {pmeta_df['hugoGeneSymbol'].nunique() if not pmeta_df.empty else 0}/18 genes",
    )

    # Fetch phosphoproteome values in batches of stableIds
    stable_ids = pmeta_df["stableId"].tolist()
    phospho_records: list[dict[str, Any]] = []
    phospho_fetch_url = f"{BASE_URL}/generic_assay_data/{phospho_profile}/fetch?projection=DETAILED"
    batch_size = 100
    for i in range(0, len(stable_ids), batch_size):
        batch = stable_ids[i : i + batch_size]
        u, data = api_post(
            session,
            f"/generic_assay_data/{phospho_profile}/fetch",
            body={"genericAssayStableIds": batch, "sampleListId": phospho_sl},
            params={"projection": "DETAILED"},
        )
        if i == 0:
            phospho_fetch_url = u
        phospho_records.extend(data)

    phospho_rows = []
    for rec in phospho_records:
        row = dict(rec)
        # Extract stableId across possible key names
        sid = row.get("genericAssayStableId") or row.get("stableId") or ""
        row["hugoGeneSymbol"] = stable_to_gene.get(sid, "")
        phospho_rows.append(row)
    phospho_df = pd.DataFrame(phospho_rows)
    if not phospho_df.empty:
        sid_col = "genericAssayStableId" if "genericAssayStableId" in phospho_df.columns else "stableId"
        front = [c for c in ["hugoGeneSymbol", sid_col, "patientId", "sampleId", "value", "molecularProfileId", "studyId"] if c in phospho_df.columns]
        phospho_df = phospho_df[front + [c for c in phospho_df.columns if c not in front]]
    else:
        phospho_df = pd.DataFrame(columns=["hugoGeneSymbol", "genericAssayStableId", "patientId", "sampleId", "value", "molecularProfileId", "studyId"])
    phospho_info = save_tsv(phospho_df, RAW_DIR / "gbm_cptac_2021_phosphoproteome_18genes.tsv")
    log_entry(
        study_id="gbm_cptac_2021",
        dataset="Phosphoprotein abundance ratio (gbm_cptac_2021_phosphoproteome)",
        method="POST",
        url=phospho_fetch_url,
        sample_count=f"{len(phospho_sids)} in list ({phospho_df['sampleId'].nunique() if not phospho_df.empty else 0} with records)",
        file_info=phospho_info,
        notes=f"sampleListId={phospho_sl}; {len(stable_ids)} stableIds in {(len(stable_ids) + batch_size - 1) // batch_size} batch(es); missing left empty/NaN (never 0)",
    )
    print(f"  - phosphoproteome: {len(pmeta_df)} sites matched ({pmeta_df['hugoGeneSymbol'].nunique() if not pmeta_df.empty else 0}/18 genes), {len(phospho_df)} raw site-sample rows")

    # Also build exact detection coverage summary per gene (for DATA_MANIFEST.md only; raw tables remain untouched)
    coverage_rows = []
    for axis, sym in GENE_PANEL:
        entrez = int(genes_df.loc[genes_df["hugoGeneSymbol"] == sym, "entrezGeneId"].iloc[0])
        mut_cnt = int((mut_df["hugoGeneSymbol"] == sym).sum()) if not mut_df.empty else 0
        cna_sub = cna_df[cna_df["hugoGeneSymbol"] == sym] if not cna_df.empty else pd.DataFrame()
        cna_n = int(cna_sub["alteration"].notna().sum()) if not cna_sub.empty and "alteration" in cna_sub.columns else 0
        mrna_sub = mrna_df[mrna_df["hugoGeneSymbol"] == sym] if not mrna_df.empty else pd.DataFrame()
        mrna_n_obs = int(mrna_sub["value"].notna().sum()) if not mrna_sub.empty else 0
        prot_sub = prot_df[prot_df["hugoGeneSymbol"] == sym] if not prot_df.empty else pd.DataFrame()
        prot_n_obs = int(prot_sub["value"].notna().sum()) if not prot_sub.empty else 0
        p_sites = int((pmeta_df["hugoGeneSymbol"] == sym).sum()) if not pmeta_df.empty else 0
        p_sub = phospho_df[phospho_df["hugoGeneSymbol"] == sym] if not phospho_df.empty else pd.DataFrame()
        p_samp_obs = int(p_sub.dropna(subset=["value"])["sampleId"].nunique()) if not p_sub.empty else 0
        p_val_obs = int(p_sub["value"].notna().sum()) if not p_sub.empty else 0

        coverage_rows.append(
            {
                "axis": axis,
                "gene": sym,
                "entrez_id": entrez,
                "mutations_n": mut_cnt,
                "cna_samples": f"{cna_n}/{len(cna_sids)}",
                "mrna_samples": f"{mrna_n_obs}/{mrna_n}" if mrna_n_obs > 0 else "Not Detected",
                "protein_status": f"Detected ({prot_n_obs}/{prot_n})" if prot_n_obs > 0 else "Not Detected",
                "phospho_status": f"Detected ({p_sites} sites, {p_val_obs} obs across {p_samp_obs}/{len(phospho_sids)} samples)" if p_val_obs > 0 else "Not Detected",
            }
        )

    # Check if any phosphosite stableId uses gene symbol only as substring without exact GENE_SYMBOL match
    suspected_aliases = []
    for entry in pmeta_all:
        props = entry.get("genericEntityMetaProperties") or {}
        sym = str(props.get("GENE_SYMBOL", "")).strip()
        if sym not in gene_set:
            sid_upper = entry.get("stableId", "").upper()
            prefix = sid_upper.split("_")[0].split(":")[0]
            if prefix in gene_set:
                suspected_aliases.append((entry.get("stableId"), sym))

    # Write data/DATA_MANIFEST.md
    write_manifest(
        fetch_utc=fetch_utc,
        study_summaries=study_summaries,
        manifest_entries=manifest_entries,
        coverage_rows=coverage_rows,
        suspected_aliases=suspected_aliases,
        total_phospho_sites_scanned=len(pmeta_all),
    )
    print(f"Done. Wrote {len(manifest_entries)} entries to {MANIFEST_PATH}")


def write_manifest(
    fetch_utc: str,
    study_summaries: list[dict[str, Any]],
    manifest_entries: list[dict[str, Any]],
    coverage_rows: list[dict[str, Any]],
    suspected_aliases: list[tuple[str, str]],
    total_phospho_sites_scanned: int,
) -> None:
    lines: list[str] = []
    lines.append("# Data Manifest")
    lines.append("")
    lines.append(
        'Study: **"Multi-Omic Regulatory Decoupling Across the Neuro-Glial-Vascular Interface in Human Glioma"**'
    )
    lines.append("")
    lines.append(f"Last updated (UTC): `{fetch_utc}`")
    lines.append("")
    lines.append("## Data Handling and Provenance Standards")
    lines.append("1. All raw files under `data/raw/` are kept untouched as returned by source APIs (no fabrication, estimation, or simulation).")
    lines.append("2. Missing CPTAC mass-spectrometry proteomics or phosphoproteomics values are preserved as empty/`NaN` — **never** replaced with `0`. Absent or unquantified genes are explicitly labeled `Not Detected`.")
    lines.append("3. Every API URL, study ID, sample count, date, file size, and SHA-256 checksum is recorded below.")
    lines.append("")
    lines.append("## cBioPortal Public REST API (`https://www.cbioportal.org/api`)")
    lines.append("")
    lines.append("### Studies Fetched")
    lines.append("")
    lines.append("| Study ID | Name | Citation | PMID | Ref Genome | All Samples | Clinical Patients | Clinical Samples |")
    lines.append("| --- | --- | --- | --- | --- | ---: | ---: | ---: |")
    for s in study_summaries:
        lines.append(
            f"| `{s['study_id']}` | {s['name']} | {s['citation']} | {s['pmid']} | `{s['reference_genome']}` | {s['all_sample_count']} | {s['clinical_patients']} | {s['clinical_samples']} |"
        )
    lines.append("")
    lines.append("### Exact 18-Gene Panel Detection Summary in `gbm_cptac_2021`")
    lines.append("")
    lines.append(
        f"> Note: Phosphoproteome metadata scan checked `{total_phospho_sites_scanned}` total entries in `gbm_cptac_2021_phosphoproteome` using exact `genericEntityMetaProperties.GENE_SYMBOL` matching."
    )
    if suspected_aliases:
        lines.append(
            f"> Additional prefix-matched entries with differing `GENE_SYMBOL` metadata: {suspected_aliases}"
        )
    lines.append("")
    lines.append("| Axis | Gene (HGNC) | Entrez ID | Mutation Records | Discrete CNA Samples | mRNA FPKM-UQ Samples | Total Protein (Mass-Spec Log2) | Phosphoproteome (Mass-Spec Sites) |")
    lines.append("| --- | --- | ---: | ---: | --- | --- | --- | --- |")
    for r in coverage_rows:
        lines.append(
            f"| {r['axis']} | `{r['gene']}` | {r['entrez_id']} | {r['mutations_n']} | {r['cna_samples']} | {r['mrna_samples']} | {r['protein_status']} | {r['phospho_status']} |"
        )
    lines.append("")
    lines.append("### Downloaded Files & Provenance Log")
    lines.append("")
    lines.append("| Date (UTC) | Study ID | Dataset | Method | API URL | Sample Count | File Path | Rows | Size (bytes) | SHA-256 | Notes |")
    lines.append("| --- | --- | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |")
    for e in manifest_entries:
        notes_clean = e["notes"].replace("|", "\\|")
        lines.append(
            f"| `{e['date']}` | `{e['study_id']}` | {e['dataset']} | `{e['method']}` | `{e['url']}` | {e['sample_count']} | `{e['file']}` | {e['rows']} | {e['size_bytes']} | `{e['sha256'][:16]}…` | {notes_clean} |"
        )
    lines.append("")
    lines.append("## Full SHA-256 Checksums")
    lines.append("")
    for e in manifest_entries:
        lines.append(f"- `{e['sha256']}`  `{e['file']}`")
    lines.append("")

    MANIFEST_PATH.parent.mkdir(parents=True, exist_ok=True)
    MANIFEST_PATH.write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
