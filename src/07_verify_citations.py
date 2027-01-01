#!/usr/bin/env python3
"""Verify all manuscript references via NCBI PubMed E-utilities.

Queries https://eutils.ncbi.nlm.nih.gov/entrez/eutils/ (esearch + esummary)
to fetch authoritative PMID, DOI, authors, title, journal, year, volume,
issue, and pages for each candidate reference. Only verified PubMed records
are written to paper/verified_references.json.
"""

from __future__ import annotations

import json
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import requests

REPO_ROOT = Path(__file__).resolve().parent.parent
OUT_JSON = REPO_ROOT / "paper" / "verified_references.json"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# Exact targeted PubMed queries (key -> query)
CANDIDATE_QUERIES: list[tuple[str, str]] = [
    ("venkataramani_2019", "Venkataramani[au] AND Glutamatergic synaptic input to glioma cells[ti] AND Nature[ta] AND 2019[dp]"),
    ("venkatesh_2019", "Venkatesh[au] AND Electrical and synaptic integration of glioma into neural circuits[ti] AND Nature[ta] AND 2019[dp]"),
    ("venkatesh_2015", "Venkatesh[au] AND Neuronal activity promotes glioma growth through neuroligin-3[ti] AND Cell[ta] AND 2015[dp]"),
    ("venkatesh_2017", "Venkatesh[au] AND Targeting neuronal activity-regulated neuroligin-3 dependency[ti] AND Nature[ta] AND 2017[dp]"),
    ("osswald_2015", "Osswald[au] AND Brain tumour cells interconnect to a functional and resistant network[ti] AND Nature[ta] AND 2015[dp]"),
    ("iliff_2012", "Iliff[au] AND A paravascular pathway facilitates CSF flow[ti] AND 2012[dp]"),
    ("nagelhus_2013", "Nagelhus[au] AND Physiological roles of aquaporin-4 in brain[ti] AND 2013[dp]"),
    ("neely_2001", "Neely[au] AND Syntrophin-dependent expression and localization of Aquaporin-4[ti] AND 2001[dp]"),
    ("nitta_2003", "Nitta[au] AND Size-selective loosening of the blood-brain barrier in claudin-5[ti] AND 2003[dp]"),
    ("liebner_2000", "Liebner[au] AND Claudin-1 and claudin-5 expression and tight junction morphology[ti] AND Acta Neuropathol[ta] AND 2000[dp]"),
    ("chen_2018_piezo1", "Chen[au] AND A Feedforward Mechanism Mediated by Mechanosensitive Ion Channel PIEZO1[ti] AND Neuron[ta] AND 2018[dp]"),
    ("bhat_2011_taz", "Bhat[au] AND The transcriptional coactivator TAZ regulates mesenchymal differentiation in malignant glioma[ti] AND 2011[dp]"),
    ("vogel_2012_mrna_prot", "Vogel[au] AND Marcotte[au] AND Insights into the regulation of protein abundance from proteomic and transcriptomic analyses[ti] AND 2012[dp]"),
    ("spudich_zo1_hippo", "Spadaro[au] AND Tension-Dependent Stretching Activates ZO-1 to Control the Junctional Localization of Its Interactors[ti] AND 2017[dp]"),
    ("wang_2021_cptac_gbm", "Wang[au] AND Proteogenomic and metabolomic characterization of human glioblastoma[ti] AND Cancer Cell[ta] AND 2021[dp]"),
    ("ceccarelli_2016_tcga", "Ceccarelli[au] AND Molecular Profiling Reveals Biologically Discrete Subsets and Pathways of Progression in Diffuse Glioma[ti] AND Cell[ta] AND 2016[dp]"),
    ("liu_2018_tcga_cdr", "Liu[au] AND An Integrated TCGA Pan-Cancer Clinical Data Resource[ti] AND Cell[ta] AND 2018[dp]"),
    ("cerami_2012_cbioportal", "Cerami[au] AND The cBio cancer genomics portal[ti] AND Cancer Discov[ta] AND 2012[dp]"),
    ("gao_2013_cbioportal", "Gao[au] AND Integrative analysis of complex cancer genomics and clinical profiles using the cBioPortal[ti] AND 2013[dp]"),
    ("vivian_2017_toil", "Vivian[au] AND Toil enables reproducible, open source, big biomedical data analyses[ti] AND 2017[dp]"),
    ("goldman_2020_xena", "Goldman[au] AND Visualizing and interpreting cancer genomics data via the Xena platform[ti] AND 2020[dp]"),
    ("tang_2019_gepia2", "Tang[au] AND GEPIA2: an enhanced web server for large-scale expression profiling[ti] AND 2019[dp]"),
    ("chandrashekar_2022_ualcan", "Chandrashekar[au] AND UALCAN[ti] AND Neoplasia[ta] AND 2022[dp]"),
    ("gtex_2020_science", "GTEx Consortium[cn] AND The GTEx Consortium atlas of genetic regulatory effects[ti] AND 2020[dp]"),
    ("han_2023_tisch2", "Han[au] AND TISCH2: expanded datasets and new tools for single-cell transcriptome analyses[ti] AND 2023[dp]"),
    ("neftel_2019_gbm", "Neftel[au] AND An Integrative Model of Cellular States, Plasticity, and Genetics for Glioblastoma[ti] AND Cell[ta] AND 2019[dp]"),
    ("darmanis_2017_gbm", "Darmanis[au] AND Single-Cell RNA-Seq Analysis of Infiltrating Neoplastic Cells at the Migrating Front[ti] AND Cell Rep[ta] AND 2017[dp]"),
    ("wang_2019_gse138794", "31554641[uid]"),
    ("szklarczyk_2023_string12", "Szklarczyk[au] AND The STRING database in 2023: protein-protein association networks[ti] AND 2023[dp]"),
    ("szklarczyk_2021_string115", "Szklarczyk[au] AND The STRING database in 2021[ti] NOT Correction[ti] AND 2021[dp]"),
    ("madhavan_2009_rembrandt", "19208739[uid]"),
    ("gusev_2018_rembrandt", "Gusev[au] AND The REMBRANDT study, a large collection of genomic data from brain cancer patients[ti] AND 2018[dp]"),
    ("gravendeel_2009_gse16011", "Gravendeel[au] AND Intrinsic gene expression profiles of gliomas are a better predictor of survival[ti] AND 2009[dp]"),
]


def esearch_first_pmid(term: str, session: requests.Session) -> str | None:
    r = session.get(
        f"{EUTILS}/esearch.fcgi",
        params={"db": "pubmed", "term": term, "retmode": "json", "retmax": 3, "tool": "ngvu_paper_audit"},
        timeout=20,
    )
    r.raise_for_status()
    ids = r.json().get("esearchresult", {}).get("idlist", [])
    return ids[0] if ids else None


def esummary_pmid(pmid: str, session: requests.Session) -> dict[str, Any]:
    r = session.get(
        f"{EUTILS}/esummary.fcgi",
        params={"db": "pubmed", "id": pmid, "retmode": "json", "tool": "ngvu_paper_audit"},
        timeout=20,
    )
    r.raise_for_status()
    doc = r.json()["result"][pmid]
    doi = ""
    for aid in doc.get("articleids", []):
        if aid.get("idtype") == "doi":
            doi = aid.get("value", "")
            break
    authors = [a.get("name", "") for a in doc.get("authors", []) if a.get("authtype") == "Author"]
    pubdate = str(doc.get("pubdate", ""))
    year = pubdate[:4] if len(pubdate) >= 4 and pubdate[:4].isdigit() else ""
    return {
        "pmid": str(pmid),
        "doi": doi,
        "title": str(doc.get("title", "")).rstrip("."),
        "authors": authors,
        "first_author": authors[0] if authors else "",
        "authors_short": (f"{authors[0]} et al." if len(authors) > 3 else ", ".join(authors)),
        "journal": str(doc.get("source", "")),
        "fulljournalname": str(doc.get("fulljournalname", "")),
        "year": year,
        "volume": str(doc.get("volume", "")),
        "issue": str(doc.get("issue", "")),
        "pages": str(doc.get("pages", "")),
        "pubmed_url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
    }


def main() -> None:
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    session = requests.Session()
    session.headers.update({"User-Agent": "NGVU-Glioma-MultiOmics/1.0 (computational neuroscience audit)"})

    refs: list[dict[str, Any]] = []
    missing: list[str] = []
    seen_pmids: set[str] = set()

    for key, query in CANDIDATE_QUERIES:
        try:
            pmid = esearch_first_pmid(query, session)
            time.sleep(0.38)
            if not pmid:
                print(f"[MISS] {key}: no PubMed hit")
                missing.append(key)
                continue
            if pmid in seen_pmids:
                print(f"[DUP ] {key}: PMID {pmid} already captured")
                continue
            rec = esummary_pmid(pmid, session)
            time.sleep(0.38)
            rec["key"] = key
            rec["query"] = query
            refs.append(rec)
            seen_pmids.add(pmid)
            print(f"[OK  ] {key:28s} | PMID={pmid:9s} | {rec['year']} | {rec['first_author']:18s} | {rec['journal']:18s} | {rec['title'][:55]}")
        except Exception as exc:
            print(f"[ERR ] {key}: {exc}")
            missing.append(key)

    # Number references cleanly in order
    for i, r in enumerate(refs, start=1):
        r["ref_num"] = i

    payload = {
        "verified_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source": "NCBI PubMed E-utilities (esearch.fcgi + esummary.fcgi)",
        "total_verified": len(refs),
        "unmatched_queries": missing,
        "references": refs,
    }
    OUT_JSON.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nSaved {len(refs)} verified PubMed references to {OUT_JSON} (unmatched={missing}).")


if __name__ == "__main__":
    main()
