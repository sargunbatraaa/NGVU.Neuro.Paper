#!/usr/bin/env python3
"""Verify numeric values in Table 1 of paper/manuscript_draft.md against
reports/Table1_Master_MultiOmics_Matrix.csv.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
MD_PATH = REPO_ROOT / "paper" / "manuscript_draft.md"
T1_CSV = REPO_ROOT / "reports" / "Table1_Master_MultiOmics_Matrix.csv"


def main() -> None:
    md = MD_PATH.read_text(encoding="utf-8")
    t1 = pd.read_csv(T1_CSV)

    table_block = re.search(r"\| Axis \| Gene \|.*?(\n\n)", md, flags=re.DOTALL)
    if not table_block:
        print("ERROR: Table 1 block not found in paper/manuscript_draft.md")
        sys.exit(1)

    rows = [ln.strip() for ln in table_block.group(0).strip().splitlines() if ln.strip().startswith("|")][2:]
    if len(rows) != 18:
        print(f"ERROR: Expected 18 gene rows in Table 1, found {len(rows)}")
        sys.exit(1)

    mismatches: list[str] = []
    for ln in rows:
        cells = [c.strip() for c in ln.strip("|").split("|")]
        gene = cells[1].strip("*")
        match = t1[t1["Gene"] == gene]
        if match.empty:
            mismatches.append(f"Gene '{gene}' not found in {T1_CSV.name}")
            continue
        r = match.iloc[0]
        checks = [
            ("CPTAC_Mut", f"{r['CPTAC_Mut_Pct_n99']:.2f}", cells[3]),
            ("RNA_LFC", f"{r['Xena_RNA_LFC_AllNorm']:+.2f}".replace("-", "−"), cells[4]),
            ("TCGA_HR", f"{r['TCGA_Pan_OS_HR']:.2f}", cells[9]),
            ("REM_HR", f"{r['REM_GSE68848_Pan_OS_HR']:.2f}", cells[10]),
        ]
        if pd.notna(r["UALCAN_Prot_dZ"]):
            checks.append(("Prot_dZ", f"{r['UALCAN_Prot_dZ']:+.2f}".replace("-", "−"), cells[5]))
        if pd.notna(r["CPTAC_Spearman_rho"]):
            checks.append(("Spearman_rho", f"{r['CPTAC_Spearman_rho']:.2f}", cells[6]))
        for label, expected, actual in checks:
            if expected not in actual:
                mismatches.append(f"{gene} {label}: expected '{expected}' in '{actual}'")

    if mismatches:
        print(f"Table 1 verification FAILED ({len(mismatches)} mismatch(es)):")
        for m in mismatches:
            print("  -", m)
        sys.exit(1)

    print("Table 1 verification OK: 18/18 gene rows matched reports/Table1_Master_MultiOmics_Matrix.csv.")


if __name__ == "__main__":
    main()
