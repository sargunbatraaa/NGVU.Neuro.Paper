# Single-Cell GBM Cell-Type Deconvolution & Confounding Summary

Study: **"Multi-Omic Regulatory Decoupling Across the Neuro-Glial-Vascular Interface in Human Glioma"**

Generated (UTC): `2026-12-29T04:47:13Z` by `src/04_tisch2_celltype_deconv.py`

## Cohorts & Normalization
- **Expression units:** Empirically verified `ln(CP10K + 1)` across all 3 TISCH2 processed HDF5 matrices (`median sum(expm1(x)) = 10,000.0`).
- **Missing genes:** Never imputed as `0`; explicitly labeled `Not in Matrix` (`TRPV4` is absent in `Glioma_GSE138794`, present in both `Glioma_GSE84465` and `Glioma_GSE131928_10X`).
- **`Glioma_GSE138794`** (GSE138794 (10x/scRNA, Primary)): `16156` genes × `18458` cells; `17/18` panel genes present (missing: `TRPV4`). Cell types: Astrocyte=`3620`, Endothelial=`212`, Malignant=`11846`, Mono/Macro=`1262`, Oligodendrocyte=`1518`.
- **`Glioma_GSE84465`** (GSE84465 (Smart-seq2, Neuron+Vasc+OPC check)): `16283` genes × `3533` cells; `18/18` panel genes present (missing: `none`). Cell types: AC-like Malignant=`1019`, Astrocyte=`66`, Malignant=`64`, Mono/Macro=`1843`, Neuron=`20`, OPC=`394`, Oligodendrocyte=`80`, Vascular=`47`.
- **`Glioma_GSE131928_10X`** (GSE131928_10X (Neftel substates check)): `19453` genes × `13558` cells; `18/18` panel genes present (missing: `none`). Cell types: AC-like Malignant=`262`, CD8Tex=`197`, MES-like Malignant=`5203`, Malignant=`367`, Mono/Macro=`3969`, NPC-like Malignant=`1368`, OPC-like Malignant=`1798`, Oligodendrocyte=`394`.

## Table 1: Primary Adult GBM Cell-Type Matrix (`Glioma_GSE138794`, mean ln(CP10K+1) & % cells expressing)

| Axis | Gene | Malignant (n=11,846) | Astrocyte (n=3,620) | Oligodendrocyte (n=1,518) | Endothelial (n=212) | Mono/Macro (n=1,262) | Dominant Compartment | Confounding Flag |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | --- |
| Synaptic | `NLGN3` | 0.30 (31.7%) | 0.14 (11.9%) | 0.19 (16.1%) | 0.13 (19.8%) | 0.05 (5.8%) | Shared | SURVIVES (Malig+Glia; True Decoupling) |
| Synaptic | `DLG4` | 0.07 (9.5%) | 0.10 (8.8%) | 0.03 (3.0%) | 0.08 (13.7%) | 0.03 (3.6%) | Shared | Low/Sparse scRNA (Inconclusive) |
| Synaptic | `GRIA2` | 0.79 (54.8%) | 0.32 (23.0%) | 0.28 (22.3%) | 0.16 (21.2%) | 0.12 (13.4%) | Malignant-intrinsic | Bulk Neuronal-Loss Confounded |
| Synaptic | `HOMER1` | 0.10 (12.2%) | 0.08 (6.9%) | 0.03 (2.8%) | 0.17 (22.6%) | 0.05 (5.8%) | Shared | SURVIVES (Malig/Shared; Masked) |
| Synaptic | `SYN1` | 0.05 (5.8%) | 0.07 (5.2%) | 0.01 (0.7%) | 0.04 (4.7%) | 0.01 (1.5%) | Neuronal/Oligo | Bulk Neuronal-Loss Confounded |
| Synaptic | `GJA1` | 0.18 (14.6%) | 0.94 (51.1%) | 0.05 (5.1%) | 0.46 (53.3%) | 0.18 (18.5%) | Glial/Astrocyte | SURVIVES (Malig+Glia; True Decoupling) |
| Glymphatic-BBB | `AQP4` | 0.19 (17.8%) | 1.37 (66.6%) | 0.02 (1.9%) | 0.16 (15.6%) | 0.21 (20.7%) | Glial/Astrocyte | SURVIVES (Malig+Glia; True Decoupling) |
| Glymphatic-BBB | `SNTA1` | 0.03 (4.2%) | 0.17 (13.3%) | 0.04 (4.4%) | 0.04 (6.1%) | 0.02 (2.7%) | Glial/Astrocyte | SURVIVES (Malig/Shared; Masked) |
| Glymphatic-BBB | `DAG1` | 0.17 (20.4%) | 0.16 (14.1%) | 0.10 (8.8%) | 0.27 (37.3%) | 0.05 (5.7%) | Shared | SURVIVES (Malig/Shared; Prot NS) |
| Glymphatic-BBB | `DMD` | 0.17 (21.1%) | 0.04 (3.3%) | 0.16 (13.4%) | 0.21 (26.4%) | 0.03 (3.0%) | Shared | SURVIVES (Malig/Shared; NS) |
| Glymphatic-BBB | `CLDN5` | 0.12 (15.3%) | 0.24 (17.2%) | 0.04 (3.7%) | 3.44 (89.6%) | 0.10 (11.4%) | Vascular/Endothelial | Vascular-enriched (Bulk Dilution Risk) |
| Glymphatic-BBB | `TJP1` | 0.40 (40.1%) | 0.28 (22.7%) | 0.74 (52.2%) | 0.92 (71.2%) | 0.11 (12.4%) | Shared | SURVIVES (Malig/Shared; Masked) |
| Mechanobiology | `PIEZO1` | 0.03 (4.3%) | 0.01 (1.5%) | 0.04 (3.8%) | 0.20 (31.1%) | 0.09 (10.1%) | Vascular/Endothelial | Vascular-enriched (Bulk Dilution Risk) |
| Mechanobiology | `PIEZO2` | 0.00 (0.7%) | 0.00 (0.1%) | 0.36 (28.0%) | 0.00 (0.0%) | 0.00 (0.4%) | Neuronal/Oligo | RNA-only; Proteome Not Detected |
| Mechanobiology | `TRPV4` | Not in Matrix | Not in Matrix | Not in Matrix | Not in Matrix | Not in Matrix | Low/Sparse | RNA-only; Proteome Not Detected |
| Mechanobiology | `YAP1` | 0.02 (3.3%) | 0.12 (10.5%) | 0.00 (0.1%) | 0.08 (11.8%) | 0.03 (3.7%) | Shared | Low/Sparse scRNA (Inconclusive) |
| Mechanobiology | `WWTR1` | 0.12 (13.6%) | 0.39 (25.5%) | 0.03 (3.0%) | 0.70 (61.8%) | 0.07 (7.6%) | Shared | SURVIVES (Malig/Shared Concordant Up) |
| Mechanobiology | `ITGB1` | 0.33 (34.3%) | 0.15 (12.6%) | 0.59 (43.9%) | 1.40 (84.0%) | 0.59 (53.4%) | Vascular/Endothelial | Vascular-enriched (Bulk Dilution Risk) |

## Table 2: Smart-seq2 Neuron/OPC/Vascular Cross-Check (`Glioma_GSE84465`, n=3,533) & Neftel Substates (`Glioma_GSE131928_10X`, n=13,558)

| Gene | GSE84465 All_Malig | GSE84465 Neuron (n=20) | GSE84465 Astro | GSE84465 OPC | GSE84465 Vasc | GSE84465 Macro | GSE131928 MES / AC / OPC / NPC | Top Neftel State | GSE131928 Macro / CD8Tex |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | --- | --- |
| `NLGN3` | 0.45 | 0.71 (70.0%) | 1.34 | 2.33 | 0.00 | 0.03 | 0.10 / 0.14 / 0.28 / 0.11 | `OPC` | 0.01 / 0.03 |
| `DLG4` | 0.05 | 0.18 (50.0%) | 0.08 | 0.08 | 0.06 | 0.07 | 0.08 / 0.03 / 0.05 / 0.13 | `NPC` | 0.01 / 0.00 |
| `GRIA2` | 0.28 | 1.31 (90.0%) | 0.95 | 1.60 | 0.00 | 0.00 | 0.15 / 0.27 / 0.61 / 0.68 | `NPC` | 0.01 / 0.01 |
| `HOMER1` | 0.07 | 0.13 (35.0%) | 0.00 | 0.08 | 0.05 | 0.09 | 0.25 / 0.08 / 0.13 / 0.20 | `MES` | 0.04 / 0.01 |
| `SYN1` | 0.03 | 1.16 (90.0%) | 0.00 | 0.20 | 0.02 | 0.01 | 0.02 / 0.02 / 0.04 / 0.18 | `NPC` | 0.00 / 0.00 |
| `GJA1` | 0.60 | 0.00 (0.0%) | 2.66 | 0.00 | 0.29 | 0.00 | 0.11 / 2.10 / 0.20 / 0.01 | `AC` | 0.02 / 0.01 |
| `AQP4` | 1.48 | 0.00 (0.0%) | 3.59 | 0.05 | 0.00 | 0.00 | 0.37 / 2.22 / 0.43 / 0.02 | `AC` | 0.02 / 0.04 |
| `SNTA1` | 0.30 | 0.11 (20.0%) | 1.48 | 0.06 | 0.04 | 0.01 | 0.13 / 0.40 / 0.05 / 0.02 | `AC` | 0.01 / 0.04 |
| `DAG1` | 0.59 | 0.52 (65.0%) | 1.40 | 0.79 | 0.36 | 0.04 | 0.26 / 0.47 / 0.22 / 0.09 | `AC` | 0.02 / 0.01 |
| `DMD` | 0.40 | 0.47 (65.0%) | 0.68 | 0.50 | 0.24 | 0.02 | 0.08 / 0.24 / 0.15 / 0.06 | `AC` | 0.02 / 0.00 |
| `CLDN5` | 0.03 | 0.00 (0.0%) | 0.03 | 0.00 | 0.90 | 0.00 | 0.02 / 0.41 / 0.09 / 0.01 | `AC` | 0.00 / 0.00 |
| `TJP1` | 0.80 | 0.32 (50.0%) | 1.17 | 1.07 | 1.43 | 0.09 | 0.28 / 0.54 / 0.20 / 0.07 | `AC` | 0.02 / 0.00 |
| `PIEZO1` | 0.21 | 0.00 (0.0%) | 0.33 | 0.37 | 0.32 | 0.29 | 0.07 / 0.04 / 0.03 / 0.00 | `MES` | 0.07 / 0.05 |
| `PIEZO2` | 0.01 | 0.05 (5.0%) | 0.00 | 0.00 | 0.10 | 0.01 | 0.00 / 0.01 / 0.00 / 0.00 | `AC` | 0.00 / 0.01 |
| `TRPV4` | 0.00 | 0.00 (0.0%) | 0.00 | 0.00 | 0.02 | 0.02 | 0.00 / 0.00 / 0.00 / 0.00 | `MES` | 0.01 / 0.01 |
| `YAP1` | 0.17 | 0.00 (0.0%) | 0.14 | 0.00 | 0.11 | 0.00 | 0.06 / 0.25 / 0.02 / 0.00 | `AC` | 0.00 / 0.00 |
| `WWTR1` | 0.80 | 0.00 (10.0%) | 0.09 | 0.04 | 1.19 | 0.01 | 0.45 / 0.42 / 0.05 / 0.01 | `MES` | 0.02 / 0.01 |
| `ITGB1` | 0.32 | 0.16 (30.0%) | 0.07 | 0.23 | 1.45 | 0.43 | 0.78 / 0.21 / 0.19 / 0.20 | `MES` | 0.50 / 0.67 |

## Confounding Assessment: Cross-Omic Signals After Single-Cell Deconvolution

- **Survives cell-type confounding (robust Malignant and/or Astrocytic expression):** `9` gene(s) — `NLGN3`, `HOMER1`, `GJA1`, `AQP4`, `SNTA1`, `DAG1`, `DMD`, `TJP1`, `WWTR1`.
- **Normal neuronal / oligodendrocyte loss confounder in bulk GBM:** `2` gene(s) — `GRIA2`, `SYN1`.
- **Vascular / Endothelial compartment-restricted (bulk dilution risk):** `3` gene(s) — `CLDN5`, `PIEZO1`, `ITGB1`.
- **Immune-enriched (TME-confounded):** `0` gene(s) — none.
- **RNA-only (CPTAC proteome Not Detected):** `2` gene(s) — `PIEZO2`, `TRPV4`.
- **Other / nuanced / sparse:** `2` gene(s) — `DLG4`, `YAP1`.

### Classification Rules
- `Dominant_Compartment`: Evaluated across the 5 `Glioma_GSE138794` compartments (`Malignant`, `Astrocyte`, `Oligodendrocyte`, `Endothelial`, `Mono/Macro`); labeled `Shared` if top mean `< 2.0×` second-highest mean, `Low/Sparse` if top mean `< 0.05` across all cohorts. For `TRPV4` (`Not in Matrix` in `GSE138794`), classified using `Glioma_GSE84465`. Overrides to `Neuronal/Oligo` if `GSE84465` `Neuron` (`n=20`) mean `>= 0.30` and `>= 2.0×` every other compartment.
- Note: `GSE84465` captures `20` neurons, enabling direct testing of synaptic-axis genes (`NLGN3`, `DLG4`, `GRIA2`, `HOMER1`, `SYN1`) that lack neuronal clusters in droplet-based `GSE138794` and `GSE131928_10X`. Because `Neuron` `n=20` is small, neuronal enrichment is interpreted jointly with `Oligodendrocyte` and `NPC/OPC-like Malignant` expression.

> Full per-cohort, per-cell-type statistics (including `median_lncp10k`, `mean_pos_lncp10k`, and exact cell counts) are saved in `data/raw/04_tisch2/tisch2_3cohorts_18genes_celltype_matrix.tsv`.
