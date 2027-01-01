# STRING v12.5 PPI Network & External Validation Summary

Study: **"Multi-Omic Regulatory Decoupling Across the Neuro-Glial-Vascular Interface in Human Glioma"**

Generated (UTC): `2026-12-29T05:13:12Z` by `src/05a_fetch_string.py` and `src/05a_build_report.py`

## STRING v12.5 High-Confidence PPI Network

### Global Network Statistics
- **Primary (`STRING v12.5`, `species=9606`, `required_score=700`):** `17` mapped nodes (`17/18`; **`AQP4` unmapped in STRING v12.0 and v12.5**), **`17` unique edges** (expected: `1`), avg node degree `2.0`, local clustering coefficient `0.345`, **PPI enrichment `p = 1.23e-14`**.
- **Archival cross-check (`STRING v11.5`, kept strictly separate):** `18` mapped nodes (`18/18`, recovering `AQP4 = 9606.ENSP00000372654`), **`23` unique edges** (expected: `2`), avg node degree `2.56`, local clustering coefficient `0.613`, **PPI enrichment `p = 0.0`** (`<1e-16` API floor).
- **Raw artifacts:** `data/raw/05_string/string_interactions_700.tsv`, `string_ppi_enrichment.json`, `string_enrichment_all.tsv` (415 enriched terms), `string_network_700.svg`, `string_network_700.png`, plus separated `string_v11_5_*` archival cross-check files.

### Table 1: Node Degree & Cross-Axis Connectivity (All 18 Genes)

| Axis | Gene | v12.5 Status | v12.5 Deg (Within / Cross) | v12.5 Cross-Axis Partners | v12.5 All Partners | v11.5 Archival Deg (Partners) |
| --- | --- | --- | ---: | --- | --- | --- |
| Axis1_Synaptic | `NLGN3` | Mapped | 3 (3 / 0) | None | DLG4;GRIA2;HOMER1 | 2 (DLG4;HOMER1) |
| Axis1_Synaptic | `DLG4` | Mapped | 5 (4 / 1) | TJP1 | GRIA2;HOMER1;NLGN3;SYN1;TJP1 | 4 (GRIA2;HOMER1;NLGN3;SYN1) |
| Axis1_Synaptic | `GRIA2` | Mapped | 2 (2 / 0) | None | DLG4;NLGN3 | 2 (DLG4;SYN1) |
| Axis1_Synaptic | `HOMER1` | Mapped | 2 (2 / 0) | None | DLG4;NLGN3 | 2 (DLG4;NLGN3) |
| Axis1_Synaptic | `SYN1` | Mapped | 1 (1 / 0) | None | DLG4 | 2 (DLG4;GRIA2) |
| Axis1_Synaptic | `GJA1` | Mapped | 2 (0 / 2) | ITGB1;TJP1 | ITGB1;TJP1 | 2 (AQP4;TJP1) |
| Axis2_Glymphatic_BBB | `AQP4` | Unmapped in STRING v12.5 (see v11.5) | Unmapped | None | None | 6 (CLDN5;DAG1;DMD;GJA1;SNTA1;TRPV4) |
| Axis2_Glymphatic_BBB | `SNTA1` | Mapped | 2 (2 / 0) | None | DAG1;DMD | 3 (AQP4;DAG1;DMD) |
| Axis2_Glymphatic_BBB | `DAG1` | Mapped | 2 (2 / 0) | None | DMD;SNTA1 | 4 (AQP4;DMD;ITGB1;SNTA1) |
| Axis2_Glymphatic_BBB | `DMD` | Mapped | 2 (2 / 0) | None | DAG1;SNTA1 | 4 (AQP4;DAG1;ITGB1;SNTA1) |
| Axis2_Glymphatic_BBB | `CLDN5` | Mapped | 1 (1 / 0) | None | TJP1 | 2 (AQP4;TJP1) |
| Axis2_Glymphatic_BBB | `TJP1` | Mapped | 4 (1 / 3) | DLG4;GJA1;WWTR1 | CLDN5;DLG4;GJA1;WWTR1 | 4 (CLDN5;GJA1;WWTR1;YAP1) |
| Axis3_Mechanobiology | `PIEZO1` | Mapped | 1 (1 / 0) | None | TRPV4 | 1 (TRPV4) |
| Axis3_Mechanobiology | `PIEZO2` | Mapped | 1 (1 / 0) | None | TRPV4 | 0 (None) |
| Axis3_Mechanobiology | `TRPV4` | Mapped | 2 (2 / 0) | None | PIEZO1;PIEZO2 | 2 (AQP4;PIEZO1) |
| Axis3_Mechanobiology | `YAP1` | Mapped | 1 (1 / 0) | None | WWTR1 | 2 (TJP1;WWTR1) |
| Axis3_Mechanobiology | `WWTR1` | Mapped | 2 (1 / 1) | TJP1 | TJP1;YAP1 | 2 (TJP1;YAP1) |
| Axis3_Mechanobiology | `ITGB1` | Mapped | 1 (0 / 1) | GJA1 | GJA1 | 2 (DAG1;DMD) |

### Table 2: High-Confidence Cross-Axis Bridge Interactions (Score ≥ 0.700)

| Source Version | Gene A (Axis) | Gene B (Axis) | Combined Score | Exp (`escore`) | DB (`dscore`) | Text (`tscore`) | Coexpr (`ascore`) |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| `v12.5` | `GJA1` (Axis1_Synaptic) | `TJP1` (Axis2_Glymphatic_BBB) | 0.999 | 0.974 | 0.900 | 0.684 | 0.162 |
| `v12.5` | `TJP1` (Axis2_Glymphatic_BBB) | `WWTR1` (Axis3_Mechanobiology) | 0.940 | 0.230 | 0.900 | 0.184 | 0.158 |
| `v12.5` | `DLG4` (Axis1_Synaptic) | `TJP1` (Axis2_Glymphatic_BBB) | 0.724 | 0.000 | 0.000 | 0.724 | 0.000 |
| `v12.5` | `GJA1` (Axis1_Synaptic) | `ITGB1` (Axis3_Mechanobiology) | 0.705 | 0.071 | 0.500 | 0.396 | 0.075 |
| `v11.5_archival` | `AQP4` (Axis2_Glymphatic_BBB) | `GJA1` (Axis1_Synaptic) | 0.894 | 0.000 | 0.000 | 0.887 | 0.105 |
| `v11.5_archival` | `AQP4` (Axis2_Glymphatic_BBB) | `TRPV4` (Axis3_Mechanobiology) | 0.991 | 0.182 | 0.000 | 0.989 | 0.000 |

> Note: Intra-Axis 2 `AQP4` archival recovery edges in `STRING v11.5` (score ≥ 0.700): `AQP4–DMD` (`0.989`), `AQP4–SNTA1` (`0.943`), `AQP4–DAG1` (`0.819`), `AQP4–CLDN5` (`0.721`). Full edge table: `data/processed/step5a_string_all_edges_700.csv`.

### Table 3: Top Functional Enrichment Terms (`STRING v12.5`, 17 mapped nodes)

| Category | Term ID | Description | Genes (k/bg) | FDR |
| --- | --- | --- | --- | ---: |
| `Process` | `GO:0003008` | System process | 14/2131 | 1.76e-07 |
| `Process` | `GO:0003013` | Circulatory system process | 9/519 | 4.72e-07 |
| `Process` | `GO:0035633` | Maintenance of blood-brain barrier | 5/37 | 4.72e-07 |
| `Component` | `GO:0030054` | Cell junction | 15/2424 | 4.07e-09 |
| `Component` | `GO:0070161` | Anchoring junction | 11/903 | 1.50e-08 |
| `Component` | `GO:0043005` | Neuron projection | 12/1343 | 2.55e-08 |
| `Function` | `GO:0002162` | Dystroglycan binding | 3/12 | 2.10e-04 |
| `Function` | `GO:0140135` | Mechanosensitive monoatomic cation channel activity | 3/11 | 2.10e-04 |
| `Function` | `GO:0003779` | Actin binding | 6/441 | 1.10e-03 |
| `KEGG` | `hsa05412` | Arrhythmogenic right ventricular cardiomyopathy | 5/86 | 3.07e-06 |
| `KEGG` | `hsa05410` | Hypertrophic cardiomyopathy | 4/99 | 2.10e-04 |
| `KEGG` | `hsa05414` | Dilated cardiomyopathy | 4/105 | 2.10e-04 |
| `RCTM` | `HSA-9855142` | Cellular responses to mechanical stimuli | 5/102 | 4.92e-05 |
| `RCTM` | `HSA-2028269` | Signaling by Hippo | 3/20 | 3.70e-04 |
| `RCTM` | `HSA-3000171` | Non-integrin membrane-ECM interactions | 4/80 | 3.70e-04 |

## Multi-Cohort Clinical, IDH, Grade & Survival Validation (REMBRANDT GSE68848 & Gravendeel GSE16011)

Updated (UTC): `2026-12-29T05:33:48Z` by `src/05b_clinical_validation.py`

### External Cohort Selection, CGGA Maintenance & `GSE108474` QC Rejection
- **CGGA (`https://www.cgga.org.cn/download.jsp`):** Returned **`HTTP/2 503` (Under Maintenance)** on 29 December 2026 (05:10 and 05:19 UTC). Skipped cleanly with zero fabricated data.
- **`GSE108474` expression matrix — REJECTED by positive-control QC:** `GSE108474_REMBRANDT_GeneExpression.txt.gz` (`54,613` probes vs `54,675` on `GPL570`; 62 `AFFX-*` probes absent; SHA-256 `19af98a0f4072bededdda106d7dc9c6dff555279f00da40f228eccd98b75f2f5`) showed severe probe-label corruption/misalignment (e.g., `201665_x_at`=`RPS17` mean `3.96`, `201666_at`=`TIMP1` mean `4.65`, `201983_s_at`=`EGFR` flat `14.64±0.29` while `201981_at`=`PAPPA` showed `9.45±2.49`, `204490_s_at`=`CD44` mean `3.61` vs `204488_at`=`DOLK` `6.94±1.82`). The corrupted expression matrix was deleted and replaced with the official sibling NCI REMBRANDT series **`GSE68848`** (`caArray_fine-00037`), while retaining `GSE108474_REMBRANDT_clinical.data.txt.gz` after confirming **507/507 (100%) exact diagonal concordance** across all `DISEASE_TYPE` and `WHO_GRADE` categories.
- **`GSE68848` positive-control QC PASS (`log2(MAS5 + 1)`):** `GAPDH (212581_x_at)` mean `14.59±0.31`; GBM vs Non-Tumor LFC: `EGFR +2.24`, `TIMP1 +3.42`, `CD44 +2.90`, `VEGFA +2.70`; Pan-Glioma OS log-rank: `TIMP1 p=5.36e-19`, `VEGFA p=1.51e-09`, `CD44 p=3.82e-08`.
- **Layer A — TCGA PanCancer Atlas (Primary Tumors only; `n=667`):** `LGG n=514` (`G2=248`, `G3=264`) + `GBM n=153` (`G4=153`, `7` recurrent excluded). IDH status taken verbatim from official TCGA PanCancer Atlas `SUBTYPE` (`IDH-wt=202`, `IDH-mut=421`). Evaluable OS: Pan-Glioma `n=665`, GBM-only `n=152`.
- **Layer B — CPTAC-GBM (`gbm_cptac_2021`):** `n=97/99` OS-evaluable patients (`62` Deceased, `35` Living; 2 missing `VITAL_STATUS` excluded). Protein BH-FDR computed strictly across `m=16` detected proteins (`PIEZO2`, `TRPV4` excluded).
- **Layer C1 — NCI REMBRANDT (`GSE68848` `caArray_fine-00037`, `GPL570`, `54,675` probes, MAS5 → `log2(x+1)`):** `n=507` unique subjects matched 100% diagonally to `GSE108474_REMBRANDT_clinical.data.txt.gz` (`disease_counts={'GBM': 190, 'ASTROCYTOMA': 139, 'UNKNOWN': 65, 'OLIGODENDROGLIOMA': 59, 'NON_TUMOR': 28, 'NA': 15, 'MIXED': 11}`). Confirmed tumors (`n=464`, excluding `NON_TUMOR=28` and `NA=15`): explicit `WHO_GRADE II=92`, `III=79`, `IV=130` (`I=2`, `GBM=190`). Probe-to-HGNC rule: unambiguous single-gene probes (`///` excluded) matched via Entrez ID; multi-probe genes collapsed by **max mean `log2(intensity+1)`**. Mapped: `18/18` (unmapped: `none`).
- **Layer C2 — Gravendeel (`GSE16011`, `GPL8542`, supplemental Grade + Control cross-check):** `n=284` samples (`{'IV': 159, 'III': 85, 'II': 24, 'Control': 8, 'I': 8}`), exact 1:1 `Entrez_at` mapping (`18/18` genes; missing: `none`). Note: GEO series matrix omits OS survival, so OS is evaluated in NCI REMBRANDT (`GSE68848`) while Grade II–IV & GBM-vs-Control are cross-checked in BOTH REMBRANDT and Gravendeel.

### Table 4: Layer A — TCGA PanCancer Atlas Grade, IDH & Overall Survival (Median Split)

| Axis | Gene | Grade Dir (KW FDR q) | IDH-wt vs mut LFC (Dir, FDR q) | Pan-Glioma HR [95% CI] (LR FDR q) | GBM-only HR [95% CI] (LR p / FDR q) |
| --- | --- | --- | --- | --- | --- |
| Synaptic | `NLGN3` | Down(IV<II) (3.33e-08) | -0.15 (Down(IDH-wt), 0.0016) | 0.63 [0.49-0.81] (0.0006) | 1.00 [0.69-1.43] (0.9897 / 0.9901) |
| Synaptic | `DLG4` | Down(II>III>IV) (9.99e-27) | -0.73 (Down(IDH-wt), 3.57e-25) | 0.43 [0.33-0.56] (3.46e-10) | 1.38 [0.96-1.98] (0.0852 / 0.5491) |
| Synaptic | `GRIA2` | Down(II>III>IV) (8.77e-53) | -1.85 (Down(IDH-wt), 1.10e-50) | 0.20 [0.15-0.27] (1.13e-29) | 0.91 [0.63-1.31] (0.6184 / 0.9276) |
| Synaptic | `HOMER1` | NS (0.9370) | +0.23 (Up(IDH-wt), 0.0353) | 1.16 [0.90-1.49] (0.2610) | 1.27 [0.88-1.83] (0.2028 / 0.7301) |
| Synaptic | `SYN1` | Down(II>III>IV) (1.26e-23) | -1.75 (Down(IDH-wt), 3.30e-21) | 0.43 [0.33-0.56] (3.56e-10) | 1.33 [0.92-1.91] (0.1220 / 0.5491) |
| Synaptic | `GJA1` | NS (0.1676) | +0.74 (Up(IDH-wt), 3.85e-11) | 1.56 [1.21-2.01] (0.0009) | 1.11 [0.77-1.60] (0.5599 / 0.9276) |
| Glymphatic-BBB | `AQP4` | Up(IV>II) (0.0153) | +0.68 (Up(IDH-wt), 8.50e-12) | 1.45 [1.13-1.87] (0.0052) | 0.99 [0.69-1.43] (0.9710 / 0.9901) |
| Glymphatic-BBB | `SNTA1` | Down(II>III>IV) (2.45e-05) | +0.21 (Up(IDH-wt), 0.0032) | 0.90 [0.70-1.16] (0.4141) | 1.11 [0.77-1.60] (0.5702 / 0.9276) |
| Glymphatic-BBB | `DAG1` | Up(II<III<IV) (3.82e-06) | +0.48 (Up(IDH-wt), 1.43e-20) | 1.60 [1.24-2.07] (0.0006) | 1.37 [0.95-1.97] (0.0922 / 0.5491) |
| Glymphatic-BBB | `DMD` | Down(II>III>IV) (0.0001) | +0.25 (Up(IDH-wt), 0.0101) | 0.85 [0.66-1.10] (0.2394) | 0.93 [0.65-1.33] (0.6903 / 0.9558) |
| Glymphatic-BBB | `CLDN5` | Up(II<III<IV) (0.0001) | +0.25 (Up(IDH-wt), 0.0032) | 1.42 [1.10-1.82] (0.0087) | 0.74 [0.51-1.07] (0.1057 / 0.5491) |
| Glymphatic-BBB | `TJP1` | Down(II>III>IV) (2.44e-37) | -0.37 (Down(IDH-wt), 4.40e-14) | 0.42 [0.33-0.55] (1.77e-10) | 0.85 [0.59-1.22] (0.3863 / 0.9276) |
| Mechanobiology | `PIEZO1` | Up(II<III<IV) (1.48e-05) | +0.54 (Up(IDH-wt), 4.51e-12) | 1.76 [1.37-2.28] (2.26e-05) | 1.21 [0.85-1.74] (0.2906 / 0.8718) |
| Mechanobiology | `PIEZO2` | Down(II>III>IV) (5.28e-06) | -0.38 (Down(IDH-wt), 0.0015) | 0.82 [0.63-1.05] (0.1338) | 0.88 [0.61-1.26] (0.4848 / 0.9276) |
| Mechanobiology | `TRPV4` | Up(II<III<IV) (1.73e-28) | +0.92 (Up(IDH-wt), 2.23e-15) | 2.29 [1.76-2.97] (4.71e-10) | 1.15 [0.80-1.65] (0.4413 / 0.9276) |
| Mechanobiology | `YAP1` | Up(II<III<IV) (7.45e-09) | +1.04 (Up(IDH-wt), 2.38e-24) | 2.20 [1.69-2.86] (4.64e-09) | 0.99 [0.69-1.43] (0.9783 / 0.9901) |
| Mechanobiology | `WWTR1` | Up(II<III<IV) (2.24e-26) | +1.54 (Up(IDH-wt), 2.85e-37) | 3.00 [2.29-3.94] (4.81e-16) | 1.00 [0.70-1.43] (0.9901 / 0.9901) |
| Mechanobiology | `ITGB1` | Up(II<III<IV) (2.30e-54) | +0.96 (Up(IDH-wt), 1.83e-42) | 3.82 [2.86-5.09] (1.14e-21) | 0.97 [0.67-1.39] (0.8565 / 0.9901) |

### Table 5: Layer B — CPTAC-GBM mRNA-based vs. Total-Protein-based Overall Survival

| Axis | Gene | mRNA HR [95% CI] (LR p / q) | Prot Status | Prot HR [95% CI] (LR p / q, m=16) | Comparison Flag |
| --- | --- | --- | --- | --- | --- |
| Synaptic | `NLGN3` | 1.05 [0.64-1.73] (0.8458 / 0.9328) | Detected | 0.94 [0.57-1.54] (0.7924 / 0.8452) | BothNS(P:0.94/R:1.05) |
| Synaptic | `DLG4` | 0.95 [0.58-1.56] (0.8335 / 0.9328) | Detected | 1.21 [0.73-1.99] (0.4578 / 0.8139) | BothNS(P:1.21/R:0.95) |
| Synaptic | `GRIA2` | 0.74 [0.45-1.23] (0.2433 / 0.7292) | Detected | 0.88 [0.53-1.45] (0.6115 / 0.8452) | BothNS(P:0.88/R:0.74) |
| Synaptic | `HOMER1` | 0.81 [0.49-1.34] (0.4157 / 0.7636) | Detected | 1.10 [0.67-1.81] (0.7113 / 0.8452) | BothNS(P:1.10/R:0.81) |
| Synaptic | `SYN1` | 0.96 [0.58-1.59] (0.8810 / 0.9328) | Detected | 1.25 [0.76-2.07] (0.3802 / 0.8139) | BothNS(P:1.25/R:0.96) |
| Synaptic | `GJA1` | 1.12 [0.68-1.84] (0.6701 / 0.9328) | Detected | 0.98 [0.59-1.61] (0.9231 / 0.9231) | BothNS(P:0.98/R:1.12) |
| Glymphatic-BBB | `AQP4` | 1.43 [0.87-2.37] (0.1577 / 0.6212) | Detected | 1.21 [0.74-2.00] (0.4521 / 0.8139) | BothNS(P:1.21/R:1.43) |
| Glymphatic-BBB | `SNTA1` | 0.81 [0.49-1.35] (0.4242 / 0.7636) | Detected | 1.07 [0.65-1.77] (0.7839 / 0.8452) | BothNS(P:1.07/R:0.81) |
| Glymphatic-BBB | `DAG1` | 0.85 [0.52-1.41] (0.5334 / 0.8728) | Detected | 1.33 [0.80-2.19] (0.2685 / 0.8139) | BothNS(P:1.33/R:0.85) |
| Glymphatic-BBB | `DMD` | 0.54 [0.32-0.90] (0.0163 / 0.1871) | Detected | 0.65 [0.39-1.07] (0.0893 / 0.4763) | mRNASig_only(HR=0.54) |
| Glymphatic-BBB | `CLDN5` | 1.29 [0.78-2.13] (0.3241 / 0.7292) | Detected | 1.82 [1.03-3.21] (0.0356 / 0.4121) | ProtSig_only(HR=1.82) |
| Glymphatic-BBB | `TJP1` | 0.58 [0.35-0.96] (0.0312 / 0.1871) | Detected | 0.88 [0.53-1.45] (0.6122 / 0.8452) | mRNASig_only(HR=0.58) |
| Mechanobiology | `PIEZO1` | 1.07 [0.65-1.77] (0.7815 / 0.9328) | Detected | 1.28 [0.77-2.12] (0.3354 / 0.8139) | BothNS(P:1.28/R:1.07) |
| Mechanobiology | `PIEZO2` | 0.95 [0.58-1.57] (0.8476 / 0.9328) | Not Detected | Not Detected | Prot_NotDet |
| Mechanobiology | `TRPV4` | 1.77 [1.06-2.94] (0.0266 / 0.1871) | Not Detected | Not Detected | Prot_NotDet |
| Mechanobiology | `YAP1` | 1.00 [0.61-1.65] (0.9823 / 0.9823) | Detected | 0.82 [0.50-1.35] (0.4418 / 0.8139) | BothNS(P:0.82/R:1.00) |
| Mechanobiology | `WWTR1` | 1.31 [0.79-2.16] (0.2918 / 0.7292) | Detected | 0.91 [0.55-1.51] (0.7284 / 0.8452) | BothNS(P:0.91/R:1.31) |
| Mechanobiology | `ITGB1` | 1.42 [0.86-2.34] (0.1726 / 0.6212) | Detected | 1.64 [0.99-2.72] (0.0515 / 0.4121) | BothNS(P:1.64/R:1.42) |

### Table 6: Layer C — External Validation: REMBRANDT (`GSE68848`) & Gravendeel (`GSE16011`)

| Axis | Gene | REM Probe | REM GBM−NT (q) | REM Grade Dir (KW q) | REM Pan-OS HR [95% CI] (LR q) | REM GBM-OS HR [95% CI] (LR p / q) | Grav Grade Dir (KW q) | Grav GBM−Ctrl (p) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Synaptic | `NLGN3` | `219726_at` | -0.11 (0.3639) | Down(II>III>IV) (0.0005) | 0.73 [0.59-0.90] (0.0076) | 0.97 [0.71-1.34] (0.8683 / 0.9587) | Down(II>III>IV) (8.36e-06) | -0.10 (0.3234) |
| Synaptic | `DLG4` | `204592_at` | -1.65 (6.81e-14) | Down(II>III>IV) (0.0011) | 0.74 [0.60-0.92] (0.0107) | 0.78 [0.57-1.08] (0.1326 / 0.3411) | Down(II>III>IV) (0.0029) | -0.74 (7.32e-11) |
| Synaptic | `GRIA2` | `205358_at` | -1.39 (3.95e-12) | Down(II>III>IV) (5.55e-14) | 0.52 [0.42-0.65] (3.40e-08) | 0.83 [0.61-1.14] (0.2506 / 0.5639) | Down(II>III>IV) (8.61e-13) | -2.03 (2.86e-07) |
| Synaptic | `HOMER1` | `213793_s_at` | -1.52 (8.44e-14) | Up(II<III<IV) (0.0149) | 1.09 [0.88-1.34] (0.5635) | 1.04 [0.76-1.42] (0.8219 / 0.9587) | NS (0.7701) | -1.86 (4.69e-09) |
| Synaptic | `SYN1` | `221914_at` | -3.62 (6.81e-14) | Down(II>III>IV) (0.0006) | 0.79 [0.64-0.98] (0.0457) | 0.99 [0.72-1.35] (0.9244 / 0.9587) | Down(II>III>IV) (5.52e-10) | -3.53 (4.15e-10) |
| Synaptic | `GJA1` | `201667_at` | +0.20 (0.4638) | NS (0.3190) | 1.57 [1.26-1.94] (0.0001) | 1.33 [0.97-1.83] (0.0749 / 0.2696) | Down(IV<II) (7.29e-05) | +0.19 (0.4585) |
| Glymphatic-BBB | `AQP4` | `226228_at` | +0.03 (0.8169) | NS (0.1502) | 1.27 [1.02-1.57] (0.0457) | 1.36 [0.98-1.87] (0.0642 / 0.2696) | Down(IV<II) (0.0005) | +0.21 (0.4906) |
| Glymphatic-BBB | `SNTA1` | `203516_at` | -0.58 (0.0002) | NS (0.2654) | 0.95 [0.77-1.17] (0.6635) | 0.96 [0.70-1.31] (0.7864 / 0.9587) | Down(IV<II) (0.0017) | -0.96 (0.0009) |
| Glymphatic-BBB | `DAG1` | `205417_s_at` | +0.77 (9.90e-14) | Up(II<III<IV) (4.41e-05) | 1.89 [1.52-2.34] (3.40e-08) | 1.31 [0.96-1.80] (0.0908 / 0.2723) | Up(II<III<IV) (0.0012) | +1.00 (5.16e-10) |
| Glymphatic-BBB | `DMD` | `203881_s_at` | -0.32 (0.0015) | NS (0.1660) | 1.12 [0.90-1.38] (0.4254) | 0.93 [0.68-1.28] (0.6719 / 0.9587) | NS (0.2766) | -0.30 (0.1124) |
| Glymphatic-BBB | `CLDN5` | `204482_at` | +0.47 (0.0337) | NS (0.3108) | 0.94 [0.76-1.16] (0.6397) | 0.99 [0.72-1.35] (0.9187 / 0.9587) | Down(IV<II) (0.0076) | -0.14 (0.6722) |
| Glymphatic-BBB | `TJP1` | `202011_at` | -0.00 (0.9322) | Down(II>III>IV) (3.32e-12) | 0.74 [0.60-0.92] (0.0107) | 0.94 [0.69-1.29] (0.7116 / 0.9587) | Down(II>III>IV) (7.29e-05) | -0.15 (0.3773) |
| Mechanobiology | `PIEZO1` | `202771_at` | +1.78 (8.44e-14) | Up(II<III<IV) (6.02e-11) | 1.65 [1.33-2.04] (9.83e-06) | 1.45 [1.05-2.01] (0.0219 / 0.2206) | Up(IV>II) (0.0004) | +1.36 (1.81e-05) |
| Mechanobiology | `PIEZO2` | `219602_s_at` | -0.64 (0.0034) | NS (0.7156) | 0.97 [0.78-1.19] (0.7415) | 0.72 [0.52-0.98] (0.0368 / 0.2206) | NS (0.2766) | -2.16 (1.93e-06) |
| Mechanobiology | `TRPV4` | `219516_at` | +0.36 (0.3922) | NS (0.0733) | 1.07 [0.87-1.33] (0.6107) | 1.01 [0.74-1.38] (0.9587 / 0.9587) | NS (0.1914) | -0.20 (0.1073) |
| Mechanobiology | `YAP1` | `224894_at` | +1.15 (1.27e-10) | Up(II<III<IV) (8.61e-05) | 1.67 [1.34-2.07] (9.83e-06) | 1.43 [1.04-1.97] (0.0256 / 0.2206) | Up(IV>II) (4.13e-07) | +1.46 (4.20e-05) |
| Mechanobiology | `WWTR1` | `202133_at` | +2.68 (6.81e-14) | Up(IV>II) (1.52e-11) | 1.73 [1.40-2.15] (2.32e-06) | 1.18 [0.86-1.61] (0.3140 / 0.6280) | Up(II<III<IV) (3.05e-14) | +1.22 (2.60e-07) |
| Mechanobiology | `ITGB1` | `211945_s_at` | +1.29 (9.90e-14) | Up(II<III<IV) (2.34e-20) | 1.69 [1.37-2.10] (4.73e-06) | 1.15 [0.84-1.58] (0.3763 / 0.6774) | NS (0.0767) | +0.03 (0.5120) |
