# Normal Brain vs. LGG vs. GBM RNA Baseline & Cross-Omic Concordance

Study: **"Multi-Omic Regulatory Decoupling Across the Neuro-Glial-Vascular Interface in Human Glioma"**

Generated (UTC): `2026-12-29T04:28:32Z` by `src/03_fetch_xena_rna_and_concordance.py`

## Data Source & Tissue Filter Documentation
- **Primary attempt (GEPIA2):** Two direct probes to `http://gepia2.cancer-pku.cn/` PHP backend endpoints returned `HTTP 404` (stopped immediately without looping).
- **Scientific fallback executed:** Official **UCSC Xena Toil** `TCGA TARGET GTEx` (`TcgaTargetGtex_rsem_gene_tpm`, version `2016-09-03`, unit `log2(TPM + 0.001)`, GENCODE v23 `probeMap/gencode.v23.annotation.gene.probemap`) — the exact uniformly re-processed RNA-seq compendium powering GEPIA2.
- **Cohorts (primary tumors only; recurrent excluded — LGG rec=`14`, GBM rec=`13`):**
  - **Primary Normal Brain (`Normal_All`, `n = 1157`):** `GTEx Normal Brain` (`n = 1152`, all 13 brain subregions) + `TCGA-GBM Solid Tissue Normal` (`n = 5`).
  - **Sensitivity Normal Brain (`Normal_Cortex`, `n = 212`):** `GTEx Brain - Cortex` (`n = 105`) + `Brain - Frontal Cortex (Ba9)` (`n = 102`) + `TCGA-GBM Solid Tissue Normal` (`n = 5`), approximating GEPIA2 cortical tissue matching.
  - **TCGA-LGG Primary Tumor (`n = 509`):** `_study == 'TCGA'`, `primary disease or tissue == 'Brain Lower Grade Glioma'`, `_sample_type == 'Primary Tumor'`.
  - **TCGA-GBM Primary Tumor (`n = 153`):** `_study == 'TCGA'`, `primary disease or tissue == 'Glioblastoma Multiforme'`, `_sample_type == 'Primary Tumor'`.
- **Significance rule (GEPIA2-equivalent):** `Up` if `log2FC >= +1.0` AND `BH-FDR q < 0.01` (`m = 18`); `Down` if `log2FC <= -1.0` AND `BH-FDR q < 0.01`; otherwise `NS`. Both `log2(TPM+0.001)` (primary) and `log2(TPM+1)` (GEPIA2-scale reference) fold-changes are reported.

### GTEx Normal Brain Subregions Included (`n = 1,152`)
Brain - Amygdala (`n=69`), Brain - Anterior Cingulate Cortex (Ba24) (`n=83`), Brain - Caudate (Basal Ganglia) (`n=109`), Brain - Cerebellar Hemisphere (`n=97`), Brain - Cerebellum (`n=119`), Brain - Cortex (`n=105`), Brain - Frontal Cortex (Ba9) (`n=102`), Brain - Hippocampus (`n=84`), Brain - Hypothalamus (`n=82`), Brain - Nucleus Accumbens (Basal Ganglia) (`n=104`), Brain - Putamen (Basal Ganglia) (`n=81`), Brain - Spinal Cord (Cervical C-1) (`n=60`), Brain - Substantia Nigra (`n=57`)

## Master Table: Integrated Cross-Omic Concordance (Steps 1–3, All 18 Genes)

| Axis | Gene | RNA Med log2(TPM+0.001) Norm / LGG / GBM | RNA GBM vs Norm log2FC (Dir, FDR q) | RNA LGG vs Norm log2FC (Dir) | RNA GBM vs LGG log2FC (Dir) | CPTAC Mut% / Mut+CNA% (TCGA Mut%) | CPTAC rho (FDR q) | UALCAN Prot ΔZ (Dir, p) | Top UALCAN Phosphosite (Dir, p) | Concordance Flag |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Synaptic | `NLGN3` | 4.22 / 6.01 / 5.57 | +1.35 (Up, 1.54e-46) | +1.80 (Up) | -0.44 (NS) | 1.01% / 1.04% (1.01%) | 0.857 (1.58e-28) | -0.283 (Down, 0.0403) | `S608` (Down, 0.0018) | DISCORDANT RNA vs Prot |
| Synaptic | `DLG4` | 7.33 / 5.85 / 5.25 | -2.07 (Down, 2.37e-44) | -1.47 (Down) | -0.60 (NS) | 1.01% / 1.04% (0.76%) | 0.311 (0.0018) | -4.093 (Down, 4.50e-61) | `Y237` (Down, 3.48e-34) | Concordant; Weak Coupling (rho<0.55) |
| Synaptic | `GRIA2` | 5.24 / 6.04 / 3.83 | -1.41 (Down, 9.40e-26) | +0.80 (NS) | -2.21 (Down) | 1.01% / 1.04% (0.50%) | 0.578 (5.43e-10) | -3.379 (Down, 1.17e-43) | Not Available | Concordant |
| Synaptic | `HOMER1` | 2.29 / 2.41 / 2.08 | -0.20 (NS, 0.8265) | +0.12 (NS) | -0.32 (NS) | 0.00% / 0.00% (1.01%) | 0.523 (3.55e-08) | -3.556 (Down, 6.44e-46) | Not Available | Transcriptomically Masked (RNA NS / Prot Sig); Weak Coupling (rho<0.55); Region-Sensitive (Cortex=Down) |
| Synaptic | `SYN1` | 6.25 / 4.84 / 2.99 | -3.27 (Down, 1.83e-49) | -1.41 (Down) | -1.85 (Down) | 1.01% / 2.08% (1.51%) | 0.826 (3.91e-25) | -2.983 (Down, 3.07e-40) | `S275` (Down, 4.82e-33) | Concordant |
| Synaptic | `GJA1` | 6.35 / 7.52 / 7.44 | +1.09 (Up, 1.69e-23) | +1.17 (Up) | -0.08 (NS) | 0.00% / 1.04% (0.50%) | 0.599 (9.26e-11) | -1.036 (Down, 4.87e-07) | `S255` (Up, 8.88e-06) | DISCORDANT RNA vs Prot; PTM-Decoupled (Prot Down / Phos S255 Up); Region-Sensitive (Cortex=NS) |
| Glymphatic-BBB | `AQP4` | 6.22 / 8.06 / 8.15 | +1.93 (Up, 9.81e-49) | +1.84 (Up) | +0.09 (NS) | 0.00% / 0.00% (0.50%) | 0.718 (1.15e-16) | -1.299 (Down, 5.94e-17) | Not Available | DISCORDANT RNA vs Prot |
| Glymphatic-BBB | `SNTA1` | 5.91 / 5.47 / 5.08 | -0.83 (NS, 4.51e-12) | -0.45 (NS) | -0.38 (NS) | 0.00% / 0.00% (0.25%) | 0.790 (6.78e-22) | -1.650 (Down, 2.06e-21) | `S193` (NS, 0.0531) | Transcriptomically Masked (RNA NS / Prot Sig); Region-Sensitive (Cortex=Down) |
| Glymphatic-BBB | `DAG1` | 3.63 / 5.65 / 5.87 | +2.23 (Up, 8.57e-82) | +2.02 (Up) | +0.22 (NS) | 1.01% / 2.08% (1.01%) | 0.392 (6.79e-05) | +0.066 (NS, 0.5683) | `T790` (NS, 0.3305) | RNA-shifted / Prot NS; Weak Coupling (rho<0.55) |
| Glymphatic-BBB | `DMD` | 2.81 / 3.31 / 2.92 | +0.12 (NS, 0.0522) | +0.51 (NS) | -0.39 (NS) | 2.02% / 2.08% (3.27%) | 0.769 (3.37e-20) | -0.289 (NS, 0.2153) | `S3492` (NS, 0.6364) | Concordant NS |
| Glymphatic-BBB | `CLDN5` | 5.91 / 6.18 / 6.54 | +0.64 (NS, 8.50e-12) | +0.28 (NS) | +0.36 (NS) | 0.00% / 0.00% (0.00%) | 0.387 (0.0004) | Not Available | `T292` (NS, 0.0997) | Weak Coupling (No UALCAN GBM) |
| Glymphatic-BBB | `TJP1` | 4.45 / 5.77 / 5.08 | +0.64 (NS, 4.68e-18) | +1.32 (Up) | -0.68 (NS) | 1.01% / 2.08% (1.26%) | 0.806 (2.63e-23) | +0.736 (Up, 2.93e-05) | `S1204` (Up, 1.21e-05) | Transcriptomically Masked (RNA NS / Prot Sig); Bimodal PTM (Up+Down sites) |
| Mechanobiology | `PIEZO1` | 4.44 / 4.87 / 5.36 | +0.92 (NS, 1.42e-22) | +0.42 (NS) | +0.49 (NS) | 1.01% / 2.08% (0.00%) | 0.572 (8.16e-10) | +0.655 (Up, 0.0007) | `S1391` (Down, 0.0114) | Transcriptomically Masked (RNA NS / Prot Sig); PTM-Decoupled (Prot Up / Phos S1391 Down); Region-Sensitive (Cortex=Up) |
| Mechanobiology | `PIEZO2` | 0.44 / 0.73 / 0.20 | -0.24 (NS, 0.0268) | +0.29 (NS) | -0.53 (NS) | 4.04% / 5.21% (0.76%) | Not Detected | Not Detected | Not Detected | Proteome Not Detected (RNA-only) |
| Mechanobiology | `TRPV4` | -3.17 / -1.94 / -0.83 | +2.34 (Up, 1.74e-70) | +1.23 (Up) | +1.10 (Up) | 0.00% / 2.08% (1.01%) | Not Detected | Not Detected | Not Detected | Proteome Not Detected (RNA-only) |
| Mechanobiology | `YAP1` | 2.50 / 3.56 / 4.30 | +1.81 (Up, 1.60e-37) | +1.06 (Up) | +0.74 (NS) | 0.00% / 0.00% (0.25%) | 0.806 (2.63e-23) | +1.291 (Up, 1.69e-06) | `S61` (Up, 0.0003) | Concordant; Bimodal PTM (Up+Down sites) |
| Mechanobiology | `WWTR1` | 2.58 / 4.02 / 5.35 | +2.77 (Up, 1.57e-73) | +1.44 (Up) | +1.33 (Up) | 0.00% / 1.04% (0.25%) | 0.838 (2.49e-26) | +1.639 (Up, 5.54e-27) | `S58` (Up, 0.0006) | Concordant |
| Mechanobiology | `ITGB1` | 4.48 / 5.63 / 6.64 | +2.16 (Up, 7.84e-73) | +1.15 (Up) | +1.01 (Up) | 0.00% / 0.00% (0.00%) | 0.671 (5.28e-14) | +0.968 (Up, 2.79e-12) | `T777` (Up, 0.0192) | Concordant |

## Sensitivity Check: Cortex-Matched Normal (`n = 212`) & `log2(TPM+1)` Scale

| Axis | Gene | log2FC GBM vs Norm_All [TPM+0.001] | log2FC GBM vs Norm_All [TPM+1] | log2FC GBM vs Cortex [TPM+0.001] (Dir, FDR q) | log2FC LGG vs Cortex [TPM+0.001] (Dir) |
| --- | --- | ---: | ---: | --- | --- |
| Synaptic | `NLGN3` | +1.353 | +1.308 | +1.097 (Up, 1.25e-25) | +1.542 (Up) |
| Synaptic | `DLG4` | -2.073 | -2.045 | -2.398 (Down, 7.78e-51) | -1.800 (Down) |
| Synaptic | `GRIA2` | -1.409 | -1.349 | -2.141 (Down, 7.87e-37) | +0.068 (NS) |
| Synaptic | `HOMER1` | -0.203 | -0.166 | -1.113 (Down, 2.70e-17) | -0.790 (NS) |
| Synaptic | `SYN1` | -3.265 | -3.113 | -4.560 (Down, 6.44e-53) | -2.708 (Down) |
| Synaptic | `GJA1` | +1.091 | +1.082 | +0.845 (NS, 8.57e-13) | +0.925 (NS) |
| Glymphatic-BBB | `AQP4` | +1.926 | +1.912 | +1.833 (Up, 1.17e-33) | +1.745 (Up) |
| Glymphatic-BBB | `SNTA1` | -0.830 | -0.812 | -1.081 (Down, 4.64e-23) | -0.697 (NS) |
| Glymphatic-BBB | `DAG1` | +2.233 | +2.146 | +2.078 (Up, 6.44e-53) | +1.859 (Up) |
| Glymphatic-BBB | `DMD` | +0.116 | +0.102 | +0.016 (NS, 0.7799) | +0.405 (NS) |
| Glymphatic-BBB | `CLDN5` | +0.636 | +0.627 | +0.583 (NS, 3.42e-06) | +0.226 (NS) |
| Glymphatic-BBB | `TJP1` | +0.637 | +0.614 | +0.525 (NS, 2.83e-11) | +1.206 (Up) |
| Mechanobiology | `PIEZO1` | +0.918 | +0.888 | +1.191 (Up, 4.23e-26) | +0.698 (NS) |
| Mechanobiology | `PIEZO2` | -0.242 | -0.135 | -0.299 (NS, 0.0067) | +0.230 (NS) |
| Mechanobiology | `TRPV4` | +2.337 | +0.491 | +2.474 (Up, 6.05e-49) | +1.370 (Up) |
| Mechanobiology | `YAP1` | +1.806 | +1.642 | +1.665 (Up, 2.45e-22) | +0.922 (NS) |
| Mechanobiology | `WWTR1` | +2.773 | +2.585 | +3.111 (Up, 5.13e-53) | +1.778 (Up) |
| Mechanobiology | `ITGB1` | +2.162 | +2.113 | +2.494 (Up, 8.47e-54) | +1.480 (Up) |

## Key Regulatory Decoupling & Transcriptomic Visibility Findings
- **Directional RNA–protein discordance (`DISCORDANT RNA vs Prot`):** `3` gene(s) — `NLGN3`, `GJA1`, `AQP4`.
- **Transcriptomically masked (`RNA NS` / `Prot Sig`):** `4` gene(s) — `HOMER1`, `SNTA1`, `TJP1`, `PIEZO1`.
- **Weak within-tumor mRNA–protein coupling (`Spearman rho < 0.55`):** `4` gene(s) — `DLG4` (`rho=0.311`), `HOMER1` (`rho=0.523`), `DAG1` (`rho=0.392`), `CLDN5` (`rho=0.387`).
- **PTM-decoupled (top phosphosite opposite to total protein):** `2` gene(s) — `GJA1`, `PIEZO1`.
- **Bimodal PTM (significant Up & Down phosphosites within same protein):** `2` gene(s) — `TJP1`, `YAP1`.
- **GTEx brain-region sensitive (`All Brain` vs `Cortex-only` direction change):** `4` gene(s) — `HOMER1`, `GJA1`, `SNTA1`, `PIEZO1`.
- **Proteome Not Detected (RNA-only in CPTAC-GBM):** `2` gene(s) — `PIEZO2`, `TRPV4`.
- **Low-abundance pseudocount caveat (`TRPV4`):** `TRPV4` shows `+2.337` log2FC on `log2(TPM+0.001)` (`-3.17 → -0.83`, sub-TPM median) vs `+0.491` on `log2(TPM+1)`, consistent with its mass-spec non-detection in CPTAC-GBM.

> Note: Full precision statistics (IQRs, `log2(TPM+1)` fold-changes, raw Mann-Whitney U p-values, and BH-FDR q-values for all 5 comparisons) are stored in `data/processed/step3_gepia2_rna_summary.csv`.
