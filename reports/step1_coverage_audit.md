# CPTAC-GBM and TCGA Coverage Summary: 18-Gene NGVU Panel

Study: **"Multi-Omic Regulatory Decoupling Across the Neuro-Glial-Vascular Interface in Human Glioma"**

Generated (UTC): `2026-12-29T03:08:15Z` by `src/01b_coverage_audit.py`

## Cohort Denominators (Audited from cBioPortal Sample Lists)
- **CPTAC-GBM (`gbm_cptac_2021`):** `n = 99` mRNA & total protein (1:1 patient:sample), `n = 99` sequenced (mutations), `n = 96` discrete CNA, `n = 96` complete mutation+CNA (`cnaseq`), `n = 99` phosphoproteome.
- **TCGA-GBM (`gbm_tcga_pan_can_atlas_2018`):** `n = 160` mRNA RSEM, `n = 397` sequenced samples (`390` unique patients) for mutations. Discrete CNA was not retrieved for TCGA.
- **TCGA-LGG (`lgg_tcga_pan_can_atlas_2018`):** `n = 514` mRNA RSEM, `n = 514` sequenced samples for mutations. Discrete CNA was not retrieved for TCGA.

## Key Coverage Summary
- **CPTAC total protein detected:** `16/18` genes (Not Detected: `PIEZO2`, `TRPV4`; `CLDN5` quantified in `81/99` samples).
- **CPTAC phosphoproteome detected:** `15/18` genes across `477` quantified phosphosites (Not Detected: `PIEZO2`, `TRPV4`, `ITGB1`).
- **mRNA–protein Spearman correlation:** BH-FDR computed across `m = 16` testable genes only (`PIEZO2` and `TRPV4` excluded, never imputed as `0`); `16/16` reach FDR `q < 0.05` (`0/16` have negative `rho`).

## 18-Gene Multi-Omic Coverage & mRNA–Protein Coupling Table

| Axis | Gene | Paired CPTAC Patients (mRNA+Prot) | Spearman rho (mRNA vs Prot) | Raw p-value | BH-FDR q-value (m=16) | CPTAC Phosphosites | CPTAC-GBM Mut % (n/99) | CPTAC-GBM Mut+DeepCNA % (n/96) | TCGA-GBM Mut % (n/397)* |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Synaptic | `NLGN3` | 99 | 0.8574 | 9.90e-30 | 1.58e-28 | 2 | 1.01% (1/99) | 1.04% (1/96) | 1.01% (4/397) |
| Synaptic | `DLG4` | 99 | 0.3105 | 0.0018 | 0.0018 | 37 | 1.01% (1/99) | 1.04% (1/96) | 0.76% (3/397) |
| Synaptic | `GRIA2` | 99 | 0.5780 | 3.73e-10 | 5.43e-10 | 3 | 1.01% (1/99) | 1.04% (1/96) | 0.50% (2/397) |
| Synaptic | `HOMER1` | 99 | 0.5226 | 2.89e-08 | 3.55e-08 | 2 | 0.00% (0/99) | 0.00% (0/96) | 1.01% (4/397) |
| Synaptic | `SYN1` | 99 | 0.8258 | 7.33e-26 | 3.91e-25 | 76 | 1.01% (1/99) | 2.08% (2/96) | 1.51% (6/397) |
| Synaptic | `GJA1` | 99 | 0.5990 | 5.79e-11 | 9.26e-11 | 55 | 0.00% (0/99) | 1.04% (1/96) | 0.50% (2/397) |
| Glymphatic-BBB | `AQP4` | 99 | 0.7184 | 5.76e-17 | 1.15e-16 | 57 | 0.00% (0/99) | 0.00% (0/96) | 0.50% (2/397) |
| Glymphatic-BBB | `SNTA1` | 99 | 0.7899 | 2.54e-22 | 6.78e-22 | 16 | 0.00% (0/99) | 0.00% (0/96) | 0.25% (1/397) |
| Glymphatic-BBB | `DAG1` | 99 | 0.3922 | 5.94e-05 | 6.79e-05 | 4 | 1.01% (1/99) | 2.08% (2/96) | 1.01% (4/397) |
| Glymphatic-BBB | `DMD` | 99 | 0.7690 | 1.47e-20 | 3.37e-20 | 14 | 2.02% (2/99) | 2.08% (2/96) | 3.27% (13/397) |
| Glymphatic-BBB | `CLDN5` | 81 | 0.3865 | 0.0004 | 0.0004 | 3 | 0.00% (0/99) | 0.00% (0/96) | 0.00% (0/397) |
| Glymphatic-BBB | `TJP1` | 99 | 0.8059 | 8.23e-24 | 2.63e-23 | 151 | 1.01% (1/99) | 2.08% (2/96) | 1.26% (5/397) |
| Mechanobiology | `PIEZO1` | 99 | 0.5722 | 6.12e-10 | 8.16e-10 | 13 | 1.01% (1/99) | 2.08% (2/96) | 0.00% (0/397) |
| Mechanobiology | `PIEZO2` | 0 (Not Detected) | Not Detected | NA | NA | Not Detected | 4.04% (4/99) | 5.21% (5/96) | 0.76% (3/397) |
| Mechanobiology | `TRPV4` | 0 (Not Detected) | Not Detected | NA | NA | Not Detected | 0.00% (0/99) | 2.08% (2/96) | 1.01% (4/397) |
| Mechanobiology | `YAP1` | 99 | 0.8059 | 8.23e-24 | 2.63e-23 | 27 | 0.00% (0/99) | 0.00% (0/96) | 0.25% (1/397) |
| Mechanobiology | `WWTR1` | 99 | 0.8378 | 3.11e-27 | 2.49e-26 | 17 | 0.00% (0/99) | 1.04% (1/96) | 0.25% (1/397) |
| Mechanobiology | `ITGB1` | 99 | 0.6710 | 2.97e-14 | 5.28e-14 | Not Detected | 0.00% (0/99) | 0.00% (0/96) | 0.00% (0/397) |

## Notes & Methodological Caveats
- **Pairing definition:** Inner join on `(patientId, sampleId)` between non-null `gbm_cptac_2021_mrna_fpkm_uq_18genes.tsv` and non-null `gbm_cptac_2021_protein_quantification_log2_18genes.tsv`. No missing mass-spec value is imputed or replaced with `0`.
- **Correlation metric:** Two-sided Spearman rank correlation (`scipy.stats.spearmanr`) between mRNA FPKM-UQ and mass-spec total protein log2 abundance ratio. Because Spearman rank correlation is invariant to strictly monotonic transforms, `FPKM-UQ` and `log2(FPKM-UQ + 1)` produce identical `rho` and `p`-values.
- **Multiple testing:** Benjamini-Hochberg FDR (`statsmodels.stats.multitest.multipletests(..., method='fdr_bh')`) across `m = 16` detectable genes only.
- **Phosphosites:** Counts reflect distinct `genericAssayStableId` entries in `gbm_cptac_2021_phosphoproteome_18genes.tsv` with at least 1 non-null measurement (all 477 metadata sites matched to exact `GENE_SYMBOL` had ≥1 non-null observation).
- **Somatic alteration definitions:**
  - `CPTAC-GBM Mut %`: Unique samples with ≥1 somatic mutation in `gbm_cptac_2021_mutations` divided by `99` sequenced samples (observed types: 13 Missense, 1 Nonsense).
  - `CPTAC-GBM Mut+DeepCNA %`: Unique samples with ≥1 somatic mutation OR deep copy-number alteration (`|GISTIC| = 2`, i.e., AMP `+2` or HOMDEL `-2`; observed: 4 AMP, 6 HOMDEL across panel) divided by `96` complete `cnaseq` samples.
  - `*TCGA-GBM Mut %`: Unique samples with ≥1 somatic mutation in `gbm_tcga_pan_can_atlas_2018_mutations` divided by `397` sequenced samples (`390` unique patients). **Mutations only** — TCGA discrete CNA was not retrieved. (Observed mutation types: 51 Missense, 9 Nonsense, 2 In-Frame Del, 1 Frame-Shift Del, 1 Splice Region.)
- **Supplemental TCGA-LGG mutation context:** Full per-gene `TCGA-LGG` mutation counts and frequencies (`n = 514` sequenced samples; 42 records across 11 genes in 27/514 samples) are saved in `data/processed/step1_cptac_pairing_summary.csv`.

## Detailed Per-Gene Mutation Breakdown (CPTAC-GBM, TCGA-GBM, TCGA-LGG)

| Axis | Gene | CPTAC Deep CNA (AMP/HOMDEL, n/96) | TCGA-LGG Mut % (n/514) | CPTAC Phospho Obs (Samples) |
| --- | --- | --- | ---: | ---: |
| Synaptic | `NLGN3` | 0/96 (0/0) | 0.78% (4/514) | 145 (99/99) |
| Synaptic | `DLG4` | 1/96 (1/0) | 0.39% (2/514) | 1565 (99/99) |
| Synaptic | `GRIA2` | 0/96 (0/0) | 0.19% (1/514) | 200 (99/99) |
| Synaptic | `HOMER1` | 0/96 (0/0) | 0.00% (0/514) | 26 (21/99) |
| Synaptic | `SYN1` | 1/96 (1/0) | 0.00% (0/514) | 4953 (99/99) |
| Synaptic | `GJA1` | 1/96 (0/1) | 0.58% (3/514) | 3369 (99/99) |
| Glymphatic-BBB | `AQP4` | 0/96 (0/0) | 0.78% (4/514) | 3377 (99/99) |
| Glymphatic-BBB | `SNTA1` | 0/96 (0/0) | 0.00% (0/514) | 800 (99/99) |
| Glymphatic-BBB | `DAG1` | 1/96 (0/1) | 0.39% (2/514) | 184 (97/99) |
| Glymphatic-BBB | `DMD` | 0/96 (0/0) | 1.75% (9/514) | 722 (99/99) |
| Glymphatic-BBB | `CLDN5` | 0/96 (0/0) | 0.00% (0/514) | 153 (99/99) |
| Glymphatic-BBB | `TJP1` | 1/96 (0/1) | 0.97% (5/514) | 7458 (99/99) |
| Mechanobiology | `PIEZO1` | 1/96 (1/0) | 0.00% (0/514) | 785 (99/99) |
| Mechanobiology | `PIEZO2` | 1/96 (0/1) | 0.39% (2/514) | Not Detected |
| Mechanobiology | `TRPV4` | 2/96 (1/1) | 0.19% (1/514) | Not Detected |
| Mechanobiology | `YAP1` | 0/96 (0/0) | 0.00% (0/514) | 1579 (99/99) |
| Mechanobiology | `WWTR1` | 1/96 (0/1) | 0.00% (0/514) | 855 (99/99) |
| Mechanobiology | `ITGB1` | 0/96 (0/0) | 0.19% (1/514) | Not Detected |
