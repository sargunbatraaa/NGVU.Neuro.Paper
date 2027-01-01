# UALCAN CPTAC-GBM Normal Brain vs. Primary Tumor Summary

Study: **"Multi-Omic Regulatory Decoupling Across the Neuro-Glial-Vascular Interface in Human Glioma"**

Generated (UTC): `2026-12-29T03:20:55Z` by `src/02_fetch_ualcan_cptac.py`

## Extraction Method & Integrity Notes
- **Endpoints queried:** UALCAN Perl CGI endpoints directly (`https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result.pl?genenam=<GENE>&ctype=GBM` and `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result-Phos.pl?genenam=<GENE>&ctype=GBM`).
- **UI note discovered:** UALCAN's `ualcan-res-prot.pl` results table did not display the `PhosphoProtein` button for GBM genes, yet `CPTAC-Result-Phos.pl?genenam=<GENE>&ctype=GBM` directly serves CPTAC-GBM phosphosite Highcharts boxplots and exact Student's t-test p-values.
- **Raw archiving:** Lossless gzip-compressed raw HTTP HTML responses (`.html.gz`) are stored untouched in `data/raw/02_ualcan/` with SHA-256 checksums in `data/DATA_MANIFEST.md`. Because data were extracted directly from CGI HTML/JS rather than browser screenshots, **no** fabricated/re-rendered PNG screenshots were written to `data/raw/02_ualcan/`.
- **Direction rule:** `Up` if `p < 0.05` and `Tumor median Z > Normal median Z`; `Down` if `p < 0.05` and `Tumor median Z < Normal median Z`; `NS` if `p >= 0.05` (two-sided cutoff).
- **Skipped / absent genes:** `PIEZO2` and `TRPV4` were NOT queried (labeled `Not Detected in CPTAC-GBM`). `ITGB1` was verified directly on `CPTAC-Result-Phos.pl` and **was present** in UALCAN (`NP_002202.2:T777`), whereas it was absent from cBioPortal `gbm_cptac_2021_phosphoproteome` (cross-portal pipeline difference).
- **Coverage:** Total-Protein `ctype=GBM`: **`15/16`** detected genes available in UALCAN CPTAC-GBM (`CLDN5` unavailable in `GBM`, checked separately in `GBMex`). Phosphoprotein `ctype=GBM`: **`13/16`** queried genes available (`GRIA2`, `HOMER1`, and `AQP4` unavailable in UALCAN despite being detected in cBioPortal; `79` total isoform-site entries saved in `data/processed/step2_ualcan_cptac_all_phosphosites.csv`, with identical `SYN1` Ia/Ib isoform duplicates collapsed when selecting top 3 unique sites).

## Table 1: CPTAC-GBM Total-Protein (Normal Brain vs. Primary Tumor)

| Axis | Gene | Normal n | Tumor n | Normal Median Z | Tumor Median Z | Delta Z (T−N) | Direction | Exact p-value | Status |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: | --- |
| Synaptic | `NLGN3` | 10 | 99 | 0.283 | 0.000 | -0.283 | Down | 0.0403 | OK |
| Synaptic | `DLG4` | 10 | 99 | 4.050 | -0.043 | -4.093 | Down | 4.50e-61 | OK |
| Synaptic | `GRIA2` | 10 | 99 | 3.360 | -0.019 | -3.379 | Down | 1.17e-43 | OK |
| Synaptic | `HOMER1` | 10 | 99 | 3.523 | -0.033 | -3.556 | Down | 6.44e-46 | OK |
| Synaptic | `SYN1` | 10 | 99 | 2.919 | -0.064 | -2.983 | Down | 3.07e-40 | OK |
| Synaptic | `GJA1` | 10 | 99 | 1.032 | -0.004 | -1.036 | Down | 4.87e-07 | OK |
| Glymphatic-BBB | `AQP4` | 10 | 99 | 1.302 | 0.003 | -1.299 | Down | 5.94e-17 | OK |
| Glymphatic-BBB | `SNTA1` | 10 | 99 | 1.650 | 0.000 | -1.650 | Down | 2.06e-21 | OK |
| Glymphatic-BBB | `DAG1` | 10 | 99 | -0.081 | -0.015 | +0.066 | NS | 0.5683 | OK |
| Glymphatic-BBB | `DMD` | 10 | 99 | 0.295 | 0.006 | -0.289 | NS | 0.2153 | OK |
| Glymphatic-BBB | `CLDN5` | - | - | - | - | - | NA | NA | Not Available in UALCAN CPTAC-GBM |
| Glymphatic-BBB | `TJP1` | 10 | 99 | -0.731 | 0.005 | +0.736 | Up | 2.93e-05 | OK |
| Mechanobiology | `PIEZO1` | 10 | 99 | -0.655 | 0.000 | +0.655 | Up | 0.0007 | OK |
| Mechanobiology | `PIEZO2` | - | - | - | - | - | Not Detected | NA | Not Detected in CPTAC-GBM |
| Mechanobiology | `TRPV4` | - | - | - | - | - | Not Detected | NA | Not Detected in CPTAC-GBM |
| Mechanobiology | `YAP1` | 10 | 99 | -1.270 | 0.021 | +1.291 | Up | 1.69e-06 | OK |
| Mechanobiology | `WWTR1` | 10 | 99 | -1.635 | 0.004 | +1.639 | Up | 5.54e-27 | OK |
| Mechanobiology | `ITGB1` | 10 | 99 | -0.968 | 0.000 | +0.968 | Up | 2.79e-12 | OK |

### Supplemental Extended-Cohort Check (`ctype=GBMex`, NOT pooled with `ctype=GBM`)

| Axis | Gene | Cohort | Normal n | Tumor n | Normal Median Z | Tumor Median Z | Delta Z (T−N) | Direction | Exact p-value |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | ---: |
| Glymphatic-BBB | `CLDN5` | `GBMex` | 18 | 199 | 0.262 | 0.016 | -0.246 | NS | 0.5427 |

> `CLDN5` was quantified in only `81/99` tumors in cBioPortal `gbm_cptac_2021` and is omitted from UALCAN `ctype=GBM` (`Normal n=10, Tumor n=99`); it is present only in the extended `ctype=GBMex` cohort (`Normal n=18, Tumor n=199`).

## Table 2: CPTAC-GBM Phosphoprotein (Top 3 Most Significant Sites per Gene)

| Axis | Gene | Rank | Site (Isoform) | Normal n | Tumor n | Normal Median Z | Tumor Median Z | Direction | Exact p-value | UALCAN Sites / Status |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: | --- | ---: | --- |
| Synaptic | `NLGN3` | 1 | `S608` (`NP_001308205.1`) | 10 | 99 | 0.353 | 0.006 | Down | 0.0018 | OK (1 total sites in UALCAN) |
| Synaptic | `DLG4` | 1 | `Y237` (`NP_001122299.1`) | 10 | 99 | 2.645 | 0.048 | Down | 3.48e-34 | OK (4 total sites in UALCAN) |
| Synaptic | `DLG4` | 2 | `S292` (`NP_001122299.1`) | 10 | 99 | 2.399 | 0.015 | Down | 8.46e-23 | OK (4 total sites in UALCAN) |
| Synaptic | `DLG4` | 3 | `S415` (`NP_001122299.1`) | 10 | 99 | 1.951 | 0.000 | Down | 3.44e-05 | OK (4 total sites in UALCAN) |
| Synaptic | `GRIA2` | - | `Not Available` | - | - | - | - | NA | NA | Not Available in UALCAN CPTAC-GBM |
| Synaptic | `HOMER1` | - | `Not Available` | - | - | - | - | NA | NA | Not Available in UALCAN CPTAC-GBM |
| Synaptic | `SYN1` | 1 | `S275` (`NP_008881.2 / NP_598006.1`) | 10 | 99 | 2.634 | 0.000 | Down | 4.82e-33 | OK (14 unique sites; 28 isoform entries) |
| Synaptic | `SYN1` | 2 | `T241` (`NP_008881.2 / NP_598006.1`) | 10 | 99 | 1.775 | -0.006 | Down | 2.32e-23 | OK (14 unique sites; 28 isoform entries) |
| Synaptic | `SYN1` | 3 | `S350` (`NP_008881.2 / NP_598006.1`) | 10 | 99 | 2.056 | 0.005 | Down | 1.97e-18 | OK (14 unique sites; 28 isoform entries) |
| Synaptic | `GJA1` | 1 | `S255` (`NP_000156.1`) | 10 | 99 | -0.822 | -0.009 | Up | 8.88e-06 | OK (12 total sites in UALCAN) |
| Synaptic | `GJA1` | 2 | `S279S282` (`NP_000156.1`) | 10 | 99 | -0.873 | -0.004 | Up | 0.0017 | OK (12 total sites in UALCAN) |
| Synaptic | `GJA1` | 3 | `S279` (`NP_000156.1`) | 10 | 99 | -0.863 | -0.017 | Up | 0.0033 | OK (12 total sites in UALCAN) |
| Glymphatic-BBB | `AQP4` | - | `Not Available` | - | - | - | - | NA | NA | Not Available in UALCAN CPTAC-GBM |
| Glymphatic-BBB | `SNTA1` | 1 | `S193` (`NP_003089.1`) | 10 | 99 | -0.444 | -0.045 | NS | 0.0531 | OK (4 total sites in UALCAN) |
| Glymphatic-BBB | `SNTA1` | 2 | `S200S201` (`NP_003089.1`) | 10 | 99 | -0.653 | 0.036 | NS | 0.0544 | OK (4 total sites in UALCAN) |
| Glymphatic-BBB | `SNTA1` | 3 | `S189S193` (`NP_003089.1`) | 10 | 99 | 0.103 | 0.000 | NS | 0.5148 | OK (4 total sites in UALCAN) |
| Glymphatic-BBB | `DAG1` | 1 | `T790` (`NP_001159400.2`) | 10 | 99 | 0.001 | 0.000 | NS | 0.3305 | OK (1 total sites in UALCAN) |
| Glymphatic-BBB | `DMD` | 1 | `S3492` (`NP_000100.2`) | 10 | 99 | -0.067 | 0.008 | NS | 0.6364 | OK (1 total sites in UALCAN) |
| Glymphatic-BBB | `CLDN5` | 1 | `T292` (`NP_001124333.1`) | 10 | 99 | -0.297 | 0.056 | NS | 0.0997 | OK (1 total sites in UALCAN) |
| Glymphatic-BBB | `TJP1` | 1 | `S1204` (`XP_011520274.2`) | 10 | 99 | -1.288 | 0.033 | Up | 1.21e-05 | OK (19 total sites in UALCAN) |
| Glymphatic-BBB | `TJP1` | 2 | `S268S271S272` (`XP_011520274.2`) | 10 | 99 | -1.305 | 0.000 | Up | 0.0001 | OK (19 total sites in UALCAN) |
| Glymphatic-BBB | `TJP1` | 3 | `S1005` (`XP_011520274.2`) | 10 | 99 | -1.139 | 0.015 | Up | 0.0002 | OK (19 total sites in UALCAN) |
| Mechanobiology | `PIEZO1` | 1 | `S1391` (`NP_001136336.2`) | 10 | 99 | 0.582 | -0.014 | Down | 0.0114 | OK (3 total sites in UALCAN) |
| Mechanobiology | `PIEZO1` | 2 | `S1646` (`NP_001136336.2`) | 10 | 99 | -0.398 | -0.028 | Up | 0.0162 | OK (3 total sites in UALCAN) |
| Mechanobiology | `PIEZO1` | 3 | `S1621` (`NP_001136336.2`) | 10 | 99 | -0.923 | 0.000 | NS | 0.0648 | OK (3 total sites in UALCAN) |
| Mechanobiology | `PIEZO2` | - | `Not Detected` | - | - | - | - | Not Detected | NA | Not Detected in CPTAC-GBM |
| Mechanobiology | `TRPV4` | - | `Not Detected` | - | - | - | - | Not Detected | NA | Not Detected in CPTAC-GBM |
| Mechanobiology | `YAP1` | 1 | `S61` (`NP_001269026.1`) | 10 | 99 | -1.144 | 0.056 | Up | 0.0003 | OK (3 total sites in UALCAN) |
| Mechanobiology | `YAP1` | 2 | `S251` (`NP_001269026.1`) | 10 | 99 | 0.578 | -0.024 | Down | 0.0026 | OK (3 total sites in UALCAN) |
| Mechanobiology | `YAP1` | 3 | `S329` (`NP_001269026.1`) | 10 | 99 | -0.233 | -0.029 | NS | 0.0750 | OK (3 total sites in UALCAN) |
| Mechanobiology | `WWTR1` | 1 | `S58` (`NP_001161750.1`) | 10 | 99 | -2.105 | 0.068 | Up | 0.0006 | OK (1 total sites in UALCAN) |
| Mechanobiology | `ITGB1` | 1 | `T777` (`NP_002202.2`) | 10 | 99 | -0.781 | -0.037 | Up | 0.0192 | OK (1 total sites in UALCAN) |

> Full table of all extracted UALCAN CPTAC-GBM phosphosites (including exact quartile/whisker Z-values and full-precision p-values) is saved in `data/processed/step2_ualcan_cptac_all_phosphosites.csv`.
