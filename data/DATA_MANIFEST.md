# Data Manifest

Study: **"Multi-Omic Regulatory Decoupling Across the Neuro-Glial-Vascular Interface in Human Glioma"**

Last updated (UTC): `2026-12-29T03:03:00Z`

## Data Handling and Provenance Standards
1. All raw files under `data/raw/` are kept untouched as returned by source APIs (no fabrication, estimation, or simulation).
2. Missing CPTAC mass-spectrometry proteomics or phosphoproteomics values are preserved as empty/`NaN` — **never** replaced with `0`. Absent or unquantified genes are explicitly labeled `Not Detected`.
3. Every API URL, study ID, sample count, date, file size, and SHA-256 checksum is recorded below.

## cBioPortal Public REST API (`https://www.cbioportal.org/api`)

### Studies Fetched

| Study ID | Name | Citation | PMID | Ref Genome | All Samples | Clinical Patients | Clinical Samples |
| --- | --- | --- | --- | --- | ---: | ---: | ---: |
| `gbm_cptac_2021` | Glioblastoma (CPTAC, Cell 2021) | Wang et al. Cell 2021 | 33577785 | `hg19` | 99 | 99 | 99 |
| `lgg_tcga_pan_can_atlas_2018` | Brain Lower Grade Glioma (TCGA, PanCancer Atlas) | TCGA, Cell 2018 | 29625048,29596782,29622463,29617662,29625055,29625050,29617662,30643250,32214244,29625049,29850653,36334560 | `hg19` | 514 | 514 | 514 |
| `gbm_tcga_pan_can_atlas_2018` | Glioblastoma Multiforme (TCGA, PanCancer Atlas) | TCGA, Cell 2018 | 29625048,29596782,29622463,29617662,29625055,29625050,29617662,30643250,32214244,29625049,29850653,36334560 | `hg19` | 592 | 585 | 592 |

### Exact 18-Gene Panel Detection Summary in `gbm_cptac_2021`

> Note: Phosphoproteome metadata scan checked `70330` total entries in `gbm_cptac_2021_phosphoproteome` using exact `genericEntityMetaProperties.GENE_SYMBOL` matching.

| Axis | Gene (HGNC) | Entrez ID | Mutation Records | Discrete CNA Samples | mRNA FPKM-UQ Samples | Total Protein (Mass-Spec Log2) | Phosphoproteome (Mass-Spec Sites) |
| --- | --- | ---: | ---: | --- | --- | --- | --- |
| Axis 1 (Synaptic Hijacking) | `NLGN3` | 54413 | 1 | 96/96 | 99/99 | Detected (99/99) | Detected (2 sites, 145 obs across 99/99 samples) |
| Axis 1 (Synaptic Hijacking) | `DLG4` | 1742 | 2 | 96/96 | 99/99 | Detected (99/99) | Detected (37 sites, 1565 obs across 99/99 samples) |
| Axis 1 (Synaptic Hijacking) | `GRIA2` | 2891 | 1 | 96/96 | 99/99 | Detected (99/99) | Detected (3 sites, 200 obs across 99/99 samples) |
| Axis 1 (Synaptic Hijacking) | `HOMER1` | 9456 | 0 | 96/96 | 99/99 | Detected (99/99) | Detected (2 sites, 26 obs across 21/99 samples) |
| Axis 1 (Synaptic Hijacking) | `SYN1` | 6853 | 1 | 96/96 | 99/99 | Detected (99/99) | Detected (76 sites, 4953 obs across 99/99 samples) |
| Axis 1 (Synaptic Hijacking) | `GJA1` | 2697 | 0 | 96/96 | 99/99 | Detected (99/99) | Detected (55 sites, 3369 obs across 99/99 samples) |
| Axis 2 (Glymphatic & BBB Polarity) | `AQP4` | 361 | 0 | 96/96 | 99/99 | Detected (99/99) | Detected (57 sites, 3377 obs across 99/99 samples) |
| Axis 2 (Glymphatic & BBB Polarity) | `SNTA1` | 6640 | 0 | 96/96 | 99/99 | Detected (99/99) | Detected (16 sites, 800 obs across 99/99 samples) |
| Axis 2 (Glymphatic & BBB Polarity) | `DAG1` | 1605 | 1 | 96/96 | 99/99 | Detected (99/99) | Detected (4 sites, 184 obs across 97/99 samples) |
| Axis 2 (Glymphatic & BBB Polarity) | `DMD` | 1756 | 2 | 96/96 | 99/99 | Detected (99/99) | Detected (14 sites, 722 obs across 99/99 samples) |
| Axis 2 (Glymphatic & BBB Polarity) | `CLDN5` | 7122 | 0 | 96/96 | 99/99 | Detected (81/99) | Detected (3 sites, 153 obs across 99/99 samples) |
| Axis 2 (Glymphatic & BBB Polarity) | `TJP1` | 7082 | 1 | 96/96 | 99/99 | Detected (99/99) | Detected (151 sites, 7458 obs across 99/99 samples) |
| Axis 3 (Mechanobiology) | `PIEZO1` | 9780 | 1 | 96/96 | 99/99 | Detected (99/99) | Detected (13 sites, 785 obs across 99/99 samples) |
| Axis 3 (Mechanobiology) | `PIEZO2` | 63895 | 4 | 96/96 | 99/99 | Not Detected | Not Detected |
| Axis 3 (Mechanobiology) | `TRPV4` | 59341 | 0 | 96/96 | 99/99 | Not Detected | Not Detected |
| Axis 3 (Mechanobiology) | `YAP1` | 10413 | 0 | 96/96 | 99/99 | Detected (99/99) | Detected (27 sites, 1579 obs across 99/99 samples) |
| Axis 3 (Mechanobiology) | `WWTR1` | 25937 | 0 | 96/96 | 99/99 | Detected (99/99) | Detected (17 sites, 855 obs across 99/99 samples) |
| Axis 3 (Mechanobiology) | `ITGB1` | 3688 | 0 | 96/96 | 99/99 | Detected (99/99) | Not Detected |

### Downloaded Files & Provenance Log

| Date (UTC) | Study ID | Dataset | Method | API URL | Sample Count | File Path | Rows | Size (bytes) | SHA-256 | Notes |
| --- | --- | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| `2026-12-29` | `global` | 18-gene panel HGNC-to-Entrez mapping | `POST` | `https://www.cbioportal.org/api/genes/fetch?geneIdType=HUGO_GENE_SYMBOL` | - | `data/raw/01_cbioportal/gene_panel_cbioportal_ids.tsv` | 18 | 1026 | `92c230dbf319eab4…` | Payload: geneIdType=HUGO_GENE_SYMBOL, 18 symbols (NLGN3, DLG4, GRIA2, HOMER1, SYN1, GJA1, AQP4, SNTA1, DAG1, DMD, CLDN5, TJP1, PIEZO1, PIEZO2, TRPV4, YAP1, WWTR1, ITGB1) |
| `2026-12-29` | `gbm_cptac_2021` | Study metadata | `GET` | `https://www.cbioportal.org/api/studies/gbm_cptac_2021` | 99 | `data/raw/01_cbioportal/gbm_cptac_2021_study_metadata.json` | 1 | 1029 | `7541b24d645f0b43…` | Name: Glioblastoma (CPTAC, Cell 2021); PMID: 33577785; Citation: Wang et al. Cell 2021 |
| `2026-12-29` | `gbm_cptac_2021` | Clinical attributes dictionary | `GET` | `https://www.cbioportal.org/api/studies/gbm_cptac_2021/clinical-attributes` | 99 | `data/raw/01_cbioportal/gbm_cptac_2021_clinical_attributes.tsv` | 34 | 3187 | `6535cf7933ebb833…` | 34 attribute definitions |
| `2026-12-29` | `gbm_cptac_2021` | Clinical data (PATIENT, pivoted wide untouched) | `GET` | `https://www.cbioportal.org/api/studies/gbm_cptac_2021/clinical-data?clinicalDataType=PATIENT&projection=DETAILED&pageSize=100000&pageNumber=0` | 99 patients | `data/raw/01_cbioportal/gbm_cptac_2021_clinical_patient.tsv` | 99 | 22132 | `683b0bfbb16bd04c…` | From 1900 raw key-value records; no imputation or filtering |
| `2026-12-29` | `gbm_cptac_2021` | Clinical data (SAMPLE, pivoted wide untouched) | `GET` | `https://www.cbioportal.org/api/studies/gbm_cptac_2021/clinical-data?clinicalDataType=SAMPLE&projection=DETAILED&pageSize=100000&pageNumber=0` | 99 samples | `data/raw/01_cbioportal/gbm_cptac_2021_clinical_sample.tsv` | 99 | 13037 | `4686d360945f7487…` | From 947 raw key-value records; no imputation or filtering |
| `2026-12-29` | `lgg_tcga_pan_can_atlas_2018` | Study metadata | `GET` | `https://www.cbioportal.org/api/studies/lgg_tcga_pan_can_atlas_2018` | 514 | `data/raw/01_cbioportal/lgg_tcga_pan_can_atlas_2018_study_metadata.json` | 1 | 3422 | `0004a5592bd2591c…` | Name: Brain Lower Grade Glioma (TCGA, PanCancer Atlas); PMID: 29625048,29596782,29622463,29617662,29625055,29625050,29617662,30643250,32214244,29625049,29850653,36334560; Citation: TCGA, Cell 2018 |
| `2026-12-29` | `lgg_tcga_pan_can_atlas_2018` | Clinical attributes dictionary | `GET` | `https://www.cbioportal.org/api/studies/lgg_tcga_pan_can_atlas_2018/clinical-attributes` | 514 | `data/raw/01_cbioportal/lgg_tcga_pan_can_atlas_2018_clinical_attributes.tsv` | 60 | 10647 | `78b1b5cd1cf13584…` | 60 attribute definitions |
| `2026-12-29` | `lgg_tcga_pan_can_atlas_2018` | Clinical data (PATIENT, pivoted wide untouched) | `GET` | `https://www.cbioportal.org/api/studies/lgg_tcga_pan_can_atlas_2018/clinical-data?clinicalDataType=PATIENT&projection=DETAILED&pageSize=100000&pageNumber=0` | 514 patients | `data/raw/01_cbioportal/lgg_tcga_pan_can_atlas_2018_clinical_patient.tsv` | 514 | 161865 | `dfcb4c7ed203cc30…` | From 16325 raw key-value records; no imputation or filtering |
| `2026-12-29` | `lgg_tcga_pan_can_atlas_2018` | Clinical data (SAMPLE, pivoted wide untouched) | `GET` | `https://www.cbioportal.org/api/studies/lgg_tcga_pan_can_atlas_2018/clinical-data?clinicalDataType=SAMPLE&projection=DETAILED&pageSize=100000&pageNumber=0` | 514 samples | `data/raw/01_cbioportal/lgg_tcga_pan_can_atlas_2018_clinical_sample.tsv` | 514 | 97508 | `4c0c48287e8b3a41…` | From 9729 raw key-value records; no imputation or filtering |
| `2026-12-29` | `gbm_tcga_pan_can_atlas_2018` | Study metadata | `GET` | `https://www.cbioportal.org/api/studies/gbm_tcga_pan_can_atlas_2018` | 592 | `data/raw/01_cbioportal/gbm_tcga_pan_can_atlas_2018_study_metadata.json` | 1 | 3420 | `8d61cc78b1261f4b…` | Name: Glioblastoma Multiforme (TCGA, PanCancer Atlas); PMID: 29625048,29596782,29622463,29617662,29625055,29625050,29617662,30643250,32214244,29625049,29850653,36334560; Citation: TCGA, Cell 2018 |
| `2026-12-29` | `gbm_tcga_pan_can_atlas_2018` | Clinical attributes dictionary | `GET` | `https://www.cbioportal.org/api/studies/gbm_tcga_pan_can_atlas_2018/clinical-attributes` | 592 | `data/raw/01_cbioportal/gbm_tcga_pan_can_atlas_2018_clinical_attributes.tsv` | 60 | 10647 | `12f2250d3bd2d153…` | 60 attribute definitions |
| `2026-12-29` | `gbm_tcga_pan_can_atlas_2018` | Clinical data (PATIENT, pivoted wide untouched) | `GET` | `https://www.cbioportal.org/api/studies/gbm_tcga_pan_can_atlas_2018/clinical-data?clinicalDataType=PATIENT&projection=DETAILED&pageSize=100000&pageNumber=0` | 585 patients | `data/raw/01_cbioportal/gbm_tcga_pan_can_atlas_2018_clinical_patient.tsv` | 585 | 129795 | `741cd71f50a58117…` | From 11233 raw key-value records; no imputation or filtering |
| `2026-12-29` | `gbm_tcga_pan_can_atlas_2018` | Clinical data (SAMPLE, pivoted wide untouched) | `GET` | `https://www.cbioportal.org/api/studies/gbm_tcga_pan_can_atlas_2018/clinical-data?clinicalDataType=SAMPLE&projection=DETAILED&pageSize=100000&pageNumber=0` | 592 samples | `data/raw/01_cbioportal/gbm_tcga_pan_can_atlas_2018_clinical_sample.tsv` | 592 | 122475 | `81761f3b574a5a1e…` | From 8397 raw key-value records; no imputation or filtering |
| `2026-12-29` | `gbm_cptac_2021` | Molecular profiles metadata | `GET` | `https://www.cbioportal.org/api/studies/gbm_cptac_2021/molecular-profiles` | 99 | `data/raw/01_cbioportal/gbm_cptac_2021_molecular_profiles.json` | 18 | 7362 | `e135c6748bb5ec82…` | 18 profiles in study |
| `2026-12-29` | `gbm_cptac_2021` | Mutations (gbm_cptac_2021_mutations) | `POST` | `https://www.cbioportal.org/api/molecular-profiles/gbm_cptac_2021_mutations/mutations/fetch?projection=DETAILED` | 99 sequenced samples (12 mutated) | `data/raw/01_cbioportal/gbm_cptac_2021_mutations_18genes.tsv` | 14 | 4116 | `622121611edc6af9…` | sampleListId=gbm_cptac_2021_sequenced; 18 entrezGeneIds; 14 mutation records |
| `2026-12-29` | `gbm_cptac_2021` | Discrete CNA (gbm_cptac_2021_gistic, eventType=ALL) | `POST` | `https://www.cbioportal.org/api/molecular-profiles/gbm_cptac_2021_gistic/discrete-copy-number/fetch?discreteCopyNumberEventType=ALL&projection=DETAILED` | 96 CNA samples | `data/raw/01_cbioportal/gbm_cptac_2021_discrete_cna_18genes.tsv` | 1728 | 235111 | `dd906bfef23086ce…` | sampleListId=gbm_cptac_2021_cna; 18 entrezGeneIds; 18/18 genes returned |
| `2026-12-29` | `gbm_cptac_2021` | mRNA expression FPKM-UQ (gbm_cptac_2021_mrna) | `POST` | `https://www.cbioportal.org/api/molecular-profiles/gbm_cptac_2021_mrna/molecular-data/fetch?projection=DETAILED` | 99 in list (99 with records) | `data/raw/01_cbioportal/gbm_cptac_2021_mrna_fpkm_uq_18genes.tsv` | 1782 | 250940 | `54518a5e50df21dc…` | sampleListId=gbm_cptac_2021_rna_seq_mrna; 18 entrezGeneIds; 18/18 genes with non-null values; missing left empty/NaN (never 0) |
| `2026-12-29` | `gbm_cptac_2021` | mRNA expression z-scores all samples (gbm_cptac_2021_mrna_seq_fpkm_all_sample_Zscores) | `POST` | `https://www.cbioportal.org/api/molecular-profiles/gbm_cptac_2021_mrna_seq_fpkm_all_sample_Zscores/molecular-data/fetch?projection=DETAILED` | 99 in list (99 with records) | `data/raw/01_cbioportal/gbm_cptac_2021_mrna_zscores_all_18genes.tsv` | 1782 | 298153 | `5e88cd50e2c9fecb…` | sampleListId=gbm_cptac_2021_rna_seq_mrna; 18 entrezGeneIds; 18/18 genes with non-null values; missing left empty/NaN (never 0) |
| `2026-12-29` | `gbm_cptac_2021` | Mass-spec total protein abundance log2 ratio (gbm_cptac_2021_protein_quantification) | `POST` | `https://www.cbioportal.org/api/molecular-profiles/gbm_cptac_2021_protein_quantification/molecular-data/fetch?projection=DETAILED` | 99 in list (99 with records) | `data/raw/01_cbioportal/gbm_cptac_2021_protein_quantification_log2_18genes.tsv` | 1566 | 244545 | `afc001a545b4e465…` | sampleListId=gbm_cptac_2021_protein_quantification; 18 entrezGeneIds; 16/18 genes with non-null values; missing left empty/NaN (never 0) |
| `2026-12-29` | `gbm_cptac_2021` | Mass-spec total protein abundance z-scores (gbm_cptac_2021_protein_quantification_zscores) | `POST` | `https://www.cbioportal.org/api/molecular-profiles/gbm_cptac_2021_protein_quantification_zscores/molecular-data/fetch?projection=DETAILED` | 99 in list (99 with records) | `data/raw/01_cbioportal/gbm_cptac_2021_protein_quantification_zscores_18genes.tsv` | 1566 | 258634 | `b0e03d20ee7ae1d4…` | sampleListId=gbm_cptac_2021_protein_quantification; 18 entrezGeneIds; 16/18 genes with non-null values; missing left empty/NaN (never 0) |
| `2026-12-29` | `gbm_cptac_2021` | Phosphoproteome metadata filtered to 18 genes (exact GENE_SYMBOL match) | `GET` | `https://www.cbioportal.org/api/generic-assay-meta/gbm_cptac_2021_phosphoproteome?projection=DETAILED` | 99 in list | `data/raw/01_cbioportal/gbm_cptac_2021_phosphoproteome_meta_18genes.tsv` | 477 | 61790 | `bf431cb0164451d8…` | Scanned 70330 total phosphosites; matched 477 sites across 15/18 genes |
| `2026-12-29` | `gbm_cptac_2021` | Phosphoprotein abundance ratio (gbm_cptac_2021_phosphoproteome) | `POST` | `https://www.cbioportal.org/api/generic_assay_data/gbm_cptac_2021_phosphoproteome/fetch?projection=DETAILED` | 99 in list (99 with records) | `data/raw/01_cbioportal/gbm_cptac_2021_phosphoproteome_18genes.tsv` | 26171 | 5270571 | `cce1e05b98e79949…` | sampleListId=gbm_cptac_2021_phosphoprotein_quantification; 477 stableIds in 5 batch(es); missing left empty/NaN (never 0) |

## Full SHA-256 Checksums

- `92c230dbf319eab4c91de533c99e03ba3425caacaa1e984fdf706597d5fb26ca`  `data/raw/01_cbioportal/gene_panel_cbioportal_ids.tsv`
- `7541b24d645f0b43bbe3a989d6722b62d30656d4b5f7628c383d13d8f37aff30`  `data/raw/01_cbioportal/gbm_cptac_2021_study_metadata.json`
- `6535cf7933ebb833f0d08a7e8ba8998ac04d37cb41ecaf3b00e7f63947d84c01`  `data/raw/01_cbioportal/gbm_cptac_2021_clinical_attributes.tsv`
- `683b0bfbb16bd04c8570325bfb1cadbc458748be2c9c85154bfa27d4e37aa894`  `data/raw/01_cbioportal/gbm_cptac_2021_clinical_patient.tsv`
- `4686d360945f748782b5bcba34e226046e49ddbcd03091e6639f67388aaae4c4`  `data/raw/01_cbioportal/gbm_cptac_2021_clinical_sample.tsv`
- `0004a5592bd2591c8a3e6fba386a02387520d29da52e652b06e61a3c012ef4d3`  `data/raw/01_cbioportal/lgg_tcga_pan_can_atlas_2018_study_metadata.json`
- `78b1b5cd1cf13584149256bdb3ac9603579584cc8857807536a56a4e0fe4f1ca`  `data/raw/01_cbioportal/lgg_tcga_pan_can_atlas_2018_clinical_attributes.tsv`
- `dfcb4c7ed203cc3056a537dc66c83570c92a4b8a5214465593bcc05b1904c789`  `data/raw/01_cbioportal/lgg_tcga_pan_can_atlas_2018_clinical_patient.tsv`
- `4c0c48287e8b3a4135dccd86c642a43f6e78e3982ac3dfc4bb78e427823b7faa`  `data/raw/01_cbioportal/lgg_tcga_pan_can_atlas_2018_clinical_sample.tsv`
- `8d61cc78b1261f4b811a898cc128f39297ab9346689f6e92f68c29c2f64a515a`  `data/raw/01_cbioportal/gbm_tcga_pan_can_atlas_2018_study_metadata.json`
- `12f2250d3bd2d1532eeeec84195735c6a018f96fde5db510d42ca8b1e411c921`  `data/raw/01_cbioportal/gbm_tcga_pan_can_atlas_2018_clinical_attributes.tsv`
- `741cd71f50a58117a76e50d48072bff0dc2427b41f1773a559117e84e320e5bf`  `data/raw/01_cbioportal/gbm_tcga_pan_can_atlas_2018_clinical_patient.tsv`
- `81761f3b574a5a1ec1fa5880ff507e61d5cf5cec67993e5afb889fed0b2a7ec9`  `data/raw/01_cbioportal/gbm_tcga_pan_can_atlas_2018_clinical_sample.tsv`
- `e135c6748bb5ec825fa25a4236e4d42b23b26327d8accdc661bb7122571f8828`  `data/raw/01_cbioportal/gbm_cptac_2021_molecular_profiles.json`
- `622121611edc6af990c5d83b41250a1eecf825ba2cabf9fc7f620981a34ff37e`  `data/raw/01_cbioportal/gbm_cptac_2021_mutations_18genes.tsv`
- `dd906bfef23086ceccf67eaabbdf495a0994aa99a7dd83ead0986c7a38acec47`  `data/raw/01_cbioportal/gbm_cptac_2021_discrete_cna_18genes.tsv`
- `54518a5e50df21dcfd7b01ac386d76e939337dc84041a148219d7d9028680959`  `data/raw/01_cbioportal/gbm_cptac_2021_mrna_fpkm_uq_18genes.tsv`
- `5e88cd50e2c9fecbba8f64f3c3e1aa5e09e27af2ea1447cfca821e9438b26fc0`  `data/raw/01_cbioportal/gbm_cptac_2021_mrna_zscores_all_18genes.tsv`
- `afc001a545b4e465425d4359226f8f269c83e55547a6ab42d17e4a095ca03129`  `data/raw/01_cbioportal/gbm_cptac_2021_protein_quantification_log2_18genes.tsv`
- `b0e03d20ee7ae1d4c4a75c6e36adbe11964eb1f8fac89e84cb53a0bce84cb7c7`  `data/raw/01_cbioportal/gbm_cptac_2021_protein_quantification_zscores_18genes.tsv`
- `bf431cb0164451d825e715479ee08291e41cb556d7d3fc166fe93b111cac56f5`  `data/raw/01_cbioportal/gbm_cptac_2021_phosphoproteome_meta_18genes.tsv`
- `cce1e05b98e799499f033ef9fb809f3d6aef8e4845fa4ccd6eb720213e0581be`  `data/raw/01_cbioportal/gbm_cptac_2021_phosphoproteome_18genes.tsv`

## TCGA PanCancer Atlas Molecular Fetch (cBioPortal REST API)

Added (UTC): `2026-12-29T03:07:12Z`

> Note: Fetched mRNA expression (RSEM batch-normalized + all-sample z-scores) and somatic mutations (MAF) for the exact 18-gene panel from `lgg_tcga_pan_can_atlas_2018` and `gbm_tcga_pan_can_atlas_2018`, plus exact sample-list IDs across all 3 studies. TCGA discrete CNA was **not** retrieved.

| Date (UTC) | Study ID | Dataset | Method | API URL | Sample Count | File Path | Rows | Size (bytes) | SHA-256 | Notes |
| --- | --- | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| `2026-12-29` | `global` | Sample-list IDs for exact denominators (CPTAC-GBM, TCGA-LGG, TCGA-GBM) | `GET` | `https://www.cbioportal.org/api/sample-lists/{sampleListId}/sample-ids` | CPTAC seq=99; LGG seq=514; GBM seq=397 | `data/raw/01_cbioportal/cbioportal_sample_lists_audit.json` | 3 | 142154 | `4578b68c34db31b8…` | 17 sample lists across 3 studies saved verbatim for reproducible denominators |
| `2026-12-29` | `lgg_tcga_pan_can_atlas_2018` | Molecular profiles metadata | `GET` | `https://www.cbioportal.org/api/studies/lgg_tcga_pan_can_atlas_2018/molecular-profiles` | 514 all | `data/raw/01_cbioportal/lgg_tcga_pan_can_atlas_2018_molecular_profiles.json` | 13 | 6130 | `fb3c47a0108c2d61…` | 13 profiles in study |
| `2026-12-29` | `lgg_tcga_pan_can_atlas_2018` | mRNA expression RSEM batch-normalized (lgg_tcga_pan_can_atlas_2018_rna_seq_v2_mrna) | `POST` | `https://www.cbioportal.org/api/molecular-profiles/lgg_tcga_pan_can_atlas_2018_rna_seq_v2_mrna/molecular-data/fetch?projection=DETAILED` | 514 in list (514 with records) | `data/raw/01_cbioportal/lgg_tcga_pan_can_atlas_2018_mrna_rsem_18genes.tsv` | 9252 | 2162797 | `fef8ee3e0caef909…` | sampleListId=lgg_tcga_pan_can_atlas_2018_rna_seq_v2_mrna; 18 entrezGeneIds; 18/18 genes with non-null values; missing left empty/NaN |
| `2026-12-29` | `lgg_tcga_pan_can_atlas_2018` | mRNA expression z-scores all samples (lgg_tcga_pan_can_atlas_2018_rna_seq_v2_mrna_median_all_sample_Zscores) | `POST` | `https://www.cbioportal.org/api/molecular-profiles/lgg_tcga_pan_can_atlas_2018_rna_seq_v2_mrna_median_all_sample_Zscores/molecular-data/fetch?projection=DETAILED` | 514 in list (514 with records) | `data/raw/01_cbioportal/lgg_tcga_pan_can_atlas_2018_mrna_zscores_all_18genes.tsv` | 9252 | 2398846 | `5b958c8bd1e58bbe…` | sampleListId=lgg_tcga_pan_can_atlas_2018_rna_seq_v2_mrna; 18 entrezGeneIds; 18/18 genes with non-null values; missing left empty/NaN |
| `2026-12-29` | `lgg_tcga_pan_can_atlas_2018` | Mutations (lgg_tcga_pan_can_atlas_2018_mutations) | `POST` | `https://www.cbioportal.org/api/molecular-profiles/lgg_tcga_pan_can_atlas_2018_mutations/mutations/fetch?projection=DETAILED` | 514 sequenced samples (27 mutated) | `data/raw/01_cbioportal/lgg_tcga_pan_can_atlas_2018_mutations_18genes.tsv` | 42 | 15068 | `002317c347eea41c…` | sampleListId=lgg_tcga_pan_can_atlas_2018_sequenced; 18 entrezGeneIds; 42 mutation records across 11 genes |
| `2026-12-29` | `gbm_tcga_pan_can_atlas_2018` | Molecular profiles metadata | `GET` | `https://www.cbioportal.org/api/studies/gbm_tcga_pan_can_atlas_2018/molecular-profiles` | 592 all | `data/raw/01_cbioportal/gbm_tcga_pan_can_atlas_2018_molecular_profiles.json` | 13 | 6118 | `26029f09d946a359…` | 13 profiles in study |
| `2026-12-29` | `gbm_tcga_pan_can_atlas_2018` | mRNA expression RSEM batch-normalized (gbm_tcga_pan_can_atlas_2018_rna_seq_v2_mrna) | `POST` | `https://www.cbioportal.org/api/molecular-profiles/gbm_tcga_pan_can_atlas_2018_rna_seq_v2_mrna/molecular-data/fetch?projection=DETAILED` | 160 in list (160 with records) | `data/raw/01_cbioportal/gbm_tcga_pan_can_atlas_2018_mrna_rsem_18genes.tsv` | 2880 | 673398 | `2896af0066865866…` | sampleListId=gbm_tcga_pan_can_atlas_2018_rna_seq_v2_mrna; 18 entrezGeneIds; 18/18 genes with non-null values; missing left empty/NaN |
| `2026-12-29` | `gbm_tcga_pan_can_atlas_2018` | mRNA expression z-scores all samples (gbm_tcga_pan_can_atlas_2018_rna_seq_v2_mrna_median_all_sample_Zscores) | `POST` | `https://www.cbioportal.org/api/molecular-profiles/gbm_tcga_pan_can_atlas_2018_rna_seq_v2_mrna_median_all_sample_Zscores/molecular-data/fetch?projection=DETAILED` | 160 in list (160 with records) | `data/raw/01_cbioportal/gbm_tcga_pan_can_atlas_2018_mrna_zscores_all_18genes.tsv` | 2880 | 746736 | `d4c1c603a93b0963…` | sampleListId=gbm_tcga_pan_can_atlas_2018_rna_seq_v2_mrna; 18 entrezGeneIds; 18/18 genes with non-null values; missing left empty/NaN |
| `2026-12-29` | `gbm_tcga_pan_can_atlas_2018` | Mutations (gbm_tcga_pan_can_atlas_2018_mutations) | `POST` | `https://www.cbioportal.org/api/molecular-profiles/gbm_tcga_pan_can_atlas_2018_mutations/mutations/fetch?projection=DETAILED` | 397 sequenced samples (37 mutated) | `data/raw/01_cbioportal/gbm_tcga_pan_can_atlas_2018_mutations_18genes.tsv` | 64 | 22867 | `b7ec180e1055aa82…` | sampleListId=gbm_tcga_pan_can_atlas_2018_sequenced; 18 entrezGeneIds; 64 mutation records across 15 genes |

### Full SHA-256 Checksums (TCGA Molecular)

- `4578b68c34db31b890c9d391e3e77a318f5f956419447f312ac13ad3e2a75db1`  `data/raw/01_cbioportal/cbioportal_sample_lists_audit.json`
- `fb3c47a0108c2d6101f38bdc4d8f65c9d2c4f3b6db1ffff0471adf58784c8378`  `data/raw/01_cbioportal/lgg_tcga_pan_can_atlas_2018_molecular_profiles.json`
- `fef8ee3e0caef909d682f121d4094810667cd5d7a1ce4ccc35b0d1418fbc6d2a`  `data/raw/01_cbioportal/lgg_tcga_pan_can_atlas_2018_mrna_rsem_18genes.tsv`
- `5b958c8bd1e58bbe4f7d14357a7415c9bf23c6005d36a2560ff36d45093679dd`  `data/raw/01_cbioportal/lgg_tcga_pan_can_atlas_2018_mrna_zscores_all_18genes.tsv`
- `002317c347eea41c7f2b68c5bd156511b7975426755473232cc7a4b2b883ee01`  `data/raw/01_cbioportal/lgg_tcga_pan_can_atlas_2018_mutations_18genes.tsv`
- `26029f09d946a359fdeb9a611deeb308e79b8ef3ee06a9d6eabe9b380cf24e22`  `data/raw/01_cbioportal/gbm_tcga_pan_can_atlas_2018_molecular_profiles.json`
- `2896af0066865866cc12dfa356b666ffc3768077ee8cfc0d6eada9bac42de8c7`  `data/raw/01_cbioportal/gbm_tcga_pan_can_atlas_2018_mrna_rsem_18genes.tsv`
- `d4c1c603a93b096346878b125e77f046e97ecdaecbef366af5d6b8366ff548f2`  `data/raw/01_cbioportal/gbm_tcga_pan_can_atlas_2018_mrna_zscores_all_18genes.tsv`
- `b7ec180e1055aa827c5cad63b4b68125872774117190aacbaaddef513dede06c`  `data/raw/01_cbioportal/gbm_tcga_pan_can_atlas_2018_mutations_18genes.tsv`

## UALCAN CPTAC-GBM Normal vs. Tumor Proteomics & Phosphoproteomics

Added (UTC): `2026-12-29T03:20:55Z`

> Note: `PIEZO2` and `TRPV4` were skipped (Not Detected in CPTAC-GBM). All raw UALCAN CGI HTML responses are stored losslessly as `.html.gz` in `data/raw/02_ualcan/`. `GBMex` (extended cohort) was queried **only** as a supplemental check for `CLDN5` because `CLDN5` is absent in UALCAN `ctype=GBM`.

| Date (UTC) | Study / Cohort | Dataset | Method | URL | Sample Count | File Path | Parsed Rows | Gzip Size (bytes) | SHA-256 | Notes |
| --- | --- | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | NLGN3 Total-Protein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result.pl?genenam=NLGN3&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/NLGN3_GBM_total_protein.html.gz` | 1 | 14171 | `ceaa2b0e595415fb…` | Status: OK; uncompressed HTML=356474 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | NLGN3 Phosphoprotein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result-Phos.pl?genenam=NLGN3&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/NLGN3_GBM_phosphoprotein.html.gz` | 1 | 13567 | `4265b0eb862f17dc…` | Status: OK; uncompressed HTML=334283 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | DLG4 Total-Protein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result.pl?genenam=DLG4&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/DLG4_GBM_total_protein.html.gz` | 1 | 14446 | `6679e89e89fd93b9…` | Status: OK; uncompressed HTML=358246 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | DLG4 Phosphoprotein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result-Phos.pl?genenam=DLG4&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/DLG4_GBM_phosphoprotein.html.gz` | 4 | 26950 | `6ece8498ed1b8810…` | Status: OK; uncompressed HTML=667602 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | GRIA2 Total-Protein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result.pl?genenam=GRIA2&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/GRIA2_GBM_total_protein.html.gz` | 1 | 14485 | `2ece97d1217e6173…` | Status: OK; uncompressed HTML=358434 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | GRIA2 Phosphoprotein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result-Phos.pl?genenam=GRIA2&ctype=GBM` | N/A | `data/raw/02_ualcan/GRIA2_GBM_phosphoprotein.html.gz` | 0 | 7437 | `9e541491153e170c…` | Status: Not Available in UALCAN CPTAC-GBM; uncompressed HTML=224379 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | HOMER1 Total-Protein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result.pl?genenam=HOMER1&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/HOMER1_GBM_total_protein.html.gz` | 1 | 14392 | `ea0a8de7acf64c47…` | Status: OK; uncompressed HTML=357254 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | HOMER1 Phosphoprotein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result-Phos.pl?genenam=HOMER1&ctype=GBM` | N/A | `data/raw/02_ualcan/HOMER1_GBM_phosphoprotein.html.gz` | 0 | 7439 | `e0b1166983f10da8…` | Status: Not Available in UALCAN CPTAC-GBM; uncompressed HTML=224395 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | SYN1 Total-Protein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result.pl?genenam=SYN1&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/SYN1_GBM_total_protein.html.gz` | 1 | 14373 | `a331c3f62e0410c5…` | Status: OK; uncompressed HTML=356712 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | SYN1 Phosphoprotein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result-Phos.pl?genenam=SYN1&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/SYN1_GBM_phosphoprotein.html.gz` | 28 | 127544 | `1ebe5f90f88afd7a…` | Status: OK; uncompressed HTML=3295105 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | GJA1 Total-Protein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result.pl?genenam=GJA1&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/GJA1_GBM_total_protein.html.gz` | 1 | 14373 | `16a5ebbcb50d7c82…` | Status: OK; uncompressed HTML=357991 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | GJA1 Phosphoprotein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result-Phos.pl?genenam=GJA1&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/GJA1_GBM_phosphoprotein.html.gz` | 12 | 59888 | `195cd1e32eb3356d…` | Status: OK; uncompressed HTML=1544830 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | AQP4 Total-Protein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result.pl?genenam=AQP4&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/AQP4_GBM_total_protein.html.gz` | 1 | 14337 | `1a78a4e81201a71d…` | Status: OK; uncompressed HTML=356660 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | AQP4 Phosphoprotein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result-Phos.pl?genenam=AQP4&ctype=GBM` | N/A | `data/raw/02_ualcan/AQP4_GBM_phosphoprotein.html.gz` | 0 | 7435 | `30478704f8873e41…` | Status: Not Available in UALCAN CPTAC-GBM; uncompressed HTML=224363 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | SNTA1 Total-Protein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result.pl?genenam=SNTA1&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/SNTA1_GBM_total_protein.html.gz` | 1 | 14383 | `52f289960d22be03…` | Status: OK; uncompressed HTML=356998 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | SNTA1 Phosphoprotein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result-Phos.pl?genenam=SNTA1&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/SNTA1_GBM_phosphoprotein.html.gz` | 4 | 26164 | `ec96e4ac3d572012…` | Status: OK; uncompressed HTML=663075 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | DAG1 Total-Protein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result.pl?genenam=DAG1&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/DAG1_GBM_total_protein.html.gz` | 1 | 14133 | `118669bf40abb845…` | Status: OK; uncompressed HTML=356201 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | DAG1 Phosphoprotein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result-Phos.pl?genenam=DAG1&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/DAG1_GBM_phosphoprotein.html.gz` | 1 | 13531 | `1f821d2881c39828…` | Status: OK; uncompressed HTML=333903 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | DMD Total-Protein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result.pl?genenam=DMD&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/DMD_GBM_total_protein.html.gz` | 1 | 14071 | `2b99cfedc5321deb…` | Status: OK; uncompressed HTML=355785 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | DMD Phosphoprotein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result-Phos.pl?genenam=DMD&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/DMD_GBM_phosphoprotein.html.gz` | 1 | 13474 | `671074d524738267…` | Status: OK; uncompressed HTML=333412 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | CLDN5 Total-Protein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result.pl?genenam=CLDN5&ctype=GBM` | N/A | `data/raw/02_ualcan/CLDN5_GBM_total_protein.html.gz` | 0 | 7738 | `f1f603c809f3a7fc…` | Status: Not Available in UALCAN CPTAC-GBM; uncompressed HTML=239025 B |
| `2026-12-29` | `UALCAN_CPTAC_GBMex` | CLDN5 Total-Protein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result.pl?genenam=CLDN5&ctype=GBMex` | Normal n=18, Tumor n=199 | `data/raw/02_ualcan/CLDN5_GBMex_total_protein_supplemental.html.gz` | 1 | 11485 | `45abfb68d477a1f2…` | Status: OK; uncompressed HTML=283045 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | CLDN5 Phosphoprotein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result-Phos.pl?genenam=CLDN5&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/CLDN5_GBM_phosphoprotein.html.gz` | 1 | 13541 | `9b212dd7643d21d3…` | Status: OK; uncompressed HTML=332589 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | TJP1 Total-Protein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result.pl?genenam=TJP1&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/TJP1_GBM_total_protein.html.gz` | 1 | 14209 | `536373f68ba7216d…` | Status: OK; uncompressed HTML=356443 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | TJP1 Phosphoprotein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result-Phos.pl?genenam=TJP1&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/TJP1_GBM_phosphoprotein.html.gz` | 19 | 88055 | `c67b1ab4ff2eda36…` | Status: OK; uncompressed HTML=2315595 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | PIEZO1 Total-Protein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result.pl?genenam=PIEZO1&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/PIEZO1_GBM_total_protein.html.gz` | 1 | 14239 | `3163b87b61ba761a…` | Status: OK; uncompressed HTML=357005 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | PIEZO1 Phosphoprotein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result-Phos.pl?genenam=PIEZO1&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/PIEZO1_GBM_phosphoprotein.html.gz` | 3 | 22129 | `c549569eb95a48a6…` | Status: OK; uncompressed HTML=555180 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | YAP1 Total-Protein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result.pl?genenam=YAP1&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/YAP1_GBM_total_protein.html.gz` | 1 | 14354 | `e0606cec4ac04a27…` | Status: OK; uncompressed HTML=356779 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | YAP1 Phosphoprotein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result-Phos.pl?genenam=YAP1&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/YAP1_GBM_phosphoprotein.html.gz` | 3 | 22076 | `e26db1637580b86d…` | Status: OK; uncompressed HTML=554178 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | WWTR1 Total-Protein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result.pl?genenam=WWTR1&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/WWTR1_GBM_total_protein.html.gz` | 1 | 14361 | `d73d68ccc72f8c78…` | Status: OK; uncompressed HTML=357030 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | WWTR1 Phosphoprotein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result-Phos.pl?genenam=WWTR1&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/WWTR1_GBM_phosphoprotein.html.gz` | 1 | 13553 | `9ccf1c3576b5bb57…` | Status: OK; uncompressed HTML=334320 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | ITGB1 Total-Protein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result.pl?genenam=ITGB1&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/ITGB1_GBM_total_protein.html.gz` | 1 | 14415 | `1336ea8cbfde2632…` | Status: OK; uncompressed HTML=358424 B |
| `2026-12-29` | `UALCAN_CPTAC_GBM` | ITGB1 Phosphoprotein | `GET` | `https://ualcan.path.uab.edu/cgi-bin/CPTAC-Result-Phos.pl?genenam=ITGB1&ctype=GBM` | Normal n=10, Tumor n=99 | `data/raw/02_ualcan/ITGB1_GBM_phosphoprotein.html.gz` | 1 | 13579 | `6b5b742fecfb3149…` | Status: OK; uncompressed HTML=334366 B |

### Full SHA-256 Checksums (UALCAN)

- `ceaa2b0e595415fb48d1091543b1b963dfc3f2f5391d50d856fdee1020297888`  `data/raw/02_ualcan/NLGN3_GBM_total_protein.html.gz`
- `4265b0eb862f17dcb2bcae21d6b94bf1be44b83515b259909cf5daaadf28428f`  `data/raw/02_ualcan/NLGN3_GBM_phosphoprotein.html.gz`
- `6679e89e89fd93b94bd0da102ba89809ee3a5fc8a3d09325854e88bf4238a61e`  `data/raw/02_ualcan/DLG4_GBM_total_protein.html.gz`
- `6ece8498ed1b8810b4e6c1564e283bcd3ebea6a6f0cf01da234aca500310e8e7`  `data/raw/02_ualcan/DLG4_GBM_phosphoprotein.html.gz`
- `2ece97d1217e6173b0ec53bb62cb7cab080fef18ad6933a1061e1d29a971e5b1`  `data/raw/02_ualcan/GRIA2_GBM_total_protein.html.gz`
- `9e541491153e170c82dfac8ed0c2688781f3a452249d1c9324cb18475b2cc227`  `data/raw/02_ualcan/GRIA2_GBM_phosphoprotein.html.gz`
- `ea0a8de7acf64c476b88a7a101906f330e05ddf8c74a16a2af42e10c02009390`  `data/raw/02_ualcan/HOMER1_GBM_total_protein.html.gz`
- `e0b1166983f10da8725542f414332ba4072480e81656b25d96ec640cffd3756a`  `data/raw/02_ualcan/HOMER1_GBM_phosphoprotein.html.gz`
- `a331c3f62e0410c54c9aba850fe3113daf50e22674965b6dd5d2de553f9639e0`  `data/raw/02_ualcan/SYN1_GBM_total_protein.html.gz`
- `1ebe5f90f88afd7a9c84ec88ecd693ae6be8928a6e71cd47f365318d0426602b`  `data/raw/02_ualcan/SYN1_GBM_phosphoprotein.html.gz`
- `16a5ebbcb50d7c826684389e1a9ef7ba3c3ae95e14c44ca91c1461402cb8c685`  `data/raw/02_ualcan/GJA1_GBM_total_protein.html.gz`
- `195cd1e32eb3356d4337ef264fed936f4b7d93175b5c9f7907ed46b5bda30da4`  `data/raw/02_ualcan/GJA1_GBM_phosphoprotein.html.gz`
- `1a78a4e81201a71daa9adce3fbbd357ab12e87f8a78758f2657e5b6d4f68ec76`  `data/raw/02_ualcan/AQP4_GBM_total_protein.html.gz`
- `30478704f8873e41d20c0441799f4539fcb22dd6d2c9a1fb797f583a72777537`  `data/raw/02_ualcan/AQP4_GBM_phosphoprotein.html.gz`
- `52f289960d22be036747bf7052d1e4d274c9e4d7d65bac131e22fcd660a66818`  `data/raw/02_ualcan/SNTA1_GBM_total_protein.html.gz`
- `ec96e4ac3d5720127cba6a0d0f74bd725a73d8d425c887b428ae1229451d6c45`  `data/raw/02_ualcan/SNTA1_GBM_phosphoprotein.html.gz`
- `118669bf40abb845fa9e08ca7657e814aac793da802c96ce51de91c9650228ab`  `data/raw/02_ualcan/DAG1_GBM_total_protein.html.gz`
- `1f821d2881c398284db24e638410513daa05c9f762e6f6bb42ace41c18d0a194`  `data/raw/02_ualcan/DAG1_GBM_phosphoprotein.html.gz`
- `2b99cfedc5321debf47e24c368ffbd5a348d331e521bed3c9559cb93c2ca432e`  `data/raw/02_ualcan/DMD_GBM_total_protein.html.gz`
- `671074d52473826739782ff33ea0a7deef4a2c8b5d06861f9fd5e223cadb276a`  `data/raw/02_ualcan/DMD_GBM_phosphoprotein.html.gz`
- `f1f603c809f3a7fcb8b82b296eda890396b52b7c8184e7e79084ae187b1a2358`  `data/raw/02_ualcan/CLDN5_GBM_total_protein.html.gz`
- `45abfb68d477a1f2a62ec9c213cabb994aa98d3be159e976f63fc31df088c03e`  `data/raw/02_ualcan/CLDN5_GBMex_total_protein_supplemental.html.gz`
- `9b212dd7643d21d37111cd82cb31edd28bed073d9a5f12fd3e26ac9d1d9136de`  `data/raw/02_ualcan/CLDN5_GBM_phosphoprotein.html.gz`
- `536373f68ba7216d2f5869d79d32454e75db0db8a158a6b1ad1eaf0b23e78113`  `data/raw/02_ualcan/TJP1_GBM_total_protein.html.gz`
- `c67b1ab4ff2eda36efd6bb5496943f6a2af3264d32aa31ac704db630170db106`  `data/raw/02_ualcan/TJP1_GBM_phosphoprotein.html.gz`
- `3163b87b61ba761a1f089a45691abb1cc3a69f258abb0874afc9ade1e7575eba`  `data/raw/02_ualcan/PIEZO1_GBM_total_protein.html.gz`
- `c549569eb95a48a65d97d8b7e790a82483900764c44035ff76a977db2155a312`  `data/raw/02_ualcan/PIEZO1_GBM_phosphoprotein.html.gz`
- `e0606cec4ac04a2767229014cde33a4c722a505b4cf1feefc76f93673cd9ed72`  `data/raw/02_ualcan/YAP1_GBM_total_protein.html.gz`
- `e26db1637580b86d8bc8ed22cd43029b17896a9b0bd93fb8083e750554d4a7df`  `data/raw/02_ualcan/YAP1_GBM_phosphoprotein.html.gz`
- `d73d68ccc72f8c786400d5ab5d1707f7c6a43a1d51ef443c86aab5aa53ff5b8c`  `data/raw/02_ualcan/WWTR1_GBM_total_protein.html.gz`
- `9ccf1c3576b5bb57f5136760177e7fc229a269b54d5dea072c2d1d9784cb4a11`  `data/raw/02_ualcan/WWTR1_GBM_phosphoprotein.html.gz`
- `1336ea8cbfde26321b5b26487c213b82676ca2e40d79ef8a1916366a493cd0be`  `data/raw/02_ualcan/ITGB1_GBM_total_protein.html.gz`
- `6b5b742fecfb3149ce5d44048dfdde47d9773cc9beb19571fc1f6ddc5183b16d`  `data/raw/02_ualcan/ITGB1_GBM_phosphoprotein.html.gz`

## UCSC Xena Toil RNA Baseline (TCGA TARGET GTEx)

Added (UTC): `2026-12-29T04:28:32Z`

> **Fallback note:** GEPIA2 direct PHP probes returned `HTTP 404` (2 probes, stopped without looping). Switched to UCSC Xena Toil `TcgaTargetGtex_rsem_gene_tpm` (exact dataset behind GEPIA2; `log2(TPM+0.001)`). Tissue filter: GTEx `_primary_site == 'Brain'` across 13 subregions (`n = 1152`) + TCGA-GBM `Solid Tissue Normal` (`n = 5`) vs. TCGA-LGG `Primary Tumor` (`n = 509`) vs. TCGA-GBM `Primary Tumor` (`n = 153`).

| Date (UTC) | Source | Dataset | Method | URL | Sample Count | File Path | Rows | Size (bytes) | SHA-256 | Notes |
| --- | --- | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| `2026-12-29` | `XENA_TOIL_TCGA_TARGET_GTEX` | TcgaTargetGTEX_phenotype.txt.gz (raw untouched) | `GET` | `https://toil.xenahubs.net/download/TcgaTargetGTEX_phenotype.txt.gz` | 19131 total samples | `data/raw/03_gepia2/TcgaTargetGTEX_phenotype.txt.gz` | 19131 | 135753 | `ba4d4461cff0fe5e…` | TCGA=10535, GTEX=7862, TARGET=734; version 2016-09-15; latin-1 encoded |
| `2026-12-29` | `XENA_TOIL_TCGA_TARGET_GTEX` | GENCODE v23 gene probemap (raw untouched) | `GET` | `https://toil.xenahubs.net/download/probeMap/gencode.v23.annotation.gene.probemap` | - | `data/raw/03_gepia2/gencode.v23.annotation.gene.probemap` | 60498 | 3244244 | `6783ea58791ae876…` | Maps HGNC gene symbols to Ensembl GENCODE v23 probe IDs for TcgaTargetGtex_rsem_gene_tpm |
| `2026-12-29` | `XENA_TOIL_TCGA_TARGET_GTEX` | 18-gene HGNC to GENCODE v23 probe mapping | `DERIVED_FROM_PROBEMAP` | `https://toil.xenahubs.net/download/probeMap/gencode.v23.annotation.gene.probemap` | - | `data/raw/03_gepia2/xena_18gene_probe_mapping.tsv` | 18 | 1189 | `d536cf6eed18d20a…` | Exact 1:1 mapping for all 18 NGVU panel genes |
| `2026-12-29` | `XENA_TOIL_TCGA_TARGET_GTEX` | TcgaTargetGtex_rsem_gene_tpm (18 genes, brain cohorts, log2(TPM+0.001)) | `POST (xenaPython)` | `https://toil.xenahubs.net/data/` | Normal=1157 (GTEx=1152+TCGA=5), LGG=509, GBM=153 | `data/raw/03_gepia2/TcgaTargetGtex_rsem_gene_tpm_18genes_brain.tsv` | 1819 | 376356 | `cc7e2153d7cf16d3…` | Unit: log2(tpm+0.001); version 2016-09-03; Primary Tumors only (excluded LGG rec=14, GBM rec=13, missing-TPM=0); Cortex+TCGA Normal n=212 |

### Full SHA-256 Checksums (UCSC Xena Toil)

- `ba4d4461cff0fe5e91cc3e58f793aa47ff3c5d6fbf77d65ccff5a07231aaf2db`  `data/raw/03_gepia2/TcgaTargetGTEX_phenotype.txt.gz`
- `6783ea58791ae876efb697889a042cc7be8e32e40fc01191c622ef25d9416931`  `data/raw/03_gepia2/gencode.v23.annotation.gene.probemap`
- `d536cf6eed18d20ada969eef4ae61b8dbbe1226f61bc623bebd7391863b7ac23`  `data/raw/03_gepia2/xena_18gene_probe_mapping.tsv`
- `cc7e2153d7cf16d36d2b4242c6d495d36c8f7c460f6c0d62aa8cd9a82b1e175c`  `data/raw/03_gepia2/TcgaTargetGtex_rsem_gene_tpm_18genes_brain.tsv`

## Single-Cell GBM Deconvolution (TISCH2)

Added (UTC): `2026-12-29T04:47:13Z`

> Note: Raw TISCH2 HDF5 archives (`*.h5`, >25 MB) are excluded from Git via `.gitignore` and checksummed below; metadata TSVs and the compact extracted 18-gene cell-type matrix are tracked in `data/raw/04_tisch2/`. Normalization verified empirically as `ln(CP10K + 1)` (`median sum(expm1) = 10,000.0`).

| Date (UTC) | Dataset | File | Git Status | URL | Dimensions | Size (bytes) | SHA-256 | Notes |
| --- | --- | --- | --- | --- | --- | ---: | --- | --- |
| `2026-12-29` | `Glioma_GSE138794` | `data/raw/04_tisch2/Glioma_GSE138794_CellMetainfo_table.tsv` | tracked | `http://tisch.comp-genomics.org/static/data/Glioma_GSE138794/Glioma_GSE138794_CellMetainfo_table.tsv` | 18458 cells | 2518786 | `613d391d940fd222…` | TISCH2 cell-type annotations |
| `2026-12-29` | `Glioma_GSE138794` | `data/raw/04_tisch2/Glioma_GSE138794_expression.h5` | gitignored (>25MB) | `http://tisch.comp-genomics.org/static/data/Glioma_GSE138794/Glioma_GSE138794_expression.h5` | 16156g × 18458c | 354140780 | `1126290208c46299…` | ln(CP10K+1); missing=['TRPV4'] |
| `2026-12-29` | `Glioma_GSE84465` | `data/raw/04_tisch2/Glioma_GSE84465_CellMetainfo_table.tsv` | tracked | `http://tisch.comp-genomics.org/static/data/Glioma_GSE84465/Glioma_GSE84465_CellMetainfo_table.tsv` | 3533 cells | 543374 | `cbb5ce015f6f5a65…` | TISCH2 cell-type annotations |
| `2026-12-29` | `Glioma_GSE84465` | `data/raw/04_tisch2/Glioma_GSE84465_expression.h5` | gitignored (>25MB) | `http://tisch.comp-genomics.org/static/data/Glioma_GSE84465/Glioma_GSE84465_expression.h5` | 16283g × 3533c | 75031338 | `0cc4c0045e1940a6…` | ln(CP10K+1); missing=none |
| `2026-12-29` | `Glioma_GSE131928_10X` | `data/raw/04_tisch2/Glioma_GSE131928_10X_CellMetainfo_table.tsv` | tracked | `http://tisch.comp-genomics.org/static/data/Glioma_GSE131928_10X/Glioma_GSE131928_10X_CellMetainfo_table.tsv` | 13558 cells | 1796316 | `6c504768d41ca5e4…` | TISCH2 cell-type annotations |
| `2026-12-29` | `Glioma_GSE131928_10X` | `data/raw/04_tisch2/Glioma_GSE131928_10X_expression.h5` | gitignored (>25MB) | `http://tisch.comp-genomics.org/static/data/Glioma_GSE131928_10X/Glioma_GSE131928_10X_expression.h5` | 19453g × 13558c | 286675842 | `0f2963bd9bb2d9e8…` | ln(CP10K+1); missing=none |
| `2026-12-29` | `TISCH2_3cohorts_extracted` | `data/raw/04_tisch2/tisch2_3cohorts_18genes_celltype_matrix.tsv` | tracked | `derived_from_3_h5_above` | 18 genes × 3 cohorts | 38773 | `58da4c33e0f88955…` | Exact cell-type mean/median/pct ln(CP10K+1); TRPV4 labeled Not in Matrix in GSE138794 |

### Full SHA-256 Checksums (TISCH2)

- `613d391d940fd222dce3973f9a03b5e3c474fc7e308e635262b3ec3189b3368f`  `data/raw/04_tisch2/Glioma_GSE138794_CellMetainfo_table.tsv` (tracked)
- `1126290208c46299e5b91368bfd45b67af839d73f8efe18f06ee5231bade4700`  `data/raw/04_tisch2/Glioma_GSE138794_expression.h5` (gitignored (>25MB))
- `cbb5ce015f6f5a654bc467871e8a8524a80016922e64324889cbb9c478b0a89d`  `data/raw/04_tisch2/Glioma_GSE84465_CellMetainfo_table.tsv` (tracked)
- `0cc4c0045e1940a614386ec7b0a9475c26765300c5777e91aac3e4c8482914d7`  `data/raw/04_tisch2/Glioma_GSE84465_expression.h5` (gitignored (>25MB))
- `6c504768d41ca5e4794cca2be9efed338cda32608a28fe44822b9a8cbd3542ad`  `data/raw/04_tisch2/Glioma_GSE131928_10X_CellMetainfo_table.tsv` (tracked)
- `0f2963bd9bb2d9e8a1a2a3b847c99b4f814a5820a2a101342a74271e827665d6`  `data/raw/04_tisch2/Glioma_GSE131928_10X_expression.h5` (gitignored (>25MB))
- `58da4c33e0f88955e6351372975dfc193841210478851ac709c95050e96ca0c3`  `data/raw/04_tisch2/tisch2_3cohorts_18genes_celltype_matrix.tsv` (tracked)

## STRING v12.5 PPI Network & CGGA Status

Added (UTC): `2026-12-29T05:13:12Z`

> **Part B (CGGA) status:** `https://www.cgga.org.cn/download.jsp` returned `HTTP/2 503` (`Under Maintenance`, `retry-after: 600`) on 2 probes; paused cleanly without fabricating data.

| Date (UTC) | Source | Dataset | Method | URL | File Path | Rows | Size (bytes) | SHA-256 | Notes |
| --- | --- | --- | --- | --- | --- | ---: | ---: | --- | --- |
| `2026-12-29` | `STRING` | STRING version metadata | `GET` | `https://string-db.org/api/json/version` | `data/raw/05_string/string_version.json` | 1 | 84 | `2ccaf342a8fbcf2d…` | version=12.5 |
| `2026-12-29` | `STRING` | STRING v12.5 ID mapping | `POST` | `https://string-db.org/api/tsv/get_string_ids` | `data/raw/05_string/string_ids_18genes.tsv` | 17 | 9607 | `01dd4f8d61f50abe…` | species=9606; 17/18 resolved; unmapped=['AQP4'] |
| `2026-12-29` | `STRING` | STRING v12.5 PPI interactions (score>=700) | `POST` | `https://string-db.org/api/tsv/network` | `data/raw/05_string/string_interactions_700.tsv` | 17 | 1643 | `c7565ba1dfdbeffc…` | species=9606; required_score=700; 17 mapped nodes |
| `2026-12-29` | `STRING` | STRING v12.5 PPI enrichment (score>=700) | `POST` | `https://string-db.org/api/json/ppi_enrichment` | `data/raw/05_string/string_ppi_enrichment.json` | 1 | 167 | `52e80695598c204a…` | {"number_of_nodes": 17, "number_of_edges": 17, "average_node_degree": 2.0, "local_clustering_coefficient": 0.345, "expected_number_of_edges": 1, "p_value": 1.23e-14} |
| `2026-12-29` | `STRING` | STRING v12.5 functional enrichment (all categories) | `POST` | `https://string-db.org/api/tsv/enrichment` | `data/raw/05_string/string_enrichment_all.tsv` | 415 | 97344 | `1011ada362defc07…` | categories={'Process': 101, 'PMID': 100, 'Component': 56, 'COMPARTMENTS': 36, 'HPO': 22, 'RCTM': 20, 'WikiPathways': 17, 'KEGG': 12, 'Keyword': 12, 'InterPro': 9, 'Function': 9, 'TISSUES': 8, 'DISEASES': 5, 'NetworkNeighborAL': 3, 'Hallmark': 3, 'SMART': 1, 'Pfam': 1} |
| `2026-12-29` | `STRING` | STRING v12.5 network SVG (score>=700) | `POST` | `https://string-db.org/api/svg/network` | `data/raw/05_string/string_network_700.svg` | - | 635571 | `189472bec19c56ee…` | network_flavor=confidence; 17 mapped nodes |
| `2026-12-29` | `STRING` | STRING v12.5 network PNG (score>=700) | `POST` | `https://string-db.org/api/highres_image/network` | `data/raw/05_string/string_network_700.png` | - | 467517 | `7567237b9c27aca0…` | network_flavor=confidence; 17 mapped nodes |
| `2026-12-29` | `STRING` | STRING v11.5 archival ID mapping (18/18 incl. AQP4) | `POST` | `https://version-11-5.string-db.org/api/tsv/get_string_ids` | `data/raw/05_string/string_v11_5_ids_18genes.tsv` | 18 | 9294 | `ddadc3e2e0b7ec14…` | Archival check for unmapped ['AQP4'] |
| `2026-12-29` | `STRING` | STRING v11.5 archival PPI (score>=700, 18/18 incl. AQP4) | `POST` | `https://version-11-5.string-db.org/api/tsv/network` | `data/raw/05_string/string_v11_5_interactions_700.tsv` | 46 | 4245 | `5f36bceea8ffec5c…` | Archival cross-check only; kept separate from v12.5 |
| `2026-12-29` | `STRING` | STRING v11.5 archival PPI enrichment (score>=700) | `POST` | `https://version-11-5.string-db.org/api/json/ppi_enrichment` | `data/raw/05_string/string_v11_5_ppi_enrichment.json` | 1 | 163 | `3bd5702f9b209d89…` | {"number_of_nodes": 18, "number_of_edges": 23, "average_node_degree": 2.56, "local_clustering_coefficient": 0.613, "expected_number_of_edges": 2, "p_value": 0.0} |

### Full SHA-256 Checksums (STRING)

- `2ccaf342a8fbcf2db550da164579b675cf3e615c039eaa59c3b67b3448bafa5c`  `data/raw/05_string/string_version.json`
- `01dd4f8d61f50abe2b41984aa0f4768ad1171b20eea7c7019a349e178b13b637`  `data/raw/05_string/string_ids_18genes.tsv`
- `c7565ba1dfdbeffc8d1b70c0671ee03789448524f3741350e2f73e97b8ea47bf`  `data/raw/05_string/string_interactions_700.tsv`
- `52e80695598c204a6a8dbedd4b8278fcb710b70ae7f8c48815bb8112d94fba79`  `data/raw/05_string/string_ppi_enrichment.json`
- `1011ada362defc073663374964d5b25e8e9ec7879eecb67f694e831c98dbc40c`  `data/raw/05_string/string_enrichment_all.tsv`
- `189472bec19c56ee3b9ad2e6c6e9cd75f822e582c1e75f1c1eb8c0e601efb558`  `data/raw/05_string/string_network_700.svg`
- `7567237b9c27aca0cb5eb57e84facb090365a0f3a28630c339be662ea929ee55`  `data/raw/05_string/string_network_700.png`
- `ddadc3e2e0b7ec14e14b9d285307c19cb346db6e27db8b6a99b36eaf1108eabc`  `data/raw/05_string/string_v11_5_ids_18genes.tsv`
- `5f36bceea8ffec5c93cad0bb797fee113f891f3fbe9f6870c3f50a315e21cdb6`  `data/raw/05_string/string_v11_5_interactions_700.tsv`
- `3bd5702f9b209d89fee8b08d34ed4ab08fbc06ed2d4a850032e0a76ff610f5c5`  `data/raw/05_string/string_v11_5_ppi_enrichment.json`

## External Non-TCGA Cohorts (CGGA HTTP 503; REMBRANDT GSE68848 & Gravendeel GSE16011)

Added (UTC): `2026-12-29T05:33:48Z`

> **CGGA re-check:** Single probe to `https://www.cgga.org.cn/download.jsp` returned `HTTP 503` on `2026-12-29T05:19:24Z`; skipped cleanly without looping.
> **QC Rejection — `GSE108474` expression matrix:** `GSE108474_REMBRANDT_GeneExpression.txt.gz` (`233368209` bytes, SHA-256 `19af98a0f4072bededdda106d7dc9c6dff555279f00da40f228eccd98b75f2f5`) was rejected and deleted after positive-control QC detected severe probe-label corruption/misalignment (`201983_s_at`=`EGFR` flat `14.64±0.29`, `201665_x_at`=`RPS17` mean `3.96`, `204490_s_at`=`CD44` mean `3.61`). Replaced with QC-verified `GSE68848_series_matrix.txt.gz` (`caArray_fine-00037`).

| Date (UTC) | File | Git Status | URL | Size (bytes) | SHA-256 | Notes |
| --- | --- | --- | --- | ---: | --- | --- |
| `2026-12-29` | `data/raw/05_cgga/GSE68848_series_matrix.txt.gz` | gitignored (>25MB) | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE68nnn/GSE68848/matrix/GSE68848_series_matrix.txt.gz` | 112282272 | `cd0cd7e365dea0ce…` | 580 arrays, 54,675 Affy GPL570 probes, MAS5 linear (log2(x+1) in script) |
| `2026-12-29` | `data/raw/05_cgga/GSE108474_REMBRANDT_clinical.data.txt.gz` | tracked | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE108nnn/GSE108474/suppl/GSE108474_REMBRANDT_clinical.data.txt.gz` | 13363 | `a3cdac542f396ba3…` | 671 subjects, 572 OS; 507/507 diagonal match to GSE68848 |
| `2026-12-29` | `data/raw/05_cgga/GSE108474_REMBRANDT_biospecimen_mapping_GEO.txt.gz` | tracked | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE108nnn/GSE108474/suppl/GSE108474_REMBRANDT_biospecimen_mapping_GEO.txt.gz` | 2882 | `c4c49f6bfaaea10a…` | Archived reference only (unused after GSE108474 expr rejection) |
| `2026-12-29` | `data/raw/05_cgga/GPL570_table.txt.gz` | tracked | `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570&targ=self&form=text&view=data` | 11620707 | `b71d8e18333ad2b9…` | Official GPL570 probe annotation |
| `2026-12-29` | `data/raw/05_cgga/GSE68848_18genes_extracted.tsv` | tracked | `derived_from_GSE68848` | 197328 | `515e06d0bf5c00bf…` | 507 unique matched subjects x 18 genes, log2(MAS5+1) |
| `2026-12-29` | `data/raw/05_cgga/GSE16011_series_matrix.txt.gz` | gitignored (>25MB) | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE16nnn/GSE16011/matrix/GSE16011_series_matrix.txt.gz` | 27038048 | `47a6408994e56273…` | 284 samples (8 ctrl, 276 gliomas), GPL8542 |
| `2026-12-29` | `data/raw/05_cgga/GSE16011_18genes_extracted.tsv` | tracked | `derived_from_GSE16011` | 76944 | `07afdf0186cddc44…` | 284 samples x 18 genes |

### Full SHA-256 Checksums (External Cohorts)

- `cd0cd7e365dea0ce4ee17e082013b59578c4fd3809621d4a54446dd7996e2ae0`  `data/raw/05_cgga/GSE68848_series_matrix.txt.gz` (gitignored (>25MB))
- `a3cdac542f396ba35473eef83dabc4a6134ac23c3a637ac0cb3fc5bcea144ac6`  `data/raw/05_cgga/GSE108474_REMBRANDT_clinical.data.txt.gz` (tracked)
- `c4c49f6bfaaea10ae02b2948b288695a55e553f481be9ed4d960cd258e76f532`  `data/raw/05_cgga/GSE108474_REMBRANDT_biospecimen_mapping_GEO.txt.gz` (tracked)
- `b71d8e18333ad2b9e035030434bb9dcfe085d4f8b951338ac2dede266c68557a`  `data/raw/05_cgga/GPL570_table.txt.gz` (tracked)
- `515e06d0bf5c00bfea3a62746cafb092d0ca2bb0b48efe6a696ab23f09cdd52f`  `data/raw/05_cgga/GSE68848_18genes_extracted.tsv` (tracked)
- `47a6408994e562739286e225ea563aedcd7aaf6992d2d6ec22b40e7ab0eb3a70`  `data/raw/05_cgga/GSE16011_series_matrix.txt.gz` (gitignored (>25MB))
- `07afdf0186cddc44f4adfa091563ece62c8a0cc686d9bc5b8209399ae95fd5ca`  `data/raw/05_cgga/GSE16011_18genes_extracted.tsv` (tracked)

## Public-Domain Anatomical Artwork (NIH/NIAID BioArt Source)

All anatomical illustrations embedded inside `figures/Fig0_NGVU_Schematic.{png,svg}` are verified **US Government Public Domain** works downloaded via the Wikimedia Commons API from the official **NIH/NIAID BioArt Source** (`https://bioart.niaid.nih.gov`), plus the official **CC BY 4.0** STRING v12.5 network image (`data/raw/05_string/string_network_700.png`, `https://string-db.org/api/`) reproduced as Supplementary Figure S1.

| Date (UTC) | File | Source / BioArt ID | License & Attribution | Size (bytes) | SHA-256 |
| --- | --- | --- | --- | ---: | --- |
| `2026-12-29` | `data/raw/06_bioart/NIH_BioArt_688_BBB.png` | `https://bioart.niaid.nih.gov/bioart/688` (Wikimedia `File:Blood-Brain_Barrier_(NIH_BioArt_688).png`) | Public Domain — Courtesy of NIAID Visual & Medical Arts | 448312 | `5b9a880d1c1f5f69099123a7f7a3a5ad01453ac15ffa587011e4a70919f94a86` |
| `2026-12-29` | `data/raw/06_bioart/NIH_BioArt_688_BBB.svg` | `https://bioart.niaid.nih.gov/bioart/688` | Public Domain — Courtesy of NIAID Visual & Medical Arts | 69819 | `3cbd84181e7bfa9422087bb6f477d53d6a0e71c5276a8d33383865791e1c19b1` |
| `2026-12-29` | `data/raw/06_bioart/NIH_BioArt_197_Neuron_1024.png` | `https://bioart.niaid.nih.gov/bioart/197` (Wikimedia `File:Healthy_neuron_(NIH_BioArt_197).svg` 1024px) | Public Domain — Rose Perry-Gottschalk / NIAID | 161294 | `37df8dd31b31178c5245780320a646834d7f323b813597e028205bb61920e767` |
| `2026-12-29` | `data/raw/06_bioart/NIH_BioArt_197_Neuron.svg` | `https://bioart.niaid.nih.gov/bioart/197` | Public Domain — Rose Perry-Gottschalk / NIAID | 182840 | `6624080f829e8a701e18951fb294cacf57970e6a893c35311941467a42c51e32` |
| `2026-12-29` | `data/raw/06_bioart/NIH_BioArt_40_Astrocyte_purple.png` | `https://bioart.niaid.nih.gov/bioart/40` (Wikimedia `File:Astrocyte_(NIH_BioArt_40_-_627590).svg` 1024px) | Public Domain — Ryan Kissinger / NIAID | 174641 | `28498713b2d1dbdabaefc11f26639e53e1938ede8b2e015a837776a0261bf203` |
| `2026-12-29` | `data/raw/06_bioart/NIH_BioArt_40_Astrocyte_627590.svg` | `https://bioart.niaid.nih.gov/bioart/40` | Public Domain — Ryan Kissinger / NIAID | 96013 | `11efa15bec062e7d10579d0265c5163f1c248159821eff360f5846d5fd6ff16c` |
