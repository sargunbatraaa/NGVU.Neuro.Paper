# Multi-Omic Regulatory Decoupling Across the Neuro-Glial-Vascular Interface in Human Glioma

**Author:** Sargunsingh Jasmeetsingh Batra  
**Affiliation:** Institute of Biosciences and Technology, MGM University, Chhatrapati Sambhajinagar, Maharashtra, India  
**Correspondence:** sargunbatraa@gmail.com  
**ORCID:** [0009-0002-8314-6947](https://orcid.org/0009-0002-8314-6947)  
**Preprint (Zenodo):** https://doi.org/10.5281/zenodo.25834741

## Summary

This study examines regulatory decoupling across an 18-gene neuro-glial-vascular unit (NGVU) panel spanning Synaptic (`NLGN3`, `DLG4`, `GRIA2`, `HOMER1`, `SYN1`, `GJA1`), Glymphatic-BBB (`AQP4`, `SNTA1`, `DAG1`, `DMD`, `CLDN5`, `TJP1`), and Mechanobiology (`PIEZO1`, `PIEZO2`, `TRPV4`, `YAP1`, `WWTR1`, `ITGB1`) axes in human glioma. Integrating UCSC Xena Toil bulk RNA-seq, CPTAC-GBM proteomics and phosphoproteomics (cBioPortal and UALCAN), TISCH2 single-cell RNA-seq (35,549 cells), STRING protein-interaction networks, and clinical cohorts (TCGA PanCancer Atlas, REMBRANDT `GSE68848`, and Gravendeel `GSE16011`), the analysis shows that NGVU remodeling is predominantly non-mutational and post-transcriptional. Three genes (`AQP4`, `GJA1`, `NLGN3`) shift in opposite directions between bulk mRNA and total protein without being explained by neuronal depletion, four (`HOMER1`, `SNTA1`, `TJP1`, `PIEZO1`) are masked below standard RNA fold-change thresholds, and `TJP1` and `GJA1` act as tri-axis structural hubs. Twelve of 14 TCGA FDR-significant pan-glioma survival associations replicate in direction and significance in REMBRANDT `GSE68848`, while CPTAC-GBM survival remains exploratory (0/18 mRNA and 0/16 protein associations passing BH-FDR).

## Repository Structure

```text
NGVU.Neuro.Paper/
├── data/
│   ├── DATA_MANIFEST.md          # Data sources, sample counts, dates, and SHA-256 checksums
│   ├── processed/                # Derived summary CSV tables
│   └── raw/                      # Untouched source downloads (files >25 MB excluded via .gitignore)
├── figures/                      # Full-color 600-DPI PNG and vector SVG figures (Fig0-Fig7, FigS1)
├── paper/
│   ├── sargunsingh.NGVU.multiomics.pdf
│   ├── sargunsingh.NGVU.multiomics.docx
│   ├── Supplementary_Tables.xlsx
│   ├── manuscript_draft.md
│   └── verified_references.json  # 32 PubMed-verified primary citations
├── reports/                      # Master Table 1 CSV, Supplementary Excel, and cohort summaries
├── src/                          # Data retrieval, analysis, plotting, and build scripts
├── LICENSE
├── README.md
└── requirements.txt
```

## Reproduction

Install dependencies in a Python 3 virtual environment and run the scripts in order from the repository root:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

python src/01_fetch_cbioportal.py              # CPTAC-GBM and TCGA clinical/proteogenomic data
python src/01b_fetch_tcga_molecular.py         # TCGA LGG/GBM mRNA and somatic mutations
python src/01b_coverage_audit.py               # CPTAC mRNA-protein pairing and coverage summary
python src/02_fetch_ualcan_cptac.py            # UALCAN CPTAC-GBM total protein and phosphosites
python src/03_fetch_xena_rna_and_concordance.py # UCSC Xena Toil RNA-seq and cortex sensitivity
python src/04_tisch2_celltype_deconv.py        # TISCH2 single-cell deconvolution
python src/05a_fetch_string.py                 # STRING v12.5 (+ archival v11.5 AQP4) PPI data
python src/05a_build_report.py                 # Network summary and manifest update
python src/05b_clinical_validation.py          # TCGA, CPTAC-GBM OS, GSE68848, and GSE16011
python src/06_master_stats.py                  # Table 1 CSV and 6-sheet Supplementary Excel
python src/06_generate_figures.py              # Figures 1-5 (600-DPI PNG + vector SVG)
python src/06b_generate_extra_figures.py       # Figures 6-7 (600-DPI PNG + vector SVG)
python src/07e_generate_schematic.py           # Graphical Abstract schematic (600-DPI PNG + vector SVG)
python src/07_verify_citations.py              # PubMed E-utilities reference verification
python src/verify_table1_values.py             # Numeric check of Table 1 against source CSV
python src/07c_build_deliverables.py           # Build manuscript PDF, DOCX, and Excel copy
```

Large raw archives (>25 MB: `data/raw/04_tisch2/*.h5`, `data/raw/05_cgga/GSE68848_series_matrix.txt.gz`, and `data/raw/05_cgga/GSE16011_series_matrix.txt.gz`) are excluded from Git via `.gitignore` and can be retrieved from the URLs recorded in [`data/DATA_MANIFEST.md`](data/DATA_MANIFEST.md).

## Data Sources and Artwork Attributions

- **Molecular and clinical cohorts:** cBioPortal (`gbm_cptac_2021`, `lgg_tcga_pan_can_atlas_2018`, `gbm_tcga_pan_can_atlas_2018`), UCSC Xena Toil (`TcgaTargetGtex_rsem_gene_tpm`), UALCAN CPTAC-GBM, TISCH2 (`GSE138794`, `GSE84465`, `GSE131928_10X`), STRING v12.5 and archival v11.5, and NCBI GEO (`GSE68848`, `GSE108474` clinical table, `GSE16011`). All datasets are de-identified and publicly available.
- **Anatomical artwork (Graphical Abstract):** Public Domain illustrations from the NIH/NIAID BioArt Source (`bioart.niaid.nih.gov`), retrieved via Wikimedia Commons: Blood-Brain Barrier (#688, NIAID Visual & Medical Arts), Astrocyte (#40, Ryan Kissinger / NIAID), and Healthy Neuron (#197, Rose Perry-Gottschalk / NIAID).
- **Supplementary Figure S1:** Official STRING v12.5 network image exported directly from `https://string-db.org/api/` under CC BY 4.0.

## Citation

> Batra, S. J. (2026). *Multi-Omic Regulatory Decoupling Across the Neuro-Glial-Vascular Interface in Human Glioma.* Preprint. https://github.com/sargunbatraaa/NGVU.Neuro.Paper

```bibtex
@misc{batra2026ngvu,
  author       = {Batra, Sargunsingh Jasmeetsingh},
  title        = {Multi-Omic Regulatory Decoupling Across the Neuro-Glial-Vascular Interface in Human Glioma},
  year         = {2026},
  howpublished = {Preprint; code and data archive at GitHub},
  url          = {https://github.com/sargunbatraaa/NGVU.Neuro.Paper},
  note         = {ORCID: 0009-0002-8314-6947}
}
```

## License

Code and documentation in this repository are released under the [MIT License](LICENSE). Third-party public datasets and artwork retain their respective licenses and attributions listed above.
