# m6A-coupled transcriptional program in radioiodine-refractory papillary thyroid cancer

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24680682.svg)](https://doi.org/10.5281/zenodo.24680682)

Analysis code for the manuscript:

> **An m6A-coexpression-coupled transcriptional program is associated with
> thyrocyte dedifferentiation and radioiodine-refractory features in papillary thyroid carcinoma**

All results are derived exclusively from publicly available datasets.

## Data sources

| Dataset | Access | Content |
|---|---|---|
| TCGA-THCA | [UCSC Xena](https://xenabrowser.net) (HiSeqV2 normalized expression), [cBioPortal](https://www.cbioportal.org/study/summary?id=thca_tcga) (BRAF/RAS calls) | 505 primary tumors, 59 adjacent normals |
| GSE151179 | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151179) | 39 metastatic PTCs with RAI-response annotation + 13 non-neoplastic thyroids (Clariom S Human) |
| GSE184362 | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE184362) | 10X single-cell RNA-seq across the PTC clinical course (21 of 23 samples analyzed; 177,490 cells post-QC) |
| NHANES 2005–2018 | [CDC/NCHS](https://wwwn.cdc.gov/nchs/nhanes/) | 7 pooled cycles, n = 70,190 (DEMO / MCQ / DPQ / SLQ / BMX modules) |

## Pipeline layout

```
01_tcga_discovery/     TCGA-THCA: m6A machinery vs TDS; BRAF-stratified and histology checks
    tcga_pilot.py            core correlations, Figs. 1B-E source panels
                           (25 detectable of 27 candidate regulators; VIRMA analyzed as KIAA1429,
                            METTL16/HNRNPG not assayed; NaN-safe plotting)
    tcga_braf_strata.py      within-strata and rank partial correlations
02_signature/          m6A-coupled signature construction from a stress-response gene pool
    build_signature.py       145 SRGs → 55 coupled candidates → LASSO 47-gene signature (Fig. 2)
    reduced_signature.py     18-gene reduced signature sensitivity analysis
    nested_cv.py             nested 10-fold CV, selection repeated inside each fold (out-of-fold ρ=0.90)
    permutation_and_coverage.py   random-gene-set permutation control (B=200, P=0.43)
                              + GSE151179 probe coverage report (TDS 16/16, signature 47/47)
    permutation_matched.py   TDS-correlation-matched permutation control (B=200, P=0.78):
                              the decisive specificity test behind the dedifferentiation-
                              coupled (not stress-specific) framing
03_geo_validation/     External validation in GSE151179
    geo_inspect.py           series structure / metadata inspection
    fetch_gsm.py             per-sample record download
    geo_pilot.py / geo_analyze.py   group analyses (Fig. 3A)
    validate_signature_geo.py       signature validation, ρ=0.63 (Fig. 3B-C)
04_singlecell/         Single-cell analyses in GSE184362
    download_gse184362.py    resumable downloader with size/gzip verification
    verify_gse184362.py      file integrity checks
    analyze_gse184362.py     QC, clustering, signature/TDS scoring (Fig. 4A-C)
    analyze_phenotypes.py    follicular / p-EMT / dediff phenotype mapping (Fig. 4D-E)
    pseudobulk_rez.py        pseudobulk (sample/patient) + within-thyrocyte re-z sensitivity
05_nhanes/             Population-level analyses
    nhanes_build.py          download and merge 7 cycles (pyreadstat parsing)
    nhanes_analyze.py        weighted logistic regression (legacy, exploratory), Fig. 5
    nhanes_svyglm.R          design-based survey-weighted logistic regression (R survey::svyglm, BH-FDR) — primary analysis
06_figures/            Publication figure composition
    fig0_design.py           Fig. 1A study-design schematic
    fig1_compose.py / fig3_compose.py / fig4_compose.py   composite panels
```

## Environment

Python ≥ 3.10 with: `pandas numpy scipy scikit-learn statsmodels scanpy anndata matplotlib pyreadstat requests`
R ≥ 4.4 with: `survey` (design-based NHANES analysis)

```bash
pip install -r requirements.txt
```

## Reproducing

1. Download the source data from the links above into a local `data/` directory.
2. Run the stage folders in numeric order (`01` → `05`); each script writes its
   intermediate tables and figure panels under `data/` and `figures/`.
3. Run `06_figures/` scripts to compose the publication figures.

**Note:** scripts contain absolute paths from the authors' analysis environment;
adjust the path constants at the top of each script before running.
Two GSE184362 samples (PTC1_T, PTC2_T) were unavailable at analysis time due to
repeated NCBI transfer failures; 21/23 samples were used, as stated in the manuscript.

## Citation

If you use this code, please cite the archived release:
**Concept DOI (cites all versions): [10.5281/zenodo.24680682](https://doi.org/10.5281/zenodo.24680682)**

## License

MIT (code). Source data remain subject to their original terms of use.
