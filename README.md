# m6A-coexpression-coupled transcriptional program in radioiodine-refractory papillary thyroid cancer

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
| GSE33630 | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE33630), processed via [refine.bio](https://www.refine.bio) | 45 non-neoplastic thyroids, 49 PTCs, 11 ATCs (HG-U133 Plus 2.0) |
| GSE184362 | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE184362) | 10X single-cell RNA-seq across the PTC clinical course (21 of 23 samples analyzed; 177,490 cells post-QC) |
| NHANES 2005–2018 | [CDC/NCHS](https://wwwn.cdc.gov/nchs/nhanes/) | 7 pooled cycles, n = 70,190 (DEMO / MCQ / DPQ / SLQ / BMX modules) |
| RM2Target v2.0 | [rm2target.canceromics.org](http://rm2target.canceromics.org) (browse API, 2026-12-01) | validated / binding / perturbation WER–target evidence for m6A |
| ENCORI/starBase | [rnasysu.com/encori](https://rnasysu.com/encori) (RBPTarget API, hg38) | CLIP-seq RBP binding for SLC5A5, PAX8, TG |

## Pipeline layout

```
01_tcga_discovery/     TCGA-THCA: m6A machinery vs TDS; BRAF-stratified and histology checks
    tcga_pilot.py            core correlations, Figs. 1B-E source panels
    tcga_braf_strata.py      within-strata and rank partial correlations
02_signature/          Stress × m6A signature construction
    build_signature.py       145 SRGs → 55 coupled candidates → LASSO 47-gene signature (Fig. 2)
    reduced_signature.py     18-gene reduced signature sensitivity analysis
03_geo_validation/     External validation
    geo_inspect.py           GSE151179 series structure / metadata inspection
    fetch_gsm.py             per-sample record download
    geo_pilot.py / geo_analyze.py   group analyses (Fig. 3A)
    validate_signature_geo.py       signature validation, ρ=0.63 (Fig. 3B-C)
    gse33630_refinebio.py    independent validation across normal→PTC→ATC (Fig. 5)
04_singlecell/         Single-cell analyses in GSE184362
    download_gse184362.py    resumable downloader with size/gzip verification
    verify_gse184362.py      file integrity checks
    analyze_gse184362.py     QC, clustering, signature/TDS scoring (Fig. 4A-C)
    analyze_phenotypes.py    follicular / p-EMT / dediff phenotype mapping (Fig. 4D-E)
    dpt_thyrocyte.py         diffusion pseudotime in thyrocytes (Fig. S2)
05_nhanes/             Population-level analyses
    nhanes_build.py          download and merge 7 cycles (pyreadstat parsing)
    nhanes_analyze.py        survey-weighted logistic regression, Fig. 6
06_figures/            Publication figure composition
    fig0_design.py           Fig. 1A study-design schematic
    fig1_compose.py / fig3_compose.py / fig4_compose.py   composite panels
07_orthogonal/         Orthogonal m6A-target evidence
    rm2target_evidence.py    RM2Target v2.0 per-gene evidence, enrichment, heatmap (Fig. S1, Table S1)
    encori_and_tcga_strata.py  ENCORI CLIP for SLC5A5/PAX8/TG; IGF2BP2 stratification in TCGA
```

## Environment

Python ≥ 3.10 with: `pandas numpy scipy scikit-learn statsmodels scanpy anndata matplotlib pyreadstat requests`

```bash
pip install -r requirements.txt
```

## Reproducing

1. Download the source data from the links above into a local `data/` directory.
2. Run the stage folders in numeric order (`01` → `07`); each script writes its
   intermediate tables and figure panels under `data/` and `figures/`.
3. Run `06_figures/` scripts to compose the publication figures.

**Note:** scripts contain absolute paths from the authors' analysis environment;
adjust the path constants at the top of each script before running.
Two GSE184362 samples (PTC1_T, PTC2_T) were unavailable at analysis time due to
repeated NCBI transfer failures; 21/23 samples were used, as stated in the manuscript.

## License

MIT (code). Source data remain subject to their original terms of use.
