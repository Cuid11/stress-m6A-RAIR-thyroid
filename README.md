# m6A-coexpression-coupled transcriptional program in radioiodine-refractory papillary thyroid cancer

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24680682.svg)](https://doi.org/10.5281/zenodo.24680682)

Analysis code for the manuscript:

> **An m6A-coupled signature marks thyroid dedifferentiation and RAI-refractory features**

All results are derived exclusively from publicly available datasets.

## Data sources

| Dataset | Access | Content |
|---|---|---|
| TCGA-THCA | [UCSC Xena](https://xenabrowser.net) (HiSeqV2 normalized expression), [cBioPortal](https://www.cbioportal.org/study/summary?id=thca_tcga) (BRAF/RAS calls) | 505 primary tumors, 59 adjacent normals |
| GSE151179 | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151179) | 39 PTC samples (17 primary tumors and 5 synchronous LNMs pre-RAI, 17 post-RAI refractory LNMs; 35 refractory / 4 avid) + 13 non-neoplastic thyroids (Clariom S Human) |
| GSE33630 | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE33630), processed via [refine.bio](https://www.refine.bio) | 45 non-neoplastic thyroids, 49 PTCs, 11 ATCs (HG-U133 Plus 2.0) |
| GSE126698 | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126698) | 6 non-neoplastic thyroids, 6 PTCs, 6 FTCs, 10 ATCs (total RNA-seq) |
| GSE184362 | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE184362) | 10X single-cell RNA-seq across the PTC clinical course (23 of 23 samples analyzed; 196,204 cells post-QC) |
| NHANES 2005–2018 | [CDC/NCHS](https://wwwn.cdc.gov/nchs/nhanes/) | 7 pooled cycles, n = 70,190 (DEMO / MCQ / DPQ / SLQ / BMX modules) |
| RM2Target v2.0 | [rm2target.canceromics.org](http://rm2target.canceromics.org) (browse API, 2026-12-01) | validated / binding / perturbation WER–target evidence for m6A |
| ENCORI/starBase | [rnasysu.com/encori](https://rnasysu.com/encori) (RBPTarget API, hg38) | CLIP-seq RBP binding for SLC5A5, PAX8, TG |
| LINCS L1000 | [clue.io](https://clue.io) / [iLINCS](https://www.ilincs.org) | 33,132 compound perturbation profiles (3,921 compounds) used for the reversal screen |

## Pipeline layout

```
01_tcga_discovery/     TCGA-THCA: m6A machinery vs TDS; BRAF-stratified and histology checks
    tcga_pilot.py            core correlations, Figs. 1B-E source panels
    tcga_braf_strata.py      within-strata and rank partial correlations
    tcga_clinical_correlates.py   signature vs lymph-node burden / stage, multivariable models (Fig. 6, Table 2, Table S7)
02_signature/          Stress × m6A signature construction
    build_signature.py       145 SRGs → 55 coupled candidates → LASSO 47-gene signature (Fig. 2)
    reduced_signature.py     18-gene reduced signature sensitivity analysis
    signature_47vs18_comparison.py   head-to-head 47- vs 18-gene comparison across four data layers (Table S4)
03_geo_validation/     External validation
    geo_inspect.py           GSE151179 series structure / metadata inspection
    fetch_gsm.py             per-sample record download
    geo_pilot.py / geo_analyze.py   group analyses (Fig. 3A)
    validate_signature_geo.py       signature validation, ρ=0.63 (Fig. 3B-C)
    gse33630_refinebio.py    independent validation across normal→PTC→ATC (Fig. 5)
    b2_gse126698_validation.py  second independent validation incl. FTC, ρ=0.81 (Fig. S7)
    tds_reference_auc.py     TDS-itself reference AUCs (Table S4 head-to-head control rows)
04_singlecell/         Single-cell analyses in GSE184362
    download_gse184362.py    resumable downloader with size/gzip verification
    verify_gse184362.py      file integrity checks
    analyze_gse184362.py     QC, clustering, signature/TDS scoring (Fig. 4A-C)
    analyze_phenotypes.py    follicular / p-EMT / dediff phenotype mapping (Fig. 4D-E)
    dpt_thyrocyte.py         diffusion pseudotime in thyrocytes (Fig. S2)
    pseudobulk_rez.py        pseudobulk REZ gradient analyses by patient/sample
    a2_export_for_R.py       export 5,000-thyrocyte CP10k matrix for scTenifoldKnk
    insilico_ko_sctenifoldknk.R   virtual knockout of IGF2BP2/IGF2BP3/FTO/ALKBH5 (Fig. S6)
    a2_ko_enrichment.py      TDS/signature deregulation enrichment tests (Fig. S6, Table S6)
05_nhanes/             Population-level analyses
    nhanes_build.py          download and merge 7 cycles (pyreadstat parsing)
    nhanes_analyze.py        survey-weighted logistic regression, Fig. S5
06_figures/            Publication figure composition
    fig0_design.py           Fig. 1A study-design schematic
    fig1_compose.py / fig3_compose.py / fig4_compose.py   composite panels
    graphical_abstract.py      graphical abstract composition
07_orthogonal/         Orthogonal m6A-target evidence
    rm2target_evidence.py    RM2Target v2.0 per-gene evidence, enrichment, heatmap (Fig. S1, Table S1)
    encori_and_tcga_strata.py  ENCORI CLIP for SLC5A5/PAX8/TG; IGF2BP2 stratification in TCGA
    site_level_clip_evidence.py   site-level CLIP region distribution, 3'UTR permutation test (Fig. S3, Table S3)
    g1_null_enrichment.py    null-signature CLIP-enrichment specificity controls (random / TDS-matched / expression-matched nulls)
    proteomics_reader_direction.py   m6A-regulator protein directions in the independent 118-case FFPE cohort (PXD068266; journal supplementary mmc2.xlsx)
08_repositioning/      Computational drug repositioning
    lincs_reversal.py        LINCS L1000 reversal screen of the signature-high state (Fig. S4)
```

## Environment

Python ≥ 3.10 with: `pandas numpy scipy scikit-learn statsmodels scanpy anndata matplotlib pyreadstat requests`; R ≥ 4.3 with `scTenifoldKnk` and `Matrix` for the in-silico knockout step.

```bash
pip install -r requirements.txt
```

## Reproducing

1. Download the source data from the links above into a local `data/` directory.
2. Run the stage folders in numeric order (`01` → `08`); each script writes its
   intermediate tables and figure panels under `data/` and `figures/`.
3. Run `06_figures/` scripts to compose the publication figures.

**Note:** scripts contain absolute paths from the authors' analysis environment;
adjust the path constants at the top of each script before running.
All 23 GSE184362 samples are analyzed (PTC1_T and PTC2_T were recovered after
initial NCBI transfer failures and the full single-cell layer was re-run).

## License

MIT (code). Source data remain subject to their original terms of use.
