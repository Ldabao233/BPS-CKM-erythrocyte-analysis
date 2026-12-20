# NHANES 2013–2018 Cardiovascular–Kidney–Metabolic (CKM) Syndrome Analysis

This repository contains a self-contained, modular R pipeline reproducing the NHANES 2013–2018 population-based statistical analyses on personal care product (PCP) chemical exposures, Life's Essential 8 (LE8), chronic kidney disease (CKD), renal function markers, erythrocyte-related phenotypes, and CKM syndrome.

## Requirements

- **R** (tested on R 4.4.1 / 4.4.2)
- **Required R packages**: `survey`, `MASS`, `brant`, `qgcomp`, `Hmisc`, `broom`, `data.table`, `dplyr`, `ggplot2`, `patchwork`, `ragg`, `scales`

## Usage

Run all seven analyses sequentially from the `NHANES_CKM_Scripts` directory:

```bash
Rscript run_all.R
```

To run an individual module interactively or from the command line, load `R/00_config.R` first:

```r
source("R/00_config.R", encoding = "UTF-8")
source("R/07_rbc_ckm_kidney.R", encoding = "UTF-8")
```

All generated summary tables, figures, and `sessionInfo.txt` are written to `outputs/tables/`, `outputs/figures/`, and `outputs/`, respectively.

## Directory Structure

```text
NHANES_CKM_Scripts/
├── README.md
├── README_EN.md
├── run_all.R                        # Master script executing modules 01-07
├── R/
│   ├── 00_config.R                  # Shared paths, covariates, and helper functions
│   ├── 01_pcp_ckm.R                 # Brant test, ordinal CKM (0-4), and advanced CKM (3-4 vs 0-2)
│   ├── 02_pcp_mixture_qgcomp.R      # Survey-weighted qgcomp mixture analysis for advanced CKM
│   ├── 03_rcs_le8_ckm_and_bps_le8.R # Survey-weighted restricted cubic splines (LE8-CKM, BPS-LE8)
│   ├── 04_pcp_le8.R                 # Associations of 11 PCPs with continuous LE8 score
│   ├── 05_bps_ckd_and_ckd_le8.R     # Associations of BPS with CKD and CKD with LE8 score
│   ├── 06_bps_kidney_markers.R      # Measured ln(BPS) with 5 renal markers (ln[uCr]-adjusted)
│   └── 07_rbc_ckm_kidney.R          # 5 erythrocyte phenotypes (RDW, MCV, LDH, RBC, HGB) with CKM & renal outcomes
├── data/                            # Self-contained input datasets
└── outputs/
    ├── tables/
    └── figures/
```

## Input Data (`data/`)

All required datasets are bundled in `data/` and referenced via relative paths in `R/00_config.R`, making the directory portable without external dependencies:

- `data/new_df.rds`: NHANES 2013–2018 analytic dataset containing urinary PCP exposures, LE8 score, CKM stage, and covariates (`5,716` rows; used by modules `01`–`06`).
- `data/CKD.csv`: KDIGO CKD classification and urinary renal function markers (`116,876` rows; used by modules `05` and `06`).
- `data/blood_biochemistry.csv`: Serum creatinine and blood urea nitrogen measurements (`110,290` rows; used by module `06`).
- `data/rbc_analysis.rds`: Streamlined NHANES 2013–2018 erythrocyte dataset containing the five evaluated phenotypes (`RDW`, `MCV`, `LDH`, `RBC`, `HGB`), CKM/renal endpoints, and Model 3 covariates (`28,061` rows; used by module `07`).
- `data/data_manifest.csv`: File sizes, row counts, and MD5 checksums for the four datasets above.

Default paths can be overridden with environment variables if needed: `NHANES_CKM_RDS`, `NHANES_CKD_CSV`, `NHANES_BIO_CSV`, and `NHANES_RBC_RDS`.
