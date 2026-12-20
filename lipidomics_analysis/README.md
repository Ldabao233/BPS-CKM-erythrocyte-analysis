# Erythrocyte Membrane Quantitative Lipidomics Analysis (SD Rats: Control, BPS, CHO)

This repository contains R analysis scripts for reproducing results from quantitative lipidomics datasets.

## Repository Structure

```text
.
├── data/
│   ├── lipid_levels.xlsx            # Quantitative lipidome matrix (1,010 species, nmol/g; n = 5/group + 3 QCs)
│   ├── BPS_vs_Control_diff.xlsx     # Pairwise differential statistics (BPS vs. Control)
│   ├── CHO_vs_Control_diff.xlsx     # Pairwise differential statistics (CHO vs. Control)
│   ├── BPS_vs_Control_KEGG_DA.xlsx  # KEGG enrichment & differential abundance scores (BPS vs. Control)
│   └── CHO_vs_Control_KEGG_DA.xlsx  # KEGG enrichment & differential abundance scores (CHO vs. Control)
├── scripts/
│   ├── 01_Fig5_FigS2_lipidome_overview.R        # Figures 5A-G & S2A-B
│   └── 02_Fig6_FigS3_acyl_and_gp_remodeling.R   # Figures 6A-E & S3A-B
├── .gitignore
└── README.md
```

## Software & Dependencies

- **R** (tested on v4.4.2)
- Required R packages:
  - CRAN: `readxl`, `dplyr`, `tidyr`, `stringr`, `tibble`, `ggplot2`, `patchwork`
  - Bioconductor: `ropls`

## How to Reproduce

Clone this repository and run both scripts from the repository root:

```bash
Rscript scripts/01_Fig5_FigS2_lipidome_overview.R
Rscript scripts/02_Fig6_FigS3_acyl_and_gp_remodeling.R
```

All publication-ready vector PDF figures and summary CSV tables will be generated under `outputs/Fig5_FigS2/` and `outputs/Fig6_FigS3/`.
