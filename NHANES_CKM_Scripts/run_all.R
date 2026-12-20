#!/usr/bin/env Rscript
# ==============================================================================
# run_all.R - Master script executing all 7 NHANES 2013-2018 analyses
# Usage: Rscript run_all.R  (run from the NHANES_CKM_Scripts directory)
# ==============================================================================

invisible(try(Sys.setlocale("LC_ALL", "en_US.UTF-8"), silent = TRUE))

if (!file.exists("R/00_config.R")) {
  stop("Please set working directory to NHANES_CKM_Scripts before running run_all.R")
}

required_pkgs <- c(
  "survey", "MASS", "brant", "qgcomp", "Hmisc", "broom",
  "data.table", "dplyr", "ggplot2", "patchwork", "ragg", "scales"
)
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0L) {
  stop("Missing required R packages: ", paste(missing_pkgs, collapse = ", "))
}

source("R/00_config.R", encoding = "UTF-8")

scripts <- c(
  "R/01_pcp_ckm.R",
  "R/02_pcp_mixture_qgcomp.R",
  "R/03_rcs_le8_ckm_and_bps_le8.R",
  "R/04_pcp_le8.R",
  "R/05_bps_ckd_and_ckd_le8.R",
  "R/06_bps_kidney_markers.R",
  "R/07_rbc_ckm_kidney.R"
)

for (sc in scripts) {
  cat("\n====================================================================\n")
  cat("Running:", sc, "\n")
  cat("====================================================================\n")
  source(sc, local = new.env(parent = globalenv()), encoding = "UTF-8")
}

writeLines(capture.output(sessionInfo()), file.path("outputs", "sessionInfo.txt"))
cat("\nAll 7 analyses completed successfully.\n")
cat("Tables saved in: ", normalizePath(OUT_TABLES), "\n")
cat("Figures saved in:", normalizePath(OUT_FIGURES), "\n")
