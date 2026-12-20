# ==============================================================================
# 00_config.R - Shared paths, variable dictionaries, covariates, and helpers
# ==============================================================================

invisible(try(Sys.setlocale("LC_ALL", "en_US.UTF-8"), silent = TRUE))
options(survey.lonely.psu = "adjust")

# ---- Input paths (default to local data/ directory; override via env vars if needed) ----
CKM_RDS <- Sys.getenv("NHANES_CKM_RDS", file.path("data", "new_df.rds"))
CKD_CSV <- Sys.getenv("NHANES_CKD_CSV", file.path("data", "CKD.csv"))
BIO_CSV <- Sys.getenv("NHANES_BIO_CSV", file.path("data", "blood_biochemistry.csv"))
RBC_RDS <- Sys.getenv("NHANES_RBC_RDS", file.path("data", "rbc_analysis.rds"))

# ---- Output directories ----
OUT_TABLES  <- file.path("outputs", "tables")
OUT_FIGURES <- file.path("outputs", "figures")
dir.create(OUT_TABLES,  recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_FIGURES, recursive = TRUE, showWarnings = FALSE)

# ---- PCP exposure definitions ----
CHEM_VARS_11 <- c(
  "BPA_ln", "BP3_ln", "BuP_binary", "EtP_binary", "MeP_ln", "PrP_ln",
  "BPF_binary", "BPS_ln", "TCC_binary", "X25_DCP_ln", "X24_DCP_ln"
)
CHEM_VARS_10_ORD <- setdiff(CHEM_VARS_11, "BP3_ln") # BP3 violates Brant test (p = 0.024)

CHEM_LABELS <- c(
  BPA_ln     = "BPA",
  BP3_ln     = "BP3",
  BuP_binary = "BuP",
  EtP_binary = "EtP",
  MeP_ln     = "MeP",
  PrP_ln     = "PrP",
  BPF_binary = "BPF",
  BPS_ln     = "BPS",
  TCC_binary = "TCC",
  X25_DCP_ln = "2,5-DCP",
  X24_DCP_ln = "2,4-DCP"
)

# ---- Nested covariate models ----
# BMI is excluded for CKM outcomes because adiposity is incorporated into CKM staging.
# Smoking is excluded for LE8 outcomes because nicotine exposure is an LE8 component.
COV_CKM <- list(
  M1 = "age + sex + eth",
  M2 = "age + sex + eth + marital + PIR_level + edu",
  M3 = "age + sex + eth + marital + PIR_level + edu + alcohol.user + smoke"
)

COV_LE8 <- list(
  M1 = "age + sex + eth",
  M2 = "age + sex + eth + marital + PIR_level + edu",
  M3 = "age + sex + eth + marital + PIR_level + edu + alcohol.user"
)

# ---- Shared loaders and output helpers ----
check_file_exists <- function(path) {
  if (!file.exists(path)) {
    stop("Required input file not found: ", path)
  }
}

load_ckm_df <- function() {
  check_file_exists(CKM_RDS)
  df <- readRDS(CKM_RDS)
  df$CKM_ordered <- factor(
    as.character(df$CKM),
    levels = c("CKM 0", "CKM 1", "CKM 2", "CKM 3", "CKM 4"),
    ordered = TRUE
  )
  df$CKM_binary_num <- ifelse(df$CKM %in% c("CKM 0", "CKM 1", "CKM 2"), 0L, 1L)
  df
}

make_svy_design <- function(df) {
  survey::svydesign(
    ids = ~sdmvpsu,
    strata = ~sdmvstra,
    weights = ~wt,
    nest = TRUE,
    data = df
  )
}

save_table <- function(df, filename) {
  out_path <- file.path(OUT_TABLES, filename)
  write.csv(df, out_path, row.names = FALSE, fileEncoding = "UTF-8")
  invisible(out_path)
}

save_pdf_plot <- function(plot_obj, filename, width = 7, height = 5) {
  out_path <- file.path(OUT_FIGURES, filename)
  if (isTRUE(capabilities("aqua"))) {
    grDevices::quartz(file = out_path, type = "pdf", width = width, height = height, bg = "white")
    print(plot_obj)
    grDevices::dev.off()
  } else {
    ggplot2::ggsave(
      filename = out_path,
      plot = plot_obj,
      device = grDevices::pdf,
      width = width,
      height = height,
      bg = "white",
      useDingbats = FALSE
    )
  }
  invisible(out_path)
}
