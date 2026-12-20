# ==============================================================================
# 06_bps_kidney_markers.R - Analysis (6): BPS and 5 Renal Markers (Figure 2H)
#   - Measured raw urinary BPS (BPS > 0, natural log-transformed)
#   - Models 1-3 adjusted for CKM covariates + ln(urinary creatinine)
#   - Outcomes: Serum Creatinine, eGFR, Urinary Albumin, UACR, BUN
# ==============================================================================

suppressPackageStartupMessages({
  library(survey)
  library(dplyr)
  library(ggplot2)
})

df <- load_ckm_df()
check_file_exists(CKD_CSV)
check_file_exists(BIO_CSV)

ckd <- read.csv(CKD_CSV)[, c("seqn", "eGFR", "albumin_urine_mg.l", "creatinine_urine_mg.dl", "uACR_mg.g")]
bio <- read.csv(BIO_CSV)[, c("seqn", "creatinine_mg.dl", "blood_urea_nitrogen_mg.dl")]

df <- df %>%
  merge(ckd, by.x = "SEQN", by.y = "seqn", all.x = TRUE, suffixes = c("", ".kdigo")) %>%
  merge(bio, by.x = "SEQN", by.y = "seqn", all.x = TRUE)

# Restrict to participants with measured raw BPS > 0
df <- df[!is.na(df$BPS) & df$BPS > 0, ]
df$BPS_raw_ln  <- log(df$BPS)
df$urine_cr_ln <- log(df$creatinine_urine_mg.dl)

nhanes_design <- make_svy_design(df)

cov_ucr <- lapply(COV_CKM, function(s) paste0(s, " + urine_cr_ln"))

outcomes <- c(
  creatinine_mg.dl          = "Serum Creatinine",
  eGFR                      = "eGFR",
  albumin_urine_mg.l        = "Urinary Albumin",
  uACR_mg.g                 = "UACR",
  blood_urea_nitrogen_mg.dl = "BUN"
)

km_res <- lapply(names(outcomes), function(ovar) {
  lapply(names(cov_ucr), function(mname) {
    f <- as.formula(paste0(ovar, " ~ BPS_raw_ln + ", cov_ucr[[mname]]))
    fit <- survey::svyglm(f, design = nhanes_design, family = gaussian())
    r <- summary(fit)$coefficients["BPS_raw_ln", ]
    est <- unname(r["Estimate"])
    se  <- unname(r["Std. Error"])
    data.frame(
      Outcome  = unname(outcomes[ovar]),
      Variable = ovar,
      Model    = mname,
      Beta     = est,
      CI_low   = est - 1.96 * se,
      CI_high  = est + 1.96 * se,
      P_value  = unname(r["Pr(>|t|)"]),
      stringsAsFactors = FALSE
    )
  }) %>% bind_rows()
}) %>% bind_rows()

save_table(km_res, "06_bps_kidney_markers.csv")
cat("\n[06] Raw ln(BPS) -> 5 kidney markers (Model 3, ln[uCr]-adjusted, N =", nrow(df), "; Figure 2H):\n")
print(
  km_res %>%
    filter(Model == "M3") %>%
    mutate(Beta_CI = sprintf("%.3f [%.3f, %.3f]", Beta, CI_low, CI_high),
           P_value = sprintf("%.4f", P_value)) %>%
    select(Outcome, Beta_CI, P_value),
  row.names = FALSE
)

# ---- Forest plot (Figure 2H, Model 3) ----
pd <- km_res %>%
  filter(Model == "M3") %>%
  mutate(
    Outcome = factor(Outcome, levels = rev(unname(outcomes))),
    Sig = P_value < 0.05,
    Txt = sprintf("%.3f [%.3f, %.3f]", Beta, CI_low, CI_high),
    P_txt = sprintf("%.4f", P_value)
  )

p_2h <- ggplot(pd, aes(x = Beta, y = Outcome, color = Sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.22, linewidth = 0.65) +
  geom_point(size = 2.2) +
  geom_text(aes(x = Beta, label = Txt), vjust = -0.9, size = 2.7, color = "#111827") +
  geom_text(aes(x = 5.8, label = P_txt), hjust = 0, size = 2.7, color = "#111827") +
  scale_color_manual(values = c("FALSE" = "#2E72A6", "TRUE" = "#C84B3B")) +
  coord_cartesian(xlim = c(-1.8, 7.6), clip = "off") +
  labs(title = "H   BPS and Kidney Function Markers (Model 3)", x = expression(beta ~ "Coefficient"), y = NULL) +
  theme_classic(base_size = 9.5) +
  theme(legend.position = "none", axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        plot.title = element_text(face = "bold", hjust = 0))

save_pdf_plot(p_2h, "Fig2H_bps_kidney_markers.pdf", width = 6.2, height = 3.8)
