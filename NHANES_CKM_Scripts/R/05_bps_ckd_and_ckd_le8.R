# ==============================================================================
# 05_bps_ckd_and_ckd_le8.R - Analysis (5): BPS -> CKD & CKD -> LE8 (Figure 2F-G)
#   - BPS_ln -> KDIGO binary CKD (Models 1-3, CKM covariates)
#   - KDIGO binary CKD -> LE8 score (Models 1-3, LE8 covariates excluding smoke)
# ==============================================================================

suppressPackageStartupMessages({
  library(survey)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

df <- load_ckm_df()
check_file_exists(CKD_CSV)
ckd <- read.csv(CKD_CSV)[, c("seqn", "CKD")]
df <- merge(df, ckd, by.x = "SEQN", by.y = "seqn", all.x = TRUE)
df$CKD_binary <- ifelse(df$CKD == "yes", 1L, ifelse(df$CKD == "no", 0L, NA_integer_))

nhanes_design <- make_svy_design(df)

# ---- 1. BPS_ln -> CKD (Models 1-3) ----
bps_ckd <- lapply(names(COV_CKM), function(mname) {
  f <- as.formula(paste0("CKD_binary ~ BPS_ln + ", COV_CKM[[mname]]))
  fit <- survey::svyglm(f, design = nhanes_design, family = quasibinomial())
  r <- summary(fit)$coefficients["BPS_ln", ]
  est <- unname(r["Estimate"])
  se  <- unname(r["Std. Error"])
  data.frame(
    Model   = mname,
    OR      = exp(est),
    CI_low  = exp(est - 1.96 * se),
    CI_high = exp(est + 1.96 * se),
    P_value = unname(r["Pr(>|t|)"]),
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()

save_table(bps_ckd, "05a_bps_vs_ckd.csv")
cat("\n[05] BPS_ln -> CKD (Figure 2F):\n")
print(
  bps_ckd %>%
    mutate(OR_CI = sprintf("%.2f [%.2f, %.2f]", OR, CI_low, CI_high),
           P_value = signif(P_value, 4)) %>%
    select(Model, OR_CI, P_value),
  row.names = FALSE
)

# ---- 2. CKD -> LE8 score (Models 1-3) ----
ckd_le8 <- lapply(names(COV_LE8), function(mname) {
  f <- as.formula(paste0("LE8 ~ CKD_binary + ", COV_LE8[[mname]]))
  fit <- survey::svyglm(f, design = nhanes_design, family = gaussian())
  r <- summary(fit)$coefficients["CKD_binary", ]
  est <- unname(r["Estimate"])
  se  <- unname(r["Std. Error"])
  data.frame(
    Model   = mname,
    Beta    = est,
    CI_low  = est - 1.96 * se,
    CI_high = est + 1.96 * se,
    P_value = unname(r["Pr(>|t|)"]),
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()

save_table(ckd_le8, "05b_ckd_vs_le8.csv")
cat("\n[05] CKD -> LE8 score (Figure 2G):\n")
print(
  ckd_le8 %>%
    mutate(Beta_CI = sprintf("%.2f [%.2f, %.2f]", Beta, CI_low, CI_high),
           P_value = signif(P_value, 4)) %>%
    select(Model, Beta_CI, P_value),
  row.names = FALSE
)

# ---- 3. Forest plots (Figure 2F-G) ----
pd_f <- bps_ckd %>%
  mutate(
    Model = factor(Model, levels = rev(c("M1", "M2", "M3"))),
    Sig = P_value < 0.05,
    Txt = sprintf("%.2f [%.2f, %.2f]", OR, CI_low, CI_high),
    P_txt = ifelse(P_value < 0.001, "< 0.001", sprintf("%.3f", P_value))
  )

p_2f <- ggplot(pd_f, aes(x = OR, y = Model, color = Sig)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#64748B", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.2, linewidth = 0.65) +
  geom_point(size = 2.2) +
  geom_text(aes(x = OR, label = Txt), vjust = -0.9, size = 2.8, color = "#111827") +
  geom_text(aes(x = 1.32, label = P_txt), hjust = 0, size = 2.8, color = "#111827") +
  scale_color_manual(values = c("FALSE" = "#2E72A6", "TRUE" = "#C84B3B")) +
  coord_cartesian(xlim = c(0.75, 1.48), clip = "off") +
  labs(title = "F   BPS and CKD", x = "Odds Ratio", y = NULL) +
  theme_classic(base_size = 9.5) +
  theme(legend.position = "none", axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        plot.title = element_text(face = "bold", hjust = 0))

pd_g <- ckd_le8 %>%
  mutate(
    Model = factor(Model, levels = rev(c("M1", "M2", "M3"))),
    Sig = P_value < 0.05,
    Txt = sprintf("%.2f [%.2f, %.2f]", Beta, CI_low, CI_high),
    P_txt = ifelse(P_value < 0.001, "< 0.001", sprintf("%.3f", P_value))
  )

p_2g <- ggplot(pd_g, aes(x = Beta, y = Model, color = Sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.2, linewidth = 0.65) +
  geom_point(size = 2.2) +
  geom_text(aes(x = Beta, label = Txt), vjust = -0.9, size = 2.8, color = "#111827") +
  geom_text(aes(x = 0.4, label = P_txt), hjust = 0, size = 2.8, color = "#111827") +
  scale_color_manual(values = c("FALSE" = "#2E72A6", "TRUE" = "#C84B3B")) +
  coord_cartesian(xlim = c(-8.5, 2.2), clip = "off") +
  labs(title = "G   CKD and LE8 Score", x = expression(beta ~ "Coefficient"), y = NULL) +
  theme_classic(base_size = 9.5) +
  theme(legend.position = "none", axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        plot.title = element_text(face = "bold", hjust = 0))

save_pdf_plot(p_2f / p_2g, "Fig2FG_bps_ckd_le8.pdf", width = 5.4, height = 4.6)
