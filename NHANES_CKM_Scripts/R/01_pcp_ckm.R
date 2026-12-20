# ==============================================================================
# 01_pcp_ckm.R - Analysis (1): PCPs and CKM Syndrome (Figure 1A-B)
#   - Brant parallel-lines test across all 11 PCPs
#   - Survey-weighted ordinal logistic regression (svyolr, stages 0-4, 10 PCPs)
#   - Survey-weighted binary logistic regression (svyglm, stages 3-4 vs 0-2, 11 PCPs)
# ==============================================================================

suppressPackageStartupMessages({
  library(survey)
  library(MASS)
  library(brant)
  library(dplyr)
  library(ggplot2)
})

df <- load_ckm_df()
nhanes_design <- make_svy_design(df)

# ---- 1. Brant test for proportional odds assumption ----
brant_res <- lapply(CHEM_VARS_11, function(v) {
  f <- as.formula(paste0("CKM_ordered ~ ", v))
  fit <- MASS::polr(f, data = df, Hess = TRUE)
  bt <- suppressMessages(brant::brant(fit))
  data.frame(
    Variable = v,
    Label    = unname(CHEM_LABELS[v]),
    X2       = unname(bt["Omnibus", "X2"]),
    df       = unname(bt["Omnibus", "df"]),
    P_brant  = unname(bt["Omnibus", "probability"]),
    Pass     = unname(bt["Omnibus", "probability"]) >= 0.05,
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()

save_table(brant_res, "01a_brant_test.csv")
cat("\n[01] Brant parallel-lines test (BP3 excluded if P < 0.05):\n")
print(brant_res[, c("Label", "X2", "df", "P_brant", "Pass")], row.names = FALSE)

# ---- 2. Survey-weighted ordinal logistic regression (10 PCPs, Model 3) ----
ord_res <- lapply(CHEM_VARS_10_ORD, function(v) {
  f <- as.formula(paste0("CKM_ordered ~ ", v, " + ", COV_CKM$M3))
  fit <- tryCatch(survey::svyolr(f, design = nhanes_design), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  ct <- summary(fit)$coefficients
  if (!(v %in% rownames(ct))) return(NULL)
  r <- ct[v, ]
  est <- unname(r["Value"])
  se  <- unname(r["Std. Error"])
  p   <- 2 * pnorm(-abs(unname(r["t value"])))
  data.frame(
    Variable = v,
    Label    = unname(CHEM_LABELS[v]),
    OR       = exp(est),
    CI_low   = exp(est - 1.96 * se),
    CI_high  = exp(est + 1.96 * se),
    P_value  = p,
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()

save_table(ord_res, "01b_pcp_vs_ckm_ordered.csv")
cat("\n[01] Ordinal CKM (Stages 0-4, Model 3; Figure 1A):\n")
print(
  ord_res %>%
    arrange(desc(OR)) %>%
    mutate(OR_CI = sprintf("%.2f [%.2f, %.2f]", OR, CI_low, CI_high),
           P_value = signif(P_value, 4)) %>%
    select(Label, OR_CI, P_value),
  row.names = FALSE
)

# ---- 3. Survey-weighted binary logistic regression (11 PCPs, Models 1-3) ----
bin_res <- lapply(names(COV_CKM), function(mname) {
  cov_str <- COV_CKM[[mname]]
  lapply(CHEM_VARS_11, function(v) {
    f <- as.formula(paste0("CKM_binary_num ~ ", v, " + ", cov_str))
    fit <- survey::svyglm(f, design = nhanes_design, family = quasibinomial(link = "logit"))
    sm <- summary(fit)$coefficients
    r <- sm[v, ]
    est <- unname(r["Estimate"])
    se  <- unname(r["Std. Error"])
    data.frame(
      Model    = mname,
      Variable = v,
      Label    = unname(CHEM_LABELS[v]),
      OR       = exp(est),
      CI_low   = exp(est - 1.96 * se),
      CI_high  = exp(est + 1.96 * se),
      P_value  = unname(r["Pr(>|t|)"]),
      stringsAsFactors = FALSE
    )
  }) %>% bind_rows()
}) %>% bind_rows()

save_table(bin_res, "01c_pcp_vs_ckm_binary.csv")
cat("\n[01] Advanced CKM (Stages 3-4 vs 0-2, Model 3; Figure 1B):\n")
print(
  bin_res %>%
    filter(Model == "M3") %>%
    arrange(desc(OR)) %>%
    mutate(OR_CI = sprintf("%.2f [%.2f, %.2f]", OR, CI_low, CI_high),
           P_value = signif(P_value, 4)) %>%
    select(Label, OR_CI, P_value),
  row.names = FALSE
)

# ---- 4. Forest plots (Figure 1A and Figure 1B) ----
plot_or_forest <- function(dat, title_txt, filename, xlim_vals) {
  pd <- dat %>%
    mutate(
      Sig = P_value < 0.05,
      Label = factor(Label, levels = Label[order(OR)]),
      Txt = sprintf("%.2f [%.2f, %.2f]%s", OR, CI_low, CI_high, ifelse(Sig, "*", ""))
    )
  p <- ggplot(pd, aes(x = OR, y = Label, color = Sig)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "#C84B3B", linewidth = 0.5) +
    geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.22, linewidth = 0.65) +
    geom_point(size = 2.4) +
    geom_text(aes(x = CI_high, label = Txt), hjust = -0.08, size = 3.0, color = "#111827") +
    scale_color_manual(
      values = c("FALSE" = "#2E72A6", "TRUE" = "#C84B3B"),
      labels = c("FALSE" = "FALSE", "TRUE" = "TRUE"),
      name = "significance"
    ) +
    coord_cartesian(xlim = xlim_vals, clip = "off") +
    labs(title = title_txt, x = "Odds Ratio with 95% CI", y = NULL) +
    theme_minimal(base_size = 10) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position = "top",
      axis.text.y = element_text(face = "bold", color = "#111827"),
      plot.title = element_text(face = "bold", hjust = 0),
      plot.margin = margin(8, 55, 8, 8)
    )
  save_pdf_plot(p, filename, width = 5.4, height = 4.6)
}

plot_or_forest(ord_res, "A   PCPs and Ordinal CKM (Stages 0-4)", "Fig1A_pcp_ckm_ordered.pdf", c(0.5, 1.55))
plot_or_forest(filter(bin_res, Model == "M3"), "B   PCPs and Advanced CKM (Stages 3-4)", "Fig1B_pcp_ckm_binary.pdf", c(0.45, 2.05))
