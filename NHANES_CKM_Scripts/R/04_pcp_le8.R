# ==============================================================================
# 04_pcp_le8.R - Analysis (4): 11 PCPs and LE8 Score (Figure 2D)
#   - Survey-weighted linear regression (Models 1-3, excluding smoke)
#   - Survey t-distribution 95% CIs via broom::tidy(conf.int = TRUE)
# ==============================================================================

suppressPackageStartupMessages({
  library(survey)
  library(broom)
  library(dplyr)
  library(ggplot2)
})

df <- load_ckm_df()
nhanes_design <- make_svy_design(df)

le8_res <- lapply(names(COV_LE8), function(mname) {
  cov_str <- COV_LE8[[mname]]
  lapply(CHEM_VARS_11, function(v) {
    f <- as.formula(paste0("LE8 ~ ", v, " + ", cov_str))
    fit <- survey::svyglm(f, design = nhanes_design, family = gaussian())
    broom::tidy(fit, conf.int = TRUE) %>%
      filter(term == v) %>%
      transmute(
        Model    = mname,
        Variable = v,
        Label    = unname(CHEM_LABELS[v]),
        Beta     = estimate,
        CI_low   = conf.low,
        CI_high  = conf.high,
        P_value  = p.value
      )
  }) %>% bind_rows()
}) %>% bind_rows()

save_table(le8_res, "04_pcp_vs_le8.csv")
cat("\n[04] PCPs vs LE8 score (Model 3; Figure 2D):\n")
print(
  le8_res %>%
    filter(Model == "M3") %>%
    mutate(Beta_CI = sprintf("%.2f [%.2f, %.2f]", Beta, CI_low, CI_high),
           P_value = signif(P_value, 4)) %>%
    select(Label, Beta_CI, P_value),
  row.names = FALSE
)

# ---- Forest plot (Figure 2D, Model 3) ----
pd <- le8_res %>%
  filter(Model == "M3") %>%
  mutate(
    Sig = P_value < 0.05,
    Label = factor(Label, levels = rev(Label)),
    Txt = sprintf("%.2f [%.2f, %.2f]%s", Beta, CI_low, CI_high, ifelse(Sig, "*", ""))
  )

p_2d <- ggplot(pd, aes(x = Beta, y = Label, color = Sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.22, linewidth = 0.65) +
  geom_point(size = 2.4) +
  geom_text(aes(x = CI_high, label = Txt), hjust = -0.08, size = 3.0, color = "#111827") +
  scale_color_manual(
    values = c("FALSE" = "#2E72A6", "TRUE" = "#C84B3B"),
    name = "significance"
  ) +
  coord_cartesian(xlim = c(-3.2, 6.2), clip = "off") +
  labs(title = "D   PCPs and LE8 Score (Model 3)", x = expression(beta ~ "Coefficient"), y = NULL) +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "top",
    axis.text.y = element_text(face = "bold", color = "#111827"),
    plot.title = element_text(face = "bold", hjust = 0),
    plot.margin = margin(8, 55, 8, 8)
  )

save_pdf_plot(p_2d, "Fig2D_pcp_le8.pdf", width = 5.6, height = 4.6)
