# ==============================================================================
# 02_pcp_mixture_qgcomp.R - Analysis (2): PCP Mixture & Advanced CKM (Figure 1C)
#   - Five continuous PCPs (BPS, BPA, BP3, MeP, 2,5-DCP; PrP & 2,4-DCP excluded
#     for collinearity with MeP and 2,5-DCP, respectively)
#   - Adjusted for Model 3 CKM covariates + 4 binary low-detection PCPs
#   - Mean-scaled NHANES weights incorporated into conditional qgcomp & joint GLM
# ==============================================================================

suppressPackageStartupMessages({
  library(qgcomp)
  library(dplyr)
  library(ggplot2)
})

df <- load_ckm_df()

cont_vars  <- c("BPS_ln", "BPA_ln", "BP3_ln", "MeP_ln", "X25_DCP_ln")
binary_adj <- c("BuP_binary", "EtP_binary", "BPF_binary", "TCC_binary")
base_cov   <- c("age", "sex", "eth", "marital", "PIR_level", "edu", "alcohol.user", "smoke")

needed_cols <- c("CKM_binary_num", "sdmvpsu", "wt", cont_vars, binary_adj, base_cov)
dq <- na.omit(df[, needed_cols])
dq$wt_scaled <- dq$wt / mean(dq$wt)

cov_formula <- as.formula(paste0(
  "CKM_binary_num ~ ", paste(c(cont_vars, binary_adj, base_cov), collapse = " + ")
))

# ---- 1. Conditional weighted qgcomp (delta method 95% CI) ----
fit_qg <- qgcomp::qgcomp.glm.noboot(
  f = cov_formula,
  data = dq,
  expnms = cont_vars,
  q = 4,
  family = binomial(),
  weights = dq$wt_scaled
)

ct_qg <- summary(fit_qg)$coefficients
psi <- ct_qg[rownames(ct_qg) == "psi1", ]
overall_df <- data.frame(
  N       = nrow(dq),
  OR      = exp(unname(psi["Estimate"])),
  CI_low  = exp(unname(psi["Lower CI"])),
  CI_high = exp(unname(psi["Upper CI"])),
  P_value = unname(psi["Pr(>|z|)"]),
  stringsAsFactors = FALSE
)
save_table(overall_df, "02a_qgcomp_overall.csv")

# ---- 2. Relative weights from quartile-coded weighted joint GLM ----
for (v in cont_vars) {
  dq[[paste0(v, "_q")]] <- as.numeric(cut(
    dq[[v]],
    breaks = quantile(dq[[v]], probs = seq(0, 1, length.out = 5), na.rm = TRUE),
    include.lowest = TRUE,
    labels = FALSE
  )) - 1
}

q_names <- paste0(cont_vars, "_q")
joint_f <- as.formula(paste0(
  "CKM_binary_num ~ ", paste(c(q_names, binary_adj, base_cov), collapse = " + ")
))
jm <- glm(joint_f, data = dq, family = binomial(), weights = dq$wt_scaled)
jcoef <- summary(jm)$coefficients
q_c <- jcoef[rownames(jcoef) %in% q_names, , drop = FALSE]
abs_sum <- sum(abs(q_c[, "Estimate"]))
rel_wt <- q_c[, "Estimate"] / abs_sum
raw_var <- gsub("_q$", "", rownames(q_c))

weights_df <- data.frame(
  Variable  = raw_var,
  Label     = unname(CHEM_LABELS[raw_var]),
  Beta      = unname(q_c[, "Estimate"]),
  P_value   = unname(q_c[, "Pr(>|z|)"]),
  Weight    = unname(rel_wt),
  Direction = ifelse(rel_wt > 0, "Risk", "Protective"),
  stringsAsFactors = FALSE
) %>% arrange(Weight)

save_table(weights_df, "02b_qgcomp_weights.csv")

cat("\n[02] Weighted qgcomp overall effect (N =", nrow(dq), "):\n")
print(overall_df, row.names = FALSE)
cat("\n[02] Relative weights (Figure 1C):\n")
print(weights_df[, c("Label", "Weight", "Direction", "P_value")], row.names = FALSE)

# ---- 3. Bar plot (Figure 1C) ----
tau <- 1 / length(cont_vars)
weights_df$Label <- factor(weights_df$Label, levels = weights_df$Label)

p_qg <- ggplot(weights_df, aes(x = Label, y = Weight, fill = Direction)) +
  geom_col(width = 0.65) +
  geom_hline(yintercept =  tau, linetype = "dashed", color = "#E15759", linewidth = 0.5) +
  geom_hline(yintercept = -tau, linetype = "dashed", color = "#E15759", linewidth = 0.5) +
  geom_text(
    aes(
      label = sprintf("%.3f", Weight),
      y = ifelse(Weight >= 0, Weight + 0.025, Weight - 0.025)
    ),
    size = 3.1,
    color = "#111827"
  ) +
  scale_fill_manual(values = c("Protective" = "#3B629B", "Risk" = "#B83B3A")) +
  coord_cartesian(ylim = c(min(weights_df$Weight) - 0.08, max(weights_df$Weight) + 0.08)) +
  labs(title = "C   Mixture Relative Weights (qgcomp)", x = NULL, y = "Relative Weight") +
  theme_minimal(base_size = 10) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "top",
    axis.text.x = element_text(angle = 30, hjust = 1, face = "bold", color = "#111827"),
    plot.title = element_text(face = "bold", hjust = 0)
  )

save_pdf_plot(p_qg, "Fig1C_qgcomp_weights.pdf", width = 4.6, height = 4.6)
