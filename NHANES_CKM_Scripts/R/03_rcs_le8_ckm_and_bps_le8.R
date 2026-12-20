# ==============================================================================
# 03_rcs_le8_ckm_and_bps_le8.R - Analysis (3): Survey-Weighted RCS (Figure 2A-C, E)
#   - LE8 score -> CKM 0 vs 1, 1 vs 2, 2 vs 3/4 (quasibinomial, 4 weighted knots)
#   - ln(BPS) -> LE8 score (gaussian, 4 weighted knots)
#   - Adjusted for LE8 Model 3 covariates (excluding smoke)
# ==============================================================================

suppressPackageStartupMessages({
  library(survey)
  library(Hmisc)
  library(ggplot2)
  library(patchwork)
})

df <- load_ckm_df()
covariates_rcs <- c("age", "sex", "eth", "marital", "PIR_level", "edu", "alcohol.user")
design_vars <- c("sdmvpsu", "sdmvstra", "wt")

weighted_quantile <- function(x, w, probs) {
  keep <- is.finite(x) & is.finite(w) & w > 0
  x <- x[keep]
  w <- w[keep]
  ord <- order(x)
  x <- x[ord]
  w <- w[ord]
  cw <- cumsum(w) / sum(w)
  vapply(probs, function(p) x[which(cw >= p)[1L]], numeric(1))
}

make_rcs_basis <- function(x, knots) {
  basis <- Hmisc::rcspline.eval(x, knots = knots, inclx = TRUE, norm = 2)
  colnames(basis) <- paste0("rcs", seq_len(ncol(basis)))
  basis
}

extract_wald_p <- function(model, terms) {
  test <- survey::regTermTest(model, reformulate(terms), method = "Wald")
  as.numeric(test$p)[1L]
}

curve_contrast <- function(model, grid, ref_val, knots, link = c("logit", "identity")) {
  link <- match.arg(link)
  gb <- make_rcs_basis(grid, knots)
  rb <- make_rcs_basis(ref_val, knots)
  db <- sweep(gb, 2L, as.numeric(rb), FUN = "-")
  sn <- colnames(gb)
  beta <- stats::coef(model)[sn]
  vcov_m <- stats::vcov(model)[sn, sn, drop = FALSE]
  est_link <- as.numeric(db %*% beta)
  se_link <- sqrt(pmax(rowSums((db %*% vcov_m) * db), 0))
  if (link == "logit") {
    data.frame(exposure = grid, estimate = exp(est_link),
               conf_low = exp(est_link - 1.96 * se_link),
               conf_high = exp(est_link + 1.96 * se_link))
  } else {
    data.frame(exposure = grid, estimate = est_link,
               conf_low = est_link - 1.96 * se_link,
               conf_high = est_link + 1.96 * se_link)
  }
}

fit_ckm_rcs <- function(data, lower_stages, upper_stages, label) {
  st <- as.character(data$CKM)
  ad <- data[st %in% c(lower_stages, upper_stages), , drop = FALSE]
  ad$outcome <- as.integer(as.character(ad$CKM) %in% upper_stages)
  ad <- ad[stats::complete.cases(ad[, c("outcome", "LE8", covariates_rcs, design_vars)]), , drop = FALSE]

  knots <- weighted_quantile(ad$LE8, ad$wt, c(0.05, 0.35, 0.65, 0.95))
  ref_val <- weighted_quantile(ad$LE8, ad$wt, 0.50)
  lims <- weighted_quantile(ad$LE8, ad$wt, c(0.01, 0.99))

  sb <- make_rcs_basis(ad$LE8, knots)
  ad[colnames(sb)] <- sb
  sn <- colnames(sb)

  des <- survey::svydesign(ids = ~sdmvpsu, strata = ~sdmvstra, weights = ~wt, nest = TRUE, data = ad)
  fit <- survey::svyglm(reformulate(c(sn, covariates_rcs), response = "outcome"),
                        design = des, family = quasibinomial(link = "logit"))
  p_all <- extract_wald_p(fit, sn)
  p_nl  <- extract_wald_p(fit, sn[-1L])
  curve <- curve_contrast(fit, seq(lims[1L], lims[2L], length.out = 240L), ref_val, knots, "logit")
  curve$analysis <- label

  list(
    curve = curve,
    reference = ref_val,
    summary = data.frame(
      analysis = label, N = nrow(ad), events = sum(ad$outcome == 1L),
      reference = ref_val, p_overall = p_all, p_nonlinear = p_nl,
      stringsAsFactors = FALSE
    )
  )
}

fit_bps_le8_rcs <- function(data) {
  ad <- data[stats::complete.cases(data[, c("LE8", "BPS_ln", covariates_rcs, design_vars)]), , drop = FALSE]
  knots <- weighted_quantile(ad$BPS_ln, ad$wt, c(0.05, 0.35, 0.65, 0.95))
  ref_val <- weighted_quantile(ad$BPS_ln, ad$wt, 0.50)
  lims <- weighted_quantile(ad$BPS_ln, ad$wt, c(0.01, 0.99))

  sb <- make_rcs_basis(ad$BPS_ln, knots)
  ad[colnames(sb)] <- sb
  sn <- colnames(sb)

  des <- survey::svydesign(ids = ~sdmvpsu, strata = ~sdmvstra, weights = ~wt, nest = TRUE, data = ad)
  fit <- survey::svyglm(reformulate(c(sn, covariates_rcs), response = "LE8"),
                        design = des, family = gaussian())
  p_all <- extract_wald_p(fit, sn)
  p_nl  <- extract_wald_p(fit, sn[-1L])
  curve <- curve_contrast(fit, seq(lims[1L], lims[2L], length.out = 240L), ref_val, knots, "identity")
  curve$analysis <- "ln(BPS) vs LE8"

  list(
    curve = curve,
    reference = ref_val,
    summary = data.frame(
      analysis = "ln(BPS) vs LE8", N = nrow(ad), events = NA_integer_,
      reference = ref_val, p_overall = p_all, p_nonlinear = p_nl,
      stringsAsFactors = FALSE
    )
  )
}

res_01  <- fit_ckm_rcs(df, "CKM 0", "CKM 1", "CKM 0 vs 1")
res_12  <- fit_ckm_rcs(df, "CKM 1", "CKM 2", "CKM 1 vs 2")
res_234 <- fit_ckm_rcs(df, "CKM 2", c("CKM 3", "CKM 4"), "CKM 2 vs 3/4")
res_bps <- fit_bps_le8_rcs(df)

rcs_summary <- bind_rows(res_01$summary, res_12$summary, res_234$summary, res_bps$summary)
rcs_curves  <- bind_rows(res_01$curve, res_12$curve, res_234$curve, res_bps$curve)
save_table(rcs_summary, "03a_rcs_summary.csv")
save_table(rcs_curves,  "03b_rcs_curves.csv")

cat("\n[03] RCS summary (Figure 2A-C, E):\n")
print(rcs_summary, row.names = FALSE)

# ---- Plots (Figure 2A-C, E) ----
fmt_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))

plot_rcs_panel <- function(res, title_txt, xlab, ylab, y_ref, is_log = TRUE) {
  ann <- paste0("P-overall ", fmt_p(res$summary$p_overall),
                "\nP-nonlinear ", fmt_p(res$summary$p_nonlinear))
  p <- ggplot(res$curve, aes(x = exposure, y = estimate)) +
    geom_ribbon(aes(ymin = conf_low, ymax = conf_high), fill = "#A9CBE3", alpha = 0.55) +
    geom_line(color = "#2369A1", linewidth = 0.8) +
    geom_hline(yintercept = y_ref, linetype = "dashed", color = "#4B5563", linewidth = 0.4) +
    geom_vline(xintercept = res$reference, linetype = "dotted", color = "#2369A1", linewidth = 0.4) +
    annotate("text", x = -Inf, y = Inf, label = ann, hjust = -0.06, vjust = 1.15, size = 2.8) +
    labs(title = title_txt, x = xlab, y = ylab) +
    theme_classic(base_size = 9.5) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 10))
  if (is_log) p <- p + scale_y_log10(labels = scales::label_number(accuracy = 0.01))
  p
}

p_2a <- plot_rcs_panel(res_01,  "A   CKM 0 vs 1",  "LE8 score", "Odds ratio (95% CI)", 1, TRUE)
p_2b <- plot_rcs_panel(res_12,  "B   CKM 1 vs 2",  "LE8 score", "Odds ratio (95% CI)", 1, TRUE)
p_2c <- plot_rcs_panel(res_234, "C   CKM 2 vs 3/4", "LE8 score", "Odds ratio (95% CI)", 1, TRUE)
p_2e <- plot_rcs_panel(res_bps, "E   ln(BPS) and LE8 score", "ln(BPS concentration)",
                       "Difference in LE8 score (95% CI)", 0, FALSE)

p_rcs_all <- (p_2a | p_2b) / (p_2c | p_2e)
save_pdf_plot(p_rcs_all, "Fig2ABCE_rcs_combined.pdf", width = 8.2, height = 6.8)
