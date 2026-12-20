# ==============================================================================
# 07_rbc_ckm_kidney.R - Analysis (7): 5 Erythrocyte Phenotypes (Figure 7A-B)
#   - Strictly retains ONLY the 5 traits and endpoints shown in the final figure:
#       Traits: RDW, MCV, LDH, RBC, HGB
#       Panel A (15 tests): Advanced CKM (WTSAF2YR), eGFR & UACR (WTMEC2YR)
#       Panel B (20 tests): Adjacent CKM stages (1 vs 0, 2 vs 1, 3 vs 2, 4 vs 3)
#   - Model 3 covariates only; BH FDR controlled within Panel A (15) & Panel B (20)
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(survey)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(ragg)
})

check_file_exists(RBC_RDS)
d <- readRDS(RBC_RDS)

traits5 <- c("RDW", "MCV", "LDH", "RBC", "HGB")
units5  <- c(RDW = "%", MCV = "fL", LDH = "U/L", RBC = "10^6/uL", HGB = "g/dL")
m3_covs <- c("AgeGroup", "Sex", "Race", "Marital", "PIR", "Education", "Smoking", "Alcohol", "Activity")

stopifnot(!anyDuplicated(d$SEQN), all(c(m3_covs, traits5, "eGFR", "UACR") %in% names(d)))

d[, complete := adult & complete.cases(.SD), .SDcols = m3_covs]
d[, ckm_ok := complete & !is.na(stage) & is.finite(wtF) & wtF > 0]

make_rbc_design <- function(wt_col) {
  z <- d[is.finite(get(wt_col)) & get(wt_col) > 0]
  survey::svydesign(
    ids = ~SDMVPSU,
    strata = ~SDMVSTRA,
    weights = reformulate(wt_col),
    data = as.data.frame(z),
    nest = TRUE
  )
}

designs <- list(fasting = make_rbc_design("wtF"), MEC = make_rbc_design("wtM"))

# Survey-weighted population SD per sample group and phenotype
scales_dt <- rbindlist(lapply(names(designs), function(grp) {
  z <- designs[[grp]]$variables
  take <- if (grp == "fasting") z$ckm_ok else z$complete
  w <- if (grp == "fasting") z$wtF else z$wtM
  rbindlist(lapply(traits5, function(v) {
    idx <- which(take & is.finite(z[[v]]))
    x <- z[[v]][idx]
    mu <- weighted.mean(x, w[idx])
    sd_w <- sqrt(weighted.mean((x - mu)^2, w[idx]))
    data.table(sample = grp, trait = v, unit = units5[[v]], N_scale = length(idx), mean = mu, SD = sd_w)
  }))
}))

comparisons <- list(
  Advanced = list(0:2, 3:4),
  S1_0     = list(0, 1),
  S2_1     = list(1, 2),
  S3_2     = list(2, 3),
  S4_3     = list(3, 4)
)

fit_one <- function(endpoint, v) {
  is_ckm <- endpoint %in% names(comparisons)
  grp <- if (is_ckm) "fasting" else "MEC"
  des <- designs[[grp]]
  z <- des$variables
  sc <- scales_dt[sample == grp & trait == v]
  x <- (z[[v]] - sc$mean) / sc$SD

  if (is_ckm) {
    pair <- comparisons[[endpoint]]
    y <- as.integer(z$stage %in% pair[[2]])
    take <- z$ckm_ok & z$stage %in% unlist(pair)
    fam <- quasibinomial(link = "logit")
    eff_unit <- "OR"
    conv <- exp
  } else {
    y <- switch(endpoint, eGFR = z$eGFR, UACR = log(z$UACR))
    take <- z$complete
    fam <- gaussian()
    eff_unit <- if (endpoint == "eGFR") "mL/min/1.73 m²" else "% difference"
    conv <- if (endpoint == "eGFR") identity else function(b) 100 * expm1(b)
  }

  idx <- which(take & is.finite(x) & is.finite(y))
  sub_des <- des[idx, ]
  sub_des$variables$x <- x[idx]
  sub_des$variables$y <- y[idx]

  fit <- survey::svyglm(reformulate(c("x", m3_covs), response = "y"), design = sub_des, family = fam)
  df_res <- df.residual(fit)
  b  <- unname(coef(fit)["x"])
  se <- sqrt(vcov(fit)["x", "x"])
  ci <- conv(b + c(-1, 1) * qt(0.975, df_res) * se)

  data.table(
    endpoint = endpoint,
    trait = v,
    N = nobs(fit),
    events = if (is_ckm) sum(y[idx]) else NA_integer_,
    trait_SD = sc$SD,
    effect_unit = eff_unit,
    estimate = conv(b),
    low = ci[1],
    high = ci[2],
    p = 2 * pt(-abs(b / se), df_res)
  )
}

# ---- Panel A: Cardiorenal endpoints (5 traits x 3 outcomes = 15 tests) ----
res_a <- rbindlist(lapply(c("Advanced", "eGFR", "UACR"), function(ep) {
  rbindlist(lapply(traits5, function(v) fit_one(ep, v)))
}))
res_a[, q_fdr := p.adjust(p, method = "BH")]
save_table(res_a, "07a_rbc_cardiorenal.csv")

# ---- Panel B: Adjacent CKM stages (5 traits x 4 transitions = 20 tests) ----
res_b <- rbindlist(lapply(c("S1_0", "S2_1", "S3_2", "S4_3"), function(ep) {
  rbindlist(lapply(traits5, function(v) fit_one(ep, v)))
}))
res_b[, q_fdr := p.adjust(p, method = "BH")]
save_table(res_b, "07b_rbc_ckm_adjacent.csv")

cat("\n[07] Panel A Cardiorenal (15 tests, BH FDR):\n")
print(res_a[, .(endpoint, trait, N, estimate = round(estimate, 3), p = signif(p, 3), q_fdr = signif(q_fdr, 3))])
cat("\n[07] Panel B Adjacent CKM stages (20 tests, BH FDR):\n")
print(res_b[, .(endpoint, trait, N, events, OR = round(estimate, 3), low = round(low, 3), high = round(high, 3), q_fdr = signif(q_fdr, 3))])

# ---- Combined Figure 7A-B ----
trait_group_map <- c(
  RDW = "Erythrocyte\nmorphology",
  MCV = "Erythrocyte\nmorphology",
  LDH = "Cellular\ninjury",
  RBC = "Erythroid count\n& hemoglobin",
  HGB = "Erythroid count\n& hemoglobin"
)
group_levels <- c("Erythrocyte\nmorphology", "Cellular\ninjury", "Erythroid count\n& hemoglobin")
cat_levels <- c(
  "Positive / adverse (FDR q < 0.05)",
  "Inverse association (FDR q < 0.05)",
  "Not significant (FDR q \u2265 0.05)"
)

df_a <- as_tibble(res_a) %>%
  mutate(
    path_sign = case_when(
      endpoint == "Advanced" ~ ifelse(estimate >= 1, 1, -1),
      endpoint == "eGFR"     ~ ifelse(estimate <= 0, 1, -1),
      TRUE                   ~ ifelse(estimate >= 0, 1, -1)
    ),
    is_sig = q_fdr < 0.05,
    assoc_cat = factor(case_when(
      is_sig & path_sign > 0 ~ cat_levels[1],
      is_sig & path_sign < 0 ~ cat_levels[2],
      TRUE                   ~ cat_levels[3]
    ), levels = cat_levels),
    egfr_disp = ifelse(abs(-estimate) < 0.005, 0, -estimate),
    val_raw = case_when(
      endpoint == "Advanced" ~ sprintf("%.2f", estimate),
      endpoint == "eGFR"     ~ sprintf("%+.2f", egfr_disp),
      endpoint == "UACR"     ~ sprintf("%+.1f%%", estimate)
    ),
    val_clean = gsub("-", "\u2212", val_raw, fixed = TRUE),
    cell_label = ifelse(is_sig, paste0(val_clean, "*"), val_clean),
    text_color = ifelse(is_sig, "#FFFFFF", "#4B5563"),
    text_face  = ifelse(is_sig, "bold", "plain"),
    trait_label = factor(trait, levels = rev(traits5)),
    trait_group = factor(unname(trait_group_map[trait]), levels = group_levels),
    outcome_label = factor(
      case_when(
        endpoint == "Advanced" ~ "Advanced CKM\n(OR)",
        endpoint == "eGFR"     ~ "\u2212eGFR\u2020\n(mL/min/1.73 m\u00B2)",
        endpoint == "UACR"     ~ "UACR\n(%)"
      ),
      levels = c("Advanced CKM\n(OR)", "\u2212eGFR\u2020\n(mL/min/1.73 m\u00B2)", "UACR\n(%)")
    )
  )

comp_map <- c(S1_0 = "Stage 1 vs. 0", S2_1 = "Stage 2 vs. 1", S3_2 = "Stage 3 vs. 2", S4_3 = "Stage 4 vs. 3")
df_b <- as_tibble(res_b) %>%
  mutate(
    is_sig = q_fdr < 0.05,
    assoc_cat = factor(case_when(
      is_sig & estimate > 1 ~ cat_levels[1],
      is_sig & estimate < 1 ~ cat_levels[2],
      TRUE                  ~ cat_levels[3]
    ), levels = cat_levels),
    or_label = sprintf("%.2f", estimate),
    trait_label = factor(trait, levels = rev(traits5)),
    trait_group = factor(unname(trait_group_map[trait]), levels = group_levels),
    comp_label = factor(unname(comp_map[endpoint]), levels = unname(comp_map))
  )

stopifnot(
  sum(df_a$assoc_cat == cat_levels[1]) == 7L,
  sum(df_a$assoc_cat == cat_levels[2]) == 5L,
  sum(df_a$assoc_cat == cat_levels[3]) == 3L,
  sum(df_b$assoc_cat == cat_levels[1]) == 6L,
  sum(df_b$assoc_cat == cat_levels[2]) == 3L,
  sum(df_b$assoc_cat == cat_levels[3]) == 11L
)

fill_pal <- setNames(c("#C84B3B", "#2E72A6", "#EFF2F5"), cat_levels)
line_pal <- setNames(c("#C84B3B", "#2E72A6", "#94A3B8"), cat_levels)

p_a <- ggplot(df_a, aes(x = outcome_label, y = trait_label, fill = assoc_cat)) +
  geom_tile(color = "#FFFFFF", linewidth = 0.85) +
  geom_text(aes(label = cell_label, color = text_color, fontface = text_face), family = "Arial", size = 2.85) +
  scale_color_identity() +
  scale_fill_manual(
    name = NULL, values = fill_pal, limits = cat_levels, drop = FALSE,
    guide = guide_legend(nrow = 1, override.aes = list(color = "#94A3B8", linewidth = 0.35))
  ) +
  scale_x_discrete(position = "top", expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  facet_grid(trait_group ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(title = "A   Cardiorenal associations", x = NULL, y = NULL) +
  theme_minimal(base_size = 9, base_family = "Arial") +
  theme(
    plot.background = element_rect(fill = "#FFFFFF", color = NA),
    panel.background = element_rect(fill = "#FFFFFF", color = NA),
    panel.border = element_rect(color = "#222222", fill = NA, linewidth = 0.5),
    panel.grid = element_blank(),
    panel.spacing.y = unit(5, "pt"),
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text.y.left = element_text(angle = 0, hjust = 1, vjust = 0.5, size = 7.6, color = "#374151",
                                     lineheight = 1.12, margin = margin(l = 2, r = 6)),
    axis.text.x.top = element_text(size = 7.2, face = "bold", color = "#111827", lineheight = 1.15,
                                   margin = margin(t = 2, b = 4)),
    axis.text.y = element_text(size = 8.4, face = "bold", color = "#111827", margin = margin(r = 5)),
    axis.ticks = element_blank(),
    plot.title = element_text(size = 9.5, face = "bold", color = "#111827", hjust = 0, margin = margin(b = 6)),
    plot.title.position = "plot",
    plot.margin = margin(t = 4, r = 8, b = 4, l = 4)
  )

p_b <- ggplot(df_b, aes(x = estimate, y = trait_label)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#64748B", linewidth = 0.45) +
  geom_errorbarh(aes(xmin = low, xmax = high, color = assoc_cat), height = 0.16, linewidth = 0.55, show.legend = FALSE) +
  geom_point(aes(color = assoc_cat, fill = assoc_cat), shape = 21, size = 2.35, stroke = 0.45, show.legend = FALSE) +
  geom_text(
    data = df_b %>% filter(is_sig),
    aes(label = or_label, color = assoc_cat, hjust = ifelse(estimate > 1 & estimate < 1.28, 0.22, 0.5)),
    position = position_nudge(y = 0.29), family = "Arial", fontface = "bold", size = 2.35, show.legend = FALSE
  ) +
  scale_color_manual(values = line_pal, limits = cat_levels, guide = "none") +
  scale_fill_manual(values = line_pal, limits = cat_levels, guide = "none") +
  scale_x_log10(breaks = c(0.5, 1.0, 1.5), labels = c("0.5", "1.0", "1.5")) +
  coord_cartesian(xlim = c(0.38, 1.78)) +
  scale_y_discrete(expand = expansion(add = 0.5)) +
  facet_grid(trait_group ~ comp_label, scales = "free_y", space = "free_y") +
  labs(title = "B   Stage-specific associations", x = "Odds ratio per +1 SD (95% CI)", y = NULL) +
  theme_minimal(base_size = 9, base_family = "Arial") +
  theme(
    plot.background = element_rect(fill = "#FFFFFF", color = NA),
    panel.background = element_rect(fill = "#FAFAFA", color = NA),
    panel.border = element_rect(color = "#CBD5E1", fill = NA, linewidth = 0.45),
    panel.grid = element_blank(),
    panel.spacing = unit(5, "pt"),
    strip.background = element_blank(),
    strip.text.x = element_text(face = "bold", size = 7.8, color = "#111827", margin = margin(t = 2, b = 4)),
    strip.text.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_text(size = 7.3, color = "#374151", margin = margin(t = 2)),
    axis.ticks.x = element_line(color = "#475569", linewidth = 0.35),
    axis.ticks.length.x = unit(2.2, "pt"),
    axis.title.x = element_text(size = 7.8, face = "bold", color = "#111827", margin = margin(t = 4)),
    plot.title = element_text(size = 9.5, face = "bold", color = "#111827", hjust = 0, margin = margin(b = 6)),
    plot.title.position = "plot",
    plot.margin = margin(t = 4, r = 4, b = 4, l = 4)
  )

combined <- (p_a | p_b) +
  plot_layout(widths = c(1.18, 1.82), guides = "collect") +
  plot_annotation(
    caption = "\u2020 eGFR sign-reversed (\u2212\u03B2). BH FDR across 15 tests (A) and 20 tests (B); * q < 0.05.",
    theme = theme(
      plot.background = element_rect(fill = "#FFFFFF", color = NA),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.box = "horizontal",
      legend.text = element_text(size = 7.6, color = "#1F2937"),
      legend.key.size = unit(9, "pt"),
      legend.spacing.x = unit(10, "pt"),
      legend.margin = margin(t = 4, b = 0),
      plot.caption = element_text(size = 7.1, color = "#4B5563", hjust = 0.5, family = "Arial", margin = margin(t = 5, b = 0)),
      plot.margin = margin(t = 4, r = 6, b = 4, l = 4)
    )
  )

w_mm <- 185; h_mm <- 96
w_in <- w_mm / 25.4; h_in <- h_mm / 25.4

fig_pdf  <- file.path(OUT_FIGURES, "Fig7_RBC_CKM_combined.pdf")
fig_tiff <- file.path(OUT_FIGURES, "Fig7_RBC_CKM_combined.tiff")
fig_png  <- file.path(OUT_FIGURES, "Fig7_RBC_CKM_combined.png")

if (isTRUE(capabilities("aqua"))) {
  quartz(file = fig_pdf, type = "pdf", width = w_in, height = h_in, bg = "#FFFFFF")
} else {
  cairo_pdf(fig_pdf, width = w_in, height = h_in, bg = "#FFFFFF")
}
print(combined); dev.off()

ragg::agg_tiff(fig_tiff, width = w_mm, height = h_mm, units = "mm", res = 600, compression = "lzw", background = "#FFFFFF")
print(combined); dev.off()

ragg::agg_png(fig_png, width = w_mm, height = h_mm, units = "mm", res = 600, background = "#FFFFFF")
print(combined); dev.off()
