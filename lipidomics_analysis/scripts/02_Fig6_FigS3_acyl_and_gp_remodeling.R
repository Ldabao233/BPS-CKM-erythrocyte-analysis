#!/usr/bin/env Rscript
# ==============================================================================
# Core Script 02: Figure 6A-E & Figure S3A-B
# Pure Ester/Amide Acyl-Chain Remodeling, PE-P Indexes, Anionic GP & LysoPL Balance
# Run from repository root: Rscript scripts/02_Fig6_FigS3_acyl_and_gp_remodeling.R
# ==============================================================================

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
})

base_dir <- "data"
out_dir  <- "outputs/Fig6_FigS3"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

grp_levels <- c("Control", "BPS", "CHO")
grp_colors <- c("Control" = "#9381C4", "BPS" = "#56A3D9", "CHO" = "#EE7B5A")
samples    <- c("C1","C2","C3","C4","C5","B1","B2","B3","B4","B5","H1","H2","H3","H4","H5")
sample_grp <- factor(rep(grp_levels, each = 5), levels = grp_levels)
names(sample_grp) <- samples

p_to_star <- function(p) {
  case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns")
}

base_theme <- function(base_size = 8.8) {
  theme_classic(base_size = base_size, base_family = "Helvetica") +
    theme(
      axis.title = element_text(face = "bold", size = base_size - 0.3, color = "#1A1A1A"),
      axis.text = element_text(size = base_size - 1.2, color = "#222222"),
      axis.line = element_line(linewidth = 0.42, color = "#222222"),
      axis.ticks = element_line(linewidth = 0.36, color = "#222222"),
      strip.background = element_rect(fill = "#F3F4F6", color = "#D0D5DD", linewidth = 0.35),
      strip.text = element_text(face = "bold", size = base_size - 1.0, color = "#1A1A1A", margin = margin(t = 2, b = 2)),
      plot.margin = margin(4, 5, 4, 5)
    )
}

# 1. Load data & vectorized extraction of ester/amide fatty acyl chains ONLY
dl <- read_excel(file.path(base_dir, "lipid_levels.xlsx"), na = c("", "-", "NA", "N/A")) %>%
  mutate(across(all_of(samples), ~ replace_na(as.numeric(.x), 0)))

mat <- as.matrix(dl[, samples])
excl_cls2 <- c("Cholesterol", "BA", "CoQ", "Eicosanoid", "SPH", "LPC-O", "LPE-P")
base_tbl  <- dl %>% filter(!(`Class II` %in% excl_cls2))

fa_df <- bind_rows(
  base_tbl %>% filter(`Class I` == "SP") %>%
    mutate(Chain = str_match(Compounds, "/([0-9]+:[0-9]+)")[, 2]) %>% filter(!is.na(Chain)),
  base_tbl %>% filter(`Class II` == "CAR") %>%
    mutate(Chain = str_match(Compounds, "C([0-9]+:[0-9]+)")[, 2]) %>% filter(!is.na(Chain)),
  base_tbl %>% filter(`Class I` != "SP", `Class II` != "CAR") %>%
    mutate(inside = str_match(Compounds, "\\((.*)\\)")[, 2], tokens = str_split(inside, "[_/]")) %>%
    unnest(tokens) %>% filter(!str_detect(tokens, "^[OP]-")) %>%
    mutate(Chain = str_extract(tokens, "[0-9]+:[0-9]+")) %>%
    filter(!is.na(Chain), Chain != "0:0") %>% select(-inside, -tokens)
) %>%
  mutate(C = as.numeric(str_extract(Chain, "^[0-9]+")),
         DB = as.numeric(str_extract(Chain, "[0-9]+$")))

# 2. Global fatty acyl pool & PE-P sn-2 oxidation/unsaturation indexes (Li et al.)
compute_pool_metrics <- function(sub_df, label) {
  fs <- sub_df %>% group_by(Chain, C, DB) %>% summarise(across(all_of(samples), sum), .groups = "drop")
  m <- as.matrix(fs[, samples])
  tot <- colSums(m)
  pct <- sweep(m, 2, tot, "/") * 100
  p_db <- lapply(1:6, function(d) colSums(pct[fs$DB == d, , drop = FALSE]))

  metrics <- list(
    "Total FA (10^3 nmol/g)" = tot / 1000,
    "SFA (10^3 nmol/g)"      = colSums(m[fs$DB == 0, , drop = FALSE]) / 1000,
    "MUFA (10^3 nmol/g)"     = colSums(m[fs$DB == 1, , drop = FALSE]) / 1000,
    "PUFA (10^3 nmol/g)"     = colSums(m[fs$DB >= 2, , drop = FALSE]) / 1000,
    "Unsaturation Index"     = colSums(pct * fs$DB),
    "Peroxidation Index"     = p_db[[1]] * 0.025 + p_db[[2]] + p_db[[3]] * 2 + p_db[[4]] * 4 + p_db[[5]] * 6 + p_db[[6]] * 8
  )
  bind_rows(lapply(names(metrics), function(nm) {
    tibble(Pool = label, Metric = nm, Sample = samples, Group = sample_grp[samples], Value = as.numeric(metrics[[nm]]))
  }))
}

pool_all <- compute_pool_metrics(fa_df, "Global Pure Acyl Pool")
pool_pep <- compute_pool_metrics(fa_df %>% filter(`Class II` == "PE-P"), "PE-P sn-2 Acyl Pool")

# 3. Subclass contributions (%) to net global PUFA change (Figure 6B)
sub_pufa <- fa_df %>%
  filter(DB >= 2) %>%
  group_by(`Class I`, `Class II`) %>%
  summarise(Species_N = n_distinct(Index), across(all_of(samples), sum), .groups = "drop")

spm <- as.matrix(sub_pufa[, samples])
tot_pufa <- colSums(spm)
d_bps_tot <- mean(tot_pufa[6:10]) - mean(tot_pufa[1:5])
d_cho_tot <- mean(tot_pufa[11:15]) - mean(tot_pufa[1:5])

pufa_contrib <- tibble(
  ClassI = sub_pufa$`Class I`, ClassII = sub_pufa$`Class II`, Species_N = sub_pufa$Species_N,
  Ctrl_nmol = rowMeans(spm[, 1:5]), BPS_nmol = rowMeans(spm[, 6:10]), CHO_nmol = rowMeans(spm[, 11:15]),
  Contrib_BPS_pct = (BPS_nmol - Ctrl_nmol) / d_bps_tot * 100,
  Contrib_CHO_pct = (CHO_nmol - Ctrl_nmol) / d_cho_tot * 100
) %>% arrange(desc(Contrib_BPS_pct))

write.csv(pufa_contrib, file.path(out_dir, "Fig6B_Subclass_PUFA_Contributions.csv"), row.names = FALSE)

# 4. PE-P, anionic GP (PI, PS, PA), and LysoPL/GP compositional ratios (Figure 6C, 6E, S3B)
cls2_sum <- function(cls) colSums(mat[dl$`Class II` %in% cls, , drop = FALSE])
cls1_sum <- function(cls) colSums(mat[dl$`Class I` %in% cls, , drop = FALSE])

PE <- cls2_sum("PE"); PEP <- cls2_sum("PE-P"); PEO <- cls2_sum("PE-O")
PI <- cls2_sum("PI"); PS  <- cls2_sum("PS");   PA  <- cls2_sum("PA")
LPE <- cls2_sum("LPE"); GP <- cls1_sum("GP")
Lyso_tot <- cls2_sum(c("LPC", "LPE", "LPC-O", "LPE-P", "LPS", "LPI", "LPA"))

gp_metrics <- list(
  "Total PE-P (10^3 nmol/g)" = PEP / 1000,
  "Total PI (10^3 nmol/g)"   = PI / 1000,
  "Total PS (10^3 nmol/g)"   = PS / 1000,
  "Total PA (10^3 nmol/g)"   = PA / 1000,
  "PA / GP (%)"              = PA / GP * 100,
  "(PI+PS+PA) / GP (%)"      = (PI + PS + PA) / GP * 100,
  "LPE (10^3 nmol/g)"        = LPE / 1000,
  "LPE / Total PE (%)"       = LPE / (PE + PEP + PEO) * 100,
  "LysoPL (10^3 nmol/g)"     = Lyso_tot / 1000,
  "Total GP (10^3 nmol/g)"   = GP / 1000,
  "LysoPL / Total GP (%)"    = Lyso_tot / GP * 100
)

gp_long <- bind_rows(lapply(names(gp_metrics), function(nm) {
  tibble(Pool = "GP Remodeling", Metric = nm, Sample = samples, Group = sample_grp[samples], Value = as.numeric(gp_metrics[[nm]]))
}))

# Individual whole-lipidome PUFAs (Figure S3A)
ind_pufa_long <- fa_df %>%
  filter(Chain %in% c("20:3", "22:4", "22:5", "18:3")) %>%
  group_by(Chain) %>%
  summarise(across(all_of(samples), sum), .groups = "drop") %>%
  pivot_longer(all_of(samples), names_to = "Sample", values_to = "Value") %>%
  transmute(Pool = "Individual PUFAs", Metric = paste0("C", Chain, " (10^3 nmol/g)"),
            Sample, Group = sample_grp[Sample], Value = Value / 1000)

all_metrics_long <- bind_rows(pool_all, pool_pep, gp_long, ind_pufa_long)

summary_stats <- all_metrics_long %>%
  group_by(Pool, Metric) %>%
  summarise(
    Ctrl_Mean = mean(Value[Group == "Control"]), Ctrl_SD = sd(Value[Group == "Control"]),
    BPS_Mean  = mean(Value[Group == "BPS"]),     BPS_SD  = sd(Value[Group == "BPS"]),
    CHO_Mean  = mean(Value[Group == "CHO"]),     CHO_SD  = sd(Value[Group == "CHO"]),
    MW_p_BPS_vs_Ctrl = wilcox.test(Value[Group == "BPS"], Value[Group == "Control"], exact = TRUE)$p.value,
    MW_p_CHO_vs_Ctrl = wilcox.test(Value[Group == "CHO"], Value[Group == "Control"], exact = TRUE)$p.value,
    MW_p_BPS_vs_CHO  = wilcox.test(Value[Group == "BPS"], Value[Group == "CHO"], exact = TRUE)$p.value,
    .groups = "drop"
  )

write.csv(summary_stats, file.path(out_dir, "Fig6_FigS3_Stats.csv"), row.names = FALSE)

# 5. Declarative Mann-Whitney faceted boxplot helper
plot_mw_box <- function(df_in, ncol_val, y_lab) {
  st_df <- df_in %>%
    group_by(Facet) %>%
    summarise(
      ymax = max(Value), span = max(Value) - min(Value),
      s_bps = p_to_star(wilcox.test(Value[Group == "BPS"], Value[Group == "Control"], exact = TRUE)$p.value),
      s_cho = p_to_star(wilcox.test(Value[Group == "CHO"], Value[Group == "Control"], exact = TRUE)$p.value),
      s_bc  = p_to_star(wilcox.test(Value[Group == "BPS"], Value[Group == "CHO"], exact = TRUE)$p.value),
      .groups = "drop"
    ) %>%
    mutate(span = ifelse(span == 0, abs(ymax) * 0.2 + 0.1, span))

  segs <- bind_rows(
    st_df %>% transmute(Facet, x = 1, xend = 2, ord = 1L, label = s_bps, ymax, span),
    st_df %>% transmute(Facet, x = 2, xend = 3, ord = 2L, label = s_bc,  ymax, span),
    st_df %>% transmute(Facet, x = 1, xend = 3, ord = 3L, label = s_cho, ymax, span)
  ) %>%
    filter(label != "ns") %>%
    arrange(Facet, ord) %>%
    group_by(Facet) %>%
    mutate(y = ymax + span * (0.14 + 0.20 * (row_number() - 1)), y_tick = y - span * 0.045) %>%
    ungroup()

  y_top_df <- bind_rows(
    st_df %>% transmute(Facet, y_top = ymax + span * 0.16),
    segs %>% transmute(Facet, y_top = y + span * 0.12)
  ) %>%
    group_by(Facet) %>%
    summarise(y_top = max(y_top), .groups = "drop") %>%
    mutate(Group = factor("Control", levels = grp_levels))

  ggplot(df_in, aes(x = Group, y = Value, fill = Group, color = Group)) +
    geom_blank(data = y_top_df, aes(x = Group, y = y_top), inherit.aes = FALSE) +
    geom_boxplot(width = 0.50, alpha = 0.40, outlier.shape = NA, linewidth = 0.42) +
    geom_jitter(width = 0.13, size = 1.35, alpha = 0.92, shape = 16) +
    geom_segment(data = segs, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.36, color = "#111111") +
    geom_segment(data = segs, aes(x = x, xend = x, y = y, yend = y_tick), inherit.aes = FALSE, linewidth = 0.36, color = "#111111") +
    geom_segment(data = segs, aes(x = xend, xend = xend, y = y, yend = y_tick), inherit.aes = FALSE, linewidth = 0.36, color = "#111111") +
    geom_text(data = segs, aes(x = (x + xend) / 2, y = y, label = label), inherit.aes = FALSE, vjust = -0.10, size = 3.2, fontface = "bold", color = "#111111") +
    facet_wrap(~ Facet, scales = "free_y", ncol = ncol_val) +
    scale_fill_manual(values = grp_colors) +
    scale_color_manual(values = grp_colors) +
    labs(x = NULL, y = y_lab) +
    base_theme() +
    theme(legend.position = "none", axis.text.x = element_text(angle = 20, hjust = 1))
}

# 6. Build & export Figure 6 (A-E)
p6A <- plot_mw_box(
  pool_all %>% filter(Metric %in% c("Total FA (10^3 nmol/g)", "SFA (10^3 nmol/g)", "MUFA (10^3 nmol/g)", "PUFA (10^3 nmol/g)")) %>%
    mutate(Facet = factor(str_remove(Metric, " \\(10\\^3 nmol/g\\)"), levels = c("Total FA", "SFA", "MUFA", "PUFA"))),
  ncol_val = 4, y_lab = "Concentration (10^3 nmol/g)"
)

top10 <- head(pufa_contrib$ClassII, 10)
p6B_df <- pufa_contrib %>%
  filter(ClassII %in% top10) %>%
  select(ClassII, BPS = Contrib_BPS_pct, CHO = Contrib_CHO_pct) %>%
  pivot_longer(c("BPS", "CHO"), names_to = "Comp", values_to = "Contrib") %>%
  mutate(ClassII = factor(ClassII, levels = rev(top10)),
         Comp = factor(ifelse(Comp == "BPS", "BPS vs. Control", "CHO vs. Control"), levels = c("BPS vs. Control", "CHO vs. Control")))

p6B <- ggplot(p6B_df, aes(x = Contrib, y = ClassII, fill = Comp)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#555555", linewidth = 0.35) +
  geom_col(position = position_dodge(-0.76), width = 0.68, alpha = 0.92) +
  scale_fill_manual(values = c("BPS vs. Control" = "#56A3D9", "CHO vs. Control" = "#EE7B5A"), name = NULL) +
  scale_x_continuous(labels = function(x) paste0(x, "%"), expand = expansion(mult = c(0.14, 0.16))) +
  labs(x = "Contribution to net PUFA change (%)", y = NULL) +
  base_theme() +
  theme(legend.position = "inside", legend.position.inside = c(0.72, 0.20))

p6C <- plot_mw_box(
  gp_long %>% filter(Metric == "Total PE-P (10^3 nmol/g)") %>% mutate(Facet = factor("Total PE-P")),
  ncol_val = 1, y_lab = "10^3 nmol/g"
)
p6D <- plot_mw_box(
  pool_pep %>% filter(Metric %in% c("Peroxidation Index", "Unsaturation Index")) %>%
    mutate(Facet = factor(Metric, levels = c("Peroxidation Index", "Unsaturation Index"))),
  ncol_val = 2, y_lab = "PE-P sn-2 Index"
)
p6E <- plot_mw_box(
  gp_long %>% filter(Metric %in% c("Total PI (10^3 nmol/g)", "Total PS (10^3 nmol/g)", "Total PA (10^3 nmol/g)", "PA / GP (%)", "(PI+PS+PA) / GP (%)")) %>%
    mutate(Facet = factor(str_remove(Metric, " \\(10\\^3 nmol/g\\)"),
                          levels = c("Total PI", "Total PS", "Total PA", "PA / GP (%)", "(PI+PS+PA) / GP (%)"))),
  ncol_val = 5, y_lab = "Abundance / % of GP"
)

fig6 <- p6A / (p6B + p6C + p6D + plot_layout(widths = c(1.5, 0.7, 1.3))) / p6E +
  plot_layout(heights = c(0.95, 1.25, 0.95)) +
  plot_annotation(tag_levels = "A")

ggsave(file.path(out_dir, "Fig6_Acyl_PEP_Anionic.pdf"), fig6, width = 9.8, height = 8.4, device = "pdf", useDingbats = FALSE)

# 7. Build & export Figure S3 (A-B)
pS3A <- plot_mw_box(
  ind_pufa_long %>% mutate(Facet = factor(str_remove(Metric, " \\(10\\^3 nmol/g\\)"), levels = c("C20:3", "C22:4", "C22:5", "C18:3"))),
  ncol_val = 4, y_lab = "Concentration (10^3 nmol/g)"
)

pS3B <- plot_mw_box(
  gp_long %>% filter(Metric %in% c("LPE (10^3 nmol/g)", "LPE / Total PE (%)", "LysoPL (10^3 nmol/g)", "Total GP (10^3 nmol/g)", "LysoPL / Total GP (%)")) %>%
    mutate(Facet = factor(Metric, levels = c("LPE (10^3 nmol/g)", "LPE / Total PE (%)", "LysoPL (10^3 nmol/g)", "Total GP (10^3 nmol/g)", "LysoPL / Total GP (%)"))),
  ncol_val = 5, y_lab = "Abundance / Ratio (%)"
)

figS3 <- pS3A / pS3B + plot_layout(heights = c(1, 1)) + plot_annotation(tag_levels = "A")
ggsave(file.path(out_dir, "FigS3_IndividualPUFA_LysoPL.pdf"), figS3, width = 9.8, height = 5.4, device = "pdf", useDingbats = FALSE)
