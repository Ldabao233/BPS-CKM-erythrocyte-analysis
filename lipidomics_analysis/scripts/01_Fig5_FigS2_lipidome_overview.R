#!/usr/bin/env Rscript
# ==============================================================================
# Core Script 01: Figure 5A-G & Figure S2A-B
# Erythrocyte Membrane Lipidome Coverage, Class Composition, PLS-DA,
# Differential Lipidomics, KEGG DA Score, and Shared Lipids Heatmap
# Run from repository root: Rscript scripts/01_Fig5_FigS2_lipidome_overview.R
# ==============================================================================

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
  library(ropls)
})

set.seed(42)

base_dir <- "data"
out_dir  <- "outputs/Fig5_FigS2"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

grp_levels <- c("Control", "BPS", "CHO")
grp_colors <- c("Control" = "#9381C4", "BPS" = "#56A3D9", "CHO" = "#EE7B5A")
samples    <- c("C1","C2","C3","C4","C5","B1","B2","B3","B4","B5","H1","H2","H3","H4","H5")
qcs        <- c("QC01","QC02","QC03")
sample_grp <- factor(rep(grp_levels, each = 5), levels = grp_levels)
names(sample_grp) <- samples

base_theme <- function(base_size = 8.4) {
  theme_classic(base_size = base_size, base_family = "Helvetica") +
    theme(
      axis.title = element_text(face = "bold", size = base_size - 0.3, color = "#1A1A1A"),
      axis.text = element_text(size = base_size - 1.2, color = "#222222"),
      axis.line = element_line(linewidth = 0.42, color = "#222222"),
      axis.ticks = element_line(linewidth = 0.36, color = "#222222"),
      legend.title = element_text(face = "bold", size = base_size - 0.8),
      legend.text = element_text(size = base_size - 1.1),
      legend.background = element_blank(),
      legend.key = element_blank(),
      strip.background = element_rect(fill = "#F3F4F6", color = "#D0D5DD", linewidth = 0.35),
      strip.text = element_text(face = "bold", size = base_size - 1.0, color = "#1A1A1A", margin = margin(t = 2, b = 2)),
      plot.margin = margin(4, 5, 4, 5)
    )
}

# 1. Load quantitative lipidome matrix (1,010 species; N/A -> 0)
dl <- read_excel(file.path(base_dir, "lipid_levels.xlsx"), na = c("", "-", "NA", "N/A")) %>%
  mutate(across(all_of(c(samples, qcs)), ~ replace_na(as.numeric(.x), 0)))

mat <- as.matrix(dl[, samples])
rownames(mat) <- dl$Index

# 2. Figure S2A & S2B: Lipidome coverage (6 Class I & 44 Class II subclasses)
c1_map <- c(
  "GP" = "Glycerophospholipids", "SP" = "Sphingolipids", "FA" = "Fatty Acyls",
  "GL" = "Glycerolipids",        "ST" = "Sterol Lipids", "PR" = "Prenol Lipids"
)
c1_pal <- c(
  "Glycerophospholipids" = "#5DAE9B", "Sphingolipids" = "#4A7BB7", "Fatty Acyls" = "#E15759",
  "Glycerolipids" = "#9C6B9E", "Sterol Lipids" = "#F29E4C", "Prenol Lipids" = "#8C6D51"
)

cov_c1 <- dl %>%
  count(`Class I`, name = "Species_N") %>%
  mutate(Class_Full = factor(unname(c1_map[`Class I`]), levels = names(c1_pal)),
         Pct = Species_N / nrow(dl) * 100) %>%
  arrange(desc(Species_N))

cov_c2 <- dl %>%
  count(`Class I`, `Class II`, name = "Species_N") %>%
  mutate(Class_Full = factor(unname(c1_map[`Class I`]), levels = names(c1_pal))) %>%
  arrange(Class_Full, desc(Species_N)) %>%
  mutate(ClassII = factor(`Class II`, levels = rev(`Class II`)))

write.csv(cov_c1, file.path(out_dir, "FigS2A_Coverage_ClassI.csv"), row.names = FALSE)
write.csv(cov_c2, file.path(out_dir, "FigS2B_Coverage_ClassII_44.csv"), row.names = FALSE)

pS2A <- ggplot(cov_c1, aes(x = 2, y = Species_N, fill = Class_Full)) +
  geom_col(width = 0.75, color = "white", linewidth = 0.5) +
  coord_polar(theta = "y") +
  xlim(0.8, 2.55) +
  scale_fill_manual(values = c1_pal, name = "Class I (1,010 species)",
                    labels = sprintf("%s (%d, %.1f%%)", cov_c1$Class_Full, cov_c1$Species_N, cov_c1$Pct)) +
  annotate("text", x = 0.8, y = 0, label = "1,010\nLipid Species\n(6 Classes / 44 Sub.)", fontface = "bold", size = 3.0) +
  theme_void(base_size = 8.4) +
  theme(legend.position = "right")

pS2B <- ggplot(cov_c2, aes(x = Species_N, y = ClassII, fill = Class_Full)) +
  geom_col(width = 0.72, alpha = 0.90) +
  geom_text(aes(label = Species_N), hjust = -0.2, size = 2.0) +
  scale_fill_manual(values = c1_pal, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.14))) +
  labs(x = "Number of lipid species", y = NULL) +
  base_theme(7.8) +
  theme(axis.text.y = element_text(size = 5.8))

ggsave(file.path(out_dir, "FigS2_lipidome_coverage.pdf"), pS2A + pS2B + plot_layout(widths = c(1.05, 1.15)) + plot_annotation(tag_levels = "A"),
       width = 10.2, height = 6.8, device = "pdf", useDingbats = FALSE)

# 3. Figure 5A: Class I molar abundance composition (mol%)
cls1_molpct <- as_tibble(mat) %>%
  mutate(ClassI = dl$`Class I`) %>%
  group_by(ClassI) %>%
  summarise(across(all_of(samples), sum), .groups = "drop") %>%
  mutate(across(all_of(samples), ~ .x / colSums(mat)[cur_column()] * 100)) %>%
  pivot_longer(all_of(samples), names_to = "Sample", values_to = "MolPct") %>%
  mutate(Group = sample_grp[Sample]) %>%
  group_by(ClassI, Group) %>%
  summarise(Mean_MolPct = mean(MolPct), SD_MolPct = sd(MolPct), .groups = "drop") %>%
  mutate(Class_Full = factor(unname(c1_map[ClassI]), levels = rev(names(c1_pal))))

write.csv(cls1_molpct, file.path(out_dir, "Fig5A_ClassI_Molar_Composition.csv"), row.names = FALSE)

p5A <- ggplot(cls1_molpct %>% filter(ClassI %in% c("SP", "GP", "ST", "FA")),
              aes(x = Mean_MolPct, y = Group, fill = Class_Full)) +
  geom_col(width = 0.62, color = "white", linewidth = 0.35) +
  geom_text(aes(label = ifelse(Mean_MolPct >= 5, sprintf("%.1f%%", Mean_MolPct), "")),
            position = position_stack(vjust = 0.5), size = 2.6, color = "white", fontface = "bold") +
  scale_fill_manual(values = c1_pal, name = NULL) +
  scale_x_continuous(expand = c(0, 0), limits = c(0, 100.5), labels = function(x) paste0(x, "%")) +
  labs(x = "Molar Abundance (%)", y = NULL) +
  base_theme() +
  theme(legend.position = "top")

ggsave(file.path(out_dir, "Fig5A_class_composition.pdf"), p5A, width = 5.4, height = 2.6, device = "pdf", useDingbats = FALSE)

# 4. Figure 5B: 3-Group PLS-DA via ropls (log2[x + 1e-6] + UV scaling, 200 perms)
X_log <- t(log2(mat + 1e-6))
X_log <- X_log[, apply(X_log, 2, sd) > 1e-12]
pls3  <- opls(X_log, sample_grp, predI = 2, orthoI = 0, permI = 200, fig.pdfC = "none", info.txtC = "none")

pls_scores <- as.data.frame(pls3@scoreMN) %>%
  rownames_to_column("Sample") %>%
  mutate(Group = sample_grp[Sample])

write.csv(pls_scores, file.path(out_dir, "Fig5B_PLSDA_Scores.csv"), row.names = FALSE)
write.csv(pls3@summaryDF, file.path(out_dir, "Fig5B_PLSDA_Summary.csv"), row.names = FALSE)

p5B <- ggplot(pls_scores, aes(x = p1, y = p2, color = Group, fill = Group)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#B0B0B0", linewidth = 0.35) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#B0B0B0", linewidth = 0.35) +
  stat_ellipse(geom = "polygon", alpha = 0.16, level = 0.95, linewidth = 0.5) +
  geom_point(size = 2.3) +
  scale_color_manual(values = grp_colors, name = NULL) +
  scale_fill_manual(values = grp_colors, name = NULL) +
  labs(x = sprintf("Component 1 (%.1f%%)", pls3@modelDF$R2X[1] * 100),
       y = sprintf("Component 2 (%.1f%%)", pls3@modelDF$R2X[2] * 100)) +
  base_theme() +
  theme(legend.position = "top")

ggsave(file.path(out_dir, "Fig5B_plsda.pdf"), p5B, width = 4.6, height = 3.2, device = "pdf", useDingbats = FALSE)

# 5. Figure 5C-E: Class-resolved strip-volcano plots & differential counts
read_diff <- function(path, comp_name) {
  read_excel(path, na = c("", "-", "NA", "N/A")) %>%
    transmute(
      Comparison = comp_name, Index, Compounds, `Class I`, `Class II`,
      VIP = as.numeric(VIP), P_value = as.numeric(`P-value`),
      FDR = as.numeric(FDR), Fold_Change = as.numeric(Fold_Change),
      Log2FC = as.numeric(Log2FC), Type
    )
}

bw_info <- read_diff(file.path(base_dir, "BPS_vs_Control_diff.xlsx"), "BPS vs. Control")
cw_info <- read_diff(file.path(base_dir, "CHO_vs_Control_diff.xlsx"), "CHO vs. Control")
bw_filt <- bw_info %>% filter(Type %in% c("up", "down"))
cw_filt <- cw_info %>% filter(Type %in% c("up", "down"))

map_disp <- function(cls2) {
  case_when(
    cls2 %in% c("LPA", "LPG", "LPI", "LPS") ~ "oLPL",
    cls2 %in% c("Cer-NS", "Cer-NDS", "Cer-AS", "Cer-NP", "Cer-AP") ~ "Cer",
    cls2 %in% c("HexCer-NS", "HexCer-AP", "Hex2Cer", "SHexCer") ~ "HexCer",
    cls2 == "Eicosanoid" ~ "Eic",
    cls2 %in% c("PA","PC","PE","PE-O","PE-P","PI","PS","PG","PC-O","LNAPE",
                "LPC","LPE","LPC-O","LPE-P","SM","CerP","FFA","CAR") ~ cls2,
    TRUE ~ "Others"
  )
}

disp_levels  <- c("PA","PC","PE","PE-O","PE-P","PI","PS","PG","PC-O","LNAPE",
                  "LPC","LPE","LPC-O","LPE-P","oLPL","SM","Cer","HexCer","CerP","FFA","CAR","Eic","Others")
super_levels <- c("Glycerophospholipids", "Lysophospholipids", "Sphingolipids", "Fatty Acyls & Others")
map_super <- function(d) {
  case_when(
    d %in% c("PA","PC","PE","PE-O","PE-P","PI","PS","PG","PC-O","LNAPE") ~ "Glycerophospholipids",
    d %in% c("LPC","LPE","LPC-O","LPE-P","oLPL") ~ "Lysophospholipids",
    d %in% c("SM","Cer","HexCer","CerP") ~ "Sphingolipids",
    TRUE ~ "Fatty Acyls & Others"
  )
}

pill_colors <- c(
  "PA"="#1F78B4","PC"="#7FB3D5","PE"="#E67E22","PE-O"="#F0B27A","PE-P"="#F5CBA7",
  "PI"="#F1C40F","PS"="#27AE60","PG"="#82E0AA","PC-O"="#5DADE2","LNAPE"="#A569BD",
  "LPC"="#C0392B","LPE"="#E74C3C","LPC-O"="#EC7063","LPE-P"="#F1948A","oLPL"="#AF7AC5",
  "SM"="#784212","Cer"="#BA4A00","HexCer"="#7F8C8D","CerP"="#D98880",
  "FFA"="#45B39D","CAR"="#16A085","Eic"="#34495E","Others"="#BFC9CA"
)
pill_txt <- ifelse(pill_colors %in% c("#7FB3D5","#F0B27A","#F5CBA7","#F1C40F","#82E0AA","#F1948A","#BFC9CA","#5DADE2"), "#1A1A1A", "white")
names(pill_txt) <- names(pill_colors)

cls_mw <- dl %>%
  mutate(DispClass = map_disp(`Class II`)) %>%
  group_by(DispClass) %>%
  summarise(across(all_of(samples), sum), .groups = "drop") %>%
  rowwise() %>%
  mutate(
    MW_BPS = wilcox.test(c_across(B1:B5), c_across(C1:C5), exact = FALSE)$p.value,
    MW_CHO = wilcox.test(c_across(H1:H5), c_across(C1:C5), exact = FALSE)$p.value
  ) %>%
  ungroup() %>%
  select(DispClass, MW_BPS, MW_CHO)

write.csv(cls_mw, file.path(out_dir, "Fig5CD_Subclass_MannWhitney.csv"), row.names = FALSE)

make_strip_volcano <- function(info_df, filt_df, mw_col) {
  df <- info_df %>%
    mutate(
      DispClass = factor(map_disp(`Class II`), levels = disp_levels),
      SuperClass = factor(map_super(as.character(DispClass)), levels = super_levels),
      IsSig = Index %in% filt_df$Index,
      Log2FC_plot = pmax(pmin(Log2FC, 4.0), -4.0),
      Cat = factor(case_when(
        Log2FC_plot >= 0 & IsSig  ~ "log2FC > 0 & VIP > 1, P < 0.05",
        Log2FC_plot >= 0 & !IsSig ~ "log2FC > 0 & NS",
        Log2FC_plot < 0 & IsSig   ~ "log2FC < 0 & VIP > 1, P < 0.05",
        TRUE                      ~ "log2FC < 0 & NS"
      ), levels = c("log2FC < 0 & VIP > 1, P < 0.05", "log2FC < 0 & NS",
                    "log2FC > 0 & VIP > 1, P < 0.05", "log2FC > 0 & NS"))
    )

  bar_df <- df %>%
    group_by(SuperClass, DispClass) %>%
    summarise(ymin = min(Log2FC_plot, -0.42), ymax = max(Log2FC_plot, 0.42), .groups = "drop") %>%
    left_join(cls_mw %>% select(DispClass, P_cls = all_of(mw_col)), by = "DispClass") %>%
    mutate(DispClass = factor(DispClass, levels = disp_levels),
           Star = ifelse(P_cls < 0.01, "**", ifelse(P_cls < 0.05, "*", "")),
           StarY = ymax + 0.30)

  strip_cols <- c("log2FC < 0 & VIP > 1, P < 0.05" = "#5B5EA6", "log2FC < 0 & NS" = "#C7C9E2",
                  "log2FC > 0 & VIP > 1, P < 0.05" = "#E05A3A", "log2FC > 0 & NS" = "#F5C0B0")

  ggplot(df, aes(x = DispClass, y = Log2FC_plot)) +
    geom_linerange(data = bar_df, aes(x = DispClass, ymin = ymin, ymax = ymax), inherit.aes = FALSE, color = "#E6E8EC", linewidth = 3.6) +
    geom_hline(yintercept = 0, color = "#888888", linewidth = 0.3) +
    geom_point(data = filter(df, !IsSig), aes(color = Cat), position = position_jitter(width = 0.21, height = 0, seed = 42), size = 1.0, alpha = 0.55) +
    geom_point(data = filter(df, IsSig), aes(color = Cat), position = position_jitter(width = 0.21, height = 0, seed = 42), size = 1.45, alpha = 0.92) +
    geom_tile(data = bar_df, aes(x = DispClass, y = 0, fill = DispClass), inherit.aes = FALSE, width = 0.94, height = 0.66, color = "white", linewidth = 0.25, show.legend = FALSE) +
    geom_text(data = bar_df, aes(x = DispClass, y = 0, label = DispClass), color = pill_txt[as.character(bar_df$DispClass)], size = 2.0, fontface = "bold") +
    geom_text(data = bar_df, aes(x = DispClass, y = StarY, label = Star), size = 3.0, fontface = "bold", color = "#111111") +
    facet_grid(. ~ SuperClass, scales = "free_x", space = "free_x") +
    scale_color_manual(values = strip_cols, drop = FALSE, name = NULL) +
    scale_fill_manual(values = pill_colors, guide = "none") +
    scale_y_continuous(limits = c(-4.3, 4.6), breaks = seq(-4, 4, by = 2)) +
    labs(x = NULL, y = "Log2FC") +
    base_theme(8.0) +
    theme(legend.position = "bottom", axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.spacing.x = unit(0.20, "lines"))
}

ggsave(file.path(out_dir, "Fig5C_BPS_strip_volcano.pdf"), make_strip_volcano(bw_info, bw_filt, "MW_BPS"), width = 10.2, height = 3.0, device = "pdf", useDingbats = FALSE)
ggsave(file.path(out_dir, "Fig5D_CHO_strip_volcano.pdf"), make_strip_volcano(cw_info, cw_filt, "MW_CHO"), width = 10.2, height = 3.0, device = "pdf", useDingbats = FALSE)

# Figure 5E: Subclass differential species counts
top_classes <- c("PE-O", "PE", "PG", "PC", "PI", "PE-P", "PS", "SM",
                 "CAR", "LPC-O", "LPE-P", "LNAPE", "LPC", "LPE", "Eicosanoid")

sub_counts <- bind_rows(bw_filt, cw_filt) %>%
  filter(`Class II` %in% top_classes) %>%
  count(Comparison, `Class II`, Type) %>%
  mutate(
    Count = ifelse(Type == "down", -n, n),
    Type = factor(ifelse(Type == "up", "Up", "Down"), levels = c("Up", "Down")),
    Comparison = factor(Comparison, levels = c("BPS vs. Control", "CHO vs. Control")),
    ClassII = factor(`Class II`, levels = rev(top_classes))
  )

write.csv(sub_counts, file.path(out_dir, "Fig5E_Differential_Counts_By_Subclass.csv"), row.names = FALSE)

p5E <- ggplot(sub_counts, aes(x = Count, y = ClassII, fill = Type)) +
  geom_vline(xintercept = 0, color = "#333333", linewidth = 0.35) +
  geom_col(width = 0.68, alpha = 0.92) +
  geom_text(aes(label = abs(Count), hjust = ifelse(Count > 0, -0.20, 1.20)), size = 2.1, fontface = "bold") +
  facet_grid(. ~ Comparison, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c("Up" = "#D95F43", "Down" = "#4A89C7"), name = NULL) +
  scale_x_continuous(labels = abs, expand = expansion(mult = c(0.14, 0.16))) +
  labs(x = "Number of differential lipids", y = NULL) +
  base_theme(8.0) +
  theme(legend.position = "top")

ggsave(file.path(out_dir, "Fig5E_diff_counts.pdf"), p5E, width = 4.6, height = 4.2, device = "pdf", useDingbats = FALSE)

# 6. Figure 5F: KEGG pathway enrichment DA score
curated_kegg <- c(
  "Ether lipid metabolism", "Retrograde endocannabinoid signaling",
  "Glycosylphosphatidylinositol (GPI)-anchor biosynthesis", "Autophagy - animal",
  "Glycerophospholipid metabolism", "Arachidonic acid metabolism",
  "alpha-Linolenic acid metabolism", "Linoleic acid metabolism",
  "Ferroptosis", "Lipid and atherosclerosis",
  "Biosynthesis of unsaturated fatty acids", "Bile secretion", "Cholesterol metabolism"
)

read_kegg <- function(path, comp_name) {
  read_excel(path, na = c("", "-", "NA", "N/A")) %>%
    filter(Kegg_pathway %in% curated_kegg) %>%
    transmute(
      Pathway = str_replace(Kegg_pathway, "Glycosylphosphatidylinositol \\(GPI\\)-anchor biosynthesis", "GPI-anchor biosynthesis"),
      Group = comp_name, Pval = as.numeric(`P-value`),
      DA = as.numeric(DA_score), Count = as.numeric(Up_num) + as.numeric(Down_num)
    )
}

kegg_df <- bind_rows(
  read_kegg(file.path(base_dir, "BPS_vs_Control_KEGG_DA.xlsx"), "BPS vs. Control"),
  read_kegg(file.path(base_dir, "CHO_vs_Control_KEGG_DA.xlsx"), "CHO vs. Control")
) %>%
  mutate(Sig = ifelse(Pval < 0.05, "P < 0.05", "P >= 0.05"),
         Group = factor(Group, levels = c("BPS vs. Control", "CHO vs. Control")))

pw_order <- kegg_df %>% group_by(Pathway) %>% summarise(minP = min(Pval), .groups = "drop") %>% arrange(desc(minP)) %>% pull(Pathway)
kegg_df$Pathway <- factor(kegg_df$Pathway, levels = pw_order)
write.csv(kegg_df, file.path(out_dir, "Fig5F_KEGG_DA_Scores.csv"), row.names = FALSE)

p5F <- ggplot(kegg_df, aes(x = DA, y = Pathway)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#666666", linewidth = 0.35) +
  geom_line(aes(group = Pathway), color = "#D0D0D0", linewidth = 0.45) +
  geom_point(aes(fill = Group, size = Count, alpha = Sig), shape = 21, color = "#222222", stroke = 0.45) +
  scale_fill_manual(values = c("BPS vs. Control" = "#56A3D9", "CHO vs. Control" = "#EE7B5A"), name = NULL) +
  scale_alpha_manual(values = c("P < 0.05" = 0.95, "P >= 0.05" = 0.25), name = NULL) +
  scale_size_continuous(range = c(1.6, 4.0), breaks = c(1, 10, 35, 90), name = "Count") +
  scale_x_continuous(limits = c(-0.42, 0.42)) +
  labs(x = "Differential abundance score", y = NULL) +
  base_theme(8.0)

ggsave(file.path(out_dir, "Fig5F_kegg_da.pdf"), p5F, width = 5.4, height = 4.2, device = "pdf", useDingbats = FALSE)

# 7. Figure 5G: Shared differential lipids (n = 20) Z-score heatmap
shared_df <- inner_join(
  bw_filt %>% select(Index, Compounds, `Class II`, Log2FC_BPS = Log2FC, Type_BPS = Type),
  cw_filt %>% select(Index, Log2FC_CHO = Log2FC, Type_CHO = Type),
  by = "Index"
) %>%
  mutate(Concordance = case_when(
    Type_BPS == "up" & Type_CHO == "up" ~ "Co-upregulated",
    Type_BPS == "down" & Type_CHO == "down" ~ "Co-downregulated",
    TRUE ~ "Opposite"
  )) %>%
  arrange(Concordance, desc(abs(Log2FC_BPS)))

write.csv(shared_df, file.path(out_dir, "Fig5G_Shared_Differential_Lipids_20.csv"), row.names = FALSE)

hm_z <- pmax(pmin(t(scale(t(log2(mat[shared_df$Index, samples] + 1e-6)))), 2.5), -2.5)
hm_df <- as.data.frame(hm_z) %>%
  rownames_to_column("Index") %>%
  left_join(shared_df %>% select(Index, Compounds, Concordance), by = "Index") %>%
  pivot_longer(all_of(samples), names_to = "Sample", values_to = "Z") %>%
  mutate(Compounds = factor(Compounds, levels = rev(shared_df$Compounds)),
         Sample = factor(Sample, levels = samples),
         Group = sample_grp[as.character(Sample)])

p5G <- ggplot(hm_df, aes(x = Sample, y = Compounds, fill = Z)) +
  geom_tile(color = "white", linewidth = 0.20) +
  facet_grid(Concordance ~ Group, scales = "free", space = "free") +
  scale_fill_gradient2(low = "#3B6FB6", mid = "#F7F7F7", high = "#D73027", midpoint = 0, name = "Z-score") +
  labs(x = NULL, y = NULL) +
  base_theme(7.8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.text.y = element_blank())

ggsave(file.path(out_dir, "Fig5G_shared_heatmap.pdf"), p5G, width = 5.4, height = 4.6, device = "pdf", useDingbats = FALSE)
