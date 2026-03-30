##############################################################
# MASLD-ALD Study �?Improved Figure Regeneration
# Script 99: Publication-quality replot of all main figures
#
# Fixes:
#   Fig1  �?Venn label clipping; improved color palette
#   Fig2  �?Use actual WGCNA module colors on dots
#   Fig5  �?Tighter theme, remove outer border from stats box
#   MR    �?Multi-method forest, updated title, CI text, sig stars
#   Fig_CellDeconv_ME_Corr �?Replace underscores, fix bar overflow
#   Fig_DirectContrast_Enrichment �?Fix FDR label clipping
##############################################################


suppressMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(ggVennDiagram)
  library(ggrepel)
  library(readr)
  library(scales)
  library(forcats)
  library(grid)
})

OUT_DIR <- "MASLD_ALD/output/data"
TAB_DIR <- "MASLD_ALD/output/tables"
FIG_DIR <- "MASLD_ALD/output/figures"
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

# ─────────────────────────────────────────────────────────────
# Global publication theme
# ─────────────────────────────────────────────────────────────
theme_pub <- function(base_size = 11, ...) {
  theme_classic(base_size = base_size) %+replace%
    theme(
      text          = element_text(family = "sans"),
      plot.title    = element_text(size = base_size + 0.5, face = "bold", hjust = 0,
                                   margin = margin(b = 5)),
      plot.subtitle = element_text(size = base_size - 1, color = "#555555", hjust = 0,
                                   margin = margin(b = 4)),
      axis.title    = element_text(size = base_size + 1, color = "black"),
      axis.text     = element_text(size = base_size - 0.5, color = "black"),
      axis.ticks    = element_line(color = "black", linewidth = 0.4),
      axis.ticks.length = unit(0.18, "cm"),
      axis.line     = element_line(color = "black", linewidth = 0.5),
      legend.title       = element_text(size = base_size - 0.5, face = "bold"),
      legend.text        = element_text(size = base_size - 1),
      legend.key.size    = unit(0.40, "cm"),
      legend.background  = element_blank(),
      strip.background   = element_rect(fill = "#F2F2F2", color = "#BBBBBB",
                                        linewidth = 0.4),
      strip.text         = element_text(size = base_size - 0.5, face = "bold"),
      panel.grid.major   = element_blank(),
      panel.grid.minor   = element_blank(),
      plot.background    = element_rect(fill = "white", color = NA),
      plot.margin        = margin(8, 10, 8, 8),
      ...
    )
}

# ── Semantic color palette (journal standard) ─────────────────
PAL_SHARED_FIBROSIS <- "#A75A25"   # Deep Terracotta: Shared/Fibrosis/Brown module
PAL_MASLD           <- "#2166AC"   # Classic Blue: MASLD/Metabolic
PAL_ALD             <- "#B2182B"   # Brick Red: ALD/AH-dominant/Immune
PAL_CTRL            <- "#999999"   # Neutral Gray: Control/Healthy
# keep legacy aliases for backward compat within script
PAL_BLUE <- PAL_MASLD
PAL_RED  <- PAL_ALD
PAL_GREY <- PAL_CTRL
# Continuous: diverging (heatmaps, Z-scores, logFC)
SCALE_DIV_LO  <- "#2166AC"
SCALE_DIV_MID <- "#F7F7F7"
SCALE_DIV_HI  <- "#B2182B"
# Continuous: fibrosis sequential (fibrosis stages, brown module scores)
SCALE_FIB_LO  <- "#F5EAD8"
SCALE_FIB_MID <- "#D4B896"
SCALE_FIB_HI  <- "#8C510A"

# ─────────────────────────────────────────────────────────────
# FIG 1: DEG Venn + Bar  (fix label clipping)
# ─────────────────────────────────────────────────────────────
cat("�?Fig 1  �?DEG Venn + Bar\n")

deg_res <- readRDS(file.path(OUT_DIR, "DEG_results.rds"))

venn_data <- list(
  "MASLD\n(GSE135251)"         = deg_res$masld$sig_genes,
  "AH-dominant\nALD (GSE28619)" = deg_res$ald$sig_genes
)

p1a <- ggVennDiagram(
  venn_data,
  label_alpha = 0,
  edge_lty    = "solid",
  edge_size   = 0.7
) +
  scale_fill_gradient(low = "#F0EAE0", high = PAL_SHARED_FIBROSIS, guide = "none") +
  scale_color_manual(values = c(PAL_MASLD, PAL_ALD), guide = "none") +
  # Expand both axes so category labels don't get clipped
  scale_x_continuous(expand = expansion(mult = c(0.28, 0.12))) +
  scale_y_continuous(expand = expansion(mult = c(0.18, 0.18))) +
  labs(title = "A  Shared and disease-specific DEGs") +
  theme_void() +
  theme(
    plot.title  = element_text(face = "bold", size = 11, hjust = 0,
                               margin = margin(b = 4)),
    plot.margin = margin(5, 5, 5, 15)
  )

dir_df <- data.frame(
  direction = c("Concordant Up", "Concordant Down", "Discordant"),
  n = c(
    sum(deg_res$shared_fc$direction == "Both_Up",   na.rm = TRUE),
    sum(deg_res$shared_fc$direction == "Both_Down",  na.rm = TRUE),
    sum(deg_res$shared_fc$direction == "Discordant", na.rm = TRUE)
  )
)
dir_df$pct   <- 100 * dir_df$n / sum(dir_df$n)
dir_df$label <- paste0(format(dir_df$n, big.mark = ","),
                       "\n(", sprintf("%.1f%%", dir_df$pct), ")")
dir_df$direction <- factor(dir_df$direction,
                            levels = c("Concordant Up", "Discordant", "Concordant Down"))

shared_total  <- sum(dir_df$n)
concordant_n  <- sum(dir_df$n[dir_df$direction != "Discordant"])
concordant_pct <- 100 * concordant_n / shared_total

p1b <- ggplot(dir_df, aes(x = "Shared DEGs", y = n, fill = direction)) +
  geom_col(width = 0.55, color = "white", linewidth = 0.4) +
  geom_text(aes(label = label),
            position = position_stack(vjust = 0.5),
            size = 3.1, lineheight = 0.9, color = "white", fontface = "bold") +
  scale_fill_manual(
    values = c("Concordant Up"   = PAL_ALD,
               "Concordant Down" = PAL_MASLD,
               "Discordant"      = PAL_CTRL),
    guide  = guide_legend(reverse = TRUE)
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.04))) +
  labs(
    title    = "B  Directionality within shared DEGs",
    subtitle = paste0("Shared = ", format(shared_total, big.mark = ","),
                      "; concordant = ", format(concordant_n, big.mark = ","),
                      " (", sprintf("%.1f%%", concordant_pct), ")"),
    x = NULL, y = "Number of genes", fill = NULL
  ) +
  theme_pub(base_size = 10) +
  theme(
    legend.position = "bottom",
    axis.text.x     = element_blank(),
    axis.ticks.x    = element_blank(),
    axis.line.x     = element_blank()
  )

fig1 <- p1a + p1b + patchwork::plot_layout(widths = c(1.2, 1))
ggsave(file.path(FIG_DIR, "Fig1_DEG_Venn_Bar.pdf"), fig1,
       width = 10.5, height = 5.5)
cat("  �?Fig1_DEG_Venn_Bar.pdf\n")

# ─────────────────────────────────────────────────────────────
# FIG 2: Module Preservation �?use actual WGCNA module colors
# ─────────────────────────────────────────────────────────────
cat("�?Fig 2  �?Module Preservation\n")

pres_df <- read.csv(file.path(OUT_DIR, "module_preservation_summary.csv"))

# WGCNA standard color palette
wgcna_pal <- c(
  brown        = "#8B4513", red          = "#CC2200", turquoise    = "#00B4C8",
  blue         = "#0055CC", green        = "#007700", yellow       = "#FFD700",
  black        = "#333333", pink         = "#FF69B4", magenta      = "#CC00CC",
  purple       = "#7B2D8B", greenyellow  = "#9ACD32", tan          = "#C8A070",
  salmon       = "#E8705A", cyan         = "#00AAAA", midnightblue = "#1C1C7A",
  lightcyan    = "#80DDDD", grey60       = "#999999", orange       = "#FF8C00",
  darkorange   = "#CC5500", darkred      = "#880000", darkgreen    = "#004400",
  lightgreen   = "#90EE90", darkturquoise= "#008B8B", white        = "#DDDDDD"
)

pres_plot_df <- pres_df %>%
  arrange(Zsummary) %>%
  mutate(
    module       = factor(module, levels = module),
    dot_color    = wgcna_pal[as.character(module)],
    dot_color    = ifelse(is.na(dot_color), "#888888", dot_color),
    is_brown     = module == "brown"
  )

x_max <- max(12, max(pres_plot_df$Zsummary, na.rm = TRUE) + 1.8)

p2 <- ggplot(pres_plot_df, aes(x = Zsummary, y = module)) +
  # Lollipop stems
  geom_segment(aes(x = 0, xend = Zsummary, y = module, yend = module),
               linewidth = 0.55, color = "grey75") +
  # Colored dots �?use actual module colors
  geom_point(aes(fill = I(dot_color)),
             shape = 21, size = 4.4, color = "white", stroke = 0.5) +
  # Threshold lines
  geom_vline(xintercept = 2,  linetype = "dashed",
             color = "#CC9900", linewidth = 0.65) +
  geom_vline(xintercept = 10, linetype = "dashed",
             color = "#009933", linewidth = 0.65) +
  # Brown annotation label
  geom_text(
    data    = filter(pres_plot_df, is_brown),
    aes(label = paste0("brown  Z\u2009=\u2009", sprintf("%.2f", Zsummary))),
    nudge_x = 0.5, size = 3.2, fontface = "bold",
    color = "#6B3E2E", hjust = 0
  ) +
  # Threshold text
  annotate("text", x = 2.05,  y = 0.62, label = "Z\u2009=\u20092",
           angle = 90, hjust = 0, size = 2.7, color = "#CC9900") +
  annotate("text", x = 10.05, y = 0.62, label = "Z\u2009=\u200910",
           angle = 90, hjust = 0, size = 2.7, color = "#009933") +
  scale_x_continuous(limits  = c(0, x_max),
                     expand  = expansion(mult = c(0, 0.04))) +
  labs(
    title = "MASLD module preservation in AH-dominant ALD",
    x     = "Z-summary preservation score",
    y     = "MASLD module"
  ) +
  theme_pub(base_size = 11) +
  theme(legend.position = "none",
        panel.grid.major.x = element_line(color = "#F0F0F0", linewidth = 0.3))

ggsave(file.path(FIG_DIR, "Fig2_Module_Preservation.pdf"), p2,
       width = 7.5, height = 4.5)
cat("  �?Fig2_Module_Preservation.pdf\n")

# ─────────────────────────────────────────────────────────────
# FIG 5: logFC Scatter �?minor theme polish
# ─────────────────────────────────────────────────────────────
cat("�?Fig 5  �?logFC Scatter\n")

fc_shared <- deg_res$shared_fc %>% filter(!is.na(logFC_ALD))

label_up   <- fc_shared %>%
  filter(direction == "Both_Up") %>%
  mutate(score = abs(logFC_MASLD) + abs(logFC_ALD)) %>%
  arrange(desc(score)) %>% slice_head(n = 10) %>% pull(gene)
label_down <- fc_shared %>%
  filter(direction == "Both_Down") %>%
  mutate(score = abs(logFC_MASLD) + abs(logFC_ALD)) %>%
  arrange(desc(score)) %>% slice_head(n = 10) %>% pull(gene)
label_genes <- unique(c(label_up, label_down))

shared_n      <- nrow(fc_shared)
concordant_n2 <- sum(fc_shared$direction != "Discordant", na.rm = TRUE)
discordant_n  <- sum(fc_shared$direction == "Discordant", na.rm = TRUE)
discordant_pct2 <- 100 * discordant_n / shared_n
rho <- suppressWarnings(
  cor(fc_shared$logFC_MASLD, fc_shared$logFC_ALD, method = "spearman"))
q_counts <- c(
  Q1 = sum(fc_shared$logFC_MASLD > 0 & fc_shared$logFC_ALD > 0, na.rm = TRUE),
  Q2 = sum(fc_shared$logFC_MASLD < 0 & fc_shared$logFC_ALD > 0, na.rm = TRUE),
  Q3 = sum(fc_shared$logFC_MASLD < 0 & fc_shared$logFC_ALD < 0, na.rm = TRUE),
  Q4 = sum(fc_shared$logFC_MASLD > 0 & fc_shared$logFC_ALD < 0, na.rm = TRUE)
)
x_lim <- max(3, max(abs(fc_shared$logFC_MASLD), na.rm = TRUE) * 1.06)
y_lim <- max(3, max(abs(fc_shared$logFC_ALD),   na.rm = TRUE) * 1.06)

stats_label <- paste0(
  "Shared DEGs: ", format(shared_n, big.mark = ","), "\n",
  "Concordant: ", concordant_n2, " (", sprintf("%.1f%%", 100 * concordant_n2 / shared_n), ")\n",
  "Spearman rho = ", sprintf("%.2f", rho)
)

p5 <- ggplot(fc_shared, aes(x = logFC_MASLD, y = logFC_ALD, color = direction)) +
  geom_point(size = 0.65, alpha = 0.55) +
  geom_label_repel(
    data        = filter(fc_shared, gene %in% label_genes),
    aes(label   = gene),
    size        = 2.35, max.overlaps = 24, show.legend = FALSE,
    label.padding = unit(0.10, "lines"),
    label.size    = 0.25,
    fill          = "white"
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey55", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey55", linewidth = 0.4) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", color = "grey40",
              linewidth = 0.5) +
  scale_color_manual(
    values = c(Both_Up = "#D6604D", Both_Down = "#2166AC", Discordant = "#AAAAAA"),
    labels = c(Both_Up = "Concordant up", Both_Down = "Concordant down",
               Discordant = "Discordant"),
    name   = NULL
  ) +
  annotate("text", x =  x_lim * 0.76, y =  y_lim * 0.90,
           label = paste0("Q1\nn=", q_counts["Q1"]), size = 2.9, color = "grey30") +
  annotate("text", x = -x_lim * 0.76, y =  y_lim * 0.90,
           label = paste0("Q2\nn=", q_counts["Q2"]), size = 2.9, color = "grey30") +
  annotate("text", x = -x_lim * 0.76, y = -y_lim * 0.90,
           label = paste0("Q3\nn=", q_counts["Q3"]), size = 2.9, color = "grey30") +
  annotate("text", x =  x_lim * 0.76, y = -y_lim * 0.90,
           label = paste0("Q4\nn=", q_counts["Q4"]), size = 2.9, color = "grey30") +
  annotate("label", x = -x_lim * 0.98, y = y_lim * 0.98,
           hjust = 0, vjust = 1, label = stats_label,
           size = 2.9, fill = "white", label.size = 0.3,
           label.padding = unit(0.22, "lines"), color = "#333333") +
  labs(
    title    = "logFC concordance of shared DEGs (MASLD vs AH-dominant ALD)",
    subtitle = paste0("Discordant minority: ", sprintf("%.1f%%", discordant_pct2)),
    x = "logFC in MASLD (GSE135251)",
    y = "logFC in AH-dominant ALD (GSE28619)"
  ) +
  theme_pub(base_size = 11) +
  theme(legend.position = c(0.85, 0.12),
        legend.box.background = element_rect(color = "#CCCCCC", linewidth = 0.3),
        legend.margin = margin(3, 6, 3, 6)) +
  coord_equal(xlim = c(-x_lim, x_lim), ylim = c(-y_lim, y_lim))

ggsave(file.path(FIG_DIR, "Fig5_FC_Scatter.pdf"), p5, width = 6.4, height = 6.2)
cat("  �?Fig5_FC_Scatter.pdf\n")

# ─────────────────────────────────────────────────────────────
# MR FOREST �?multi-method, updated labels, CI text, sig stars
# ─────────────────────────────────────────────────────────────
cat("�?MR    �?Bidirectional forest\n")

all_mr <- read.csv(file.path(OUT_DIR, "MR_all_results.csv"))

method_map <- c(
  "Inverse variance weighted" = "IVW",
  "MR Egger"                  = "Egger",
  "Weighted median"            = "WM",
  "Weighted mode"              = "WMode"
)
method_colors <- c(
  IVW   = "#2166AC",
  Egger = "#D6604D",
  WM    = "#1A9850",
  WMode = "#9970AB"
)
method_shapes <- c(IVW = 18, Egger = 16, WM = 16, WMode = 17)

mr_plot <- all_mr %>%
  filter(method %in% names(method_map)) %>%
  mutate(
    OR          = exp(b),
    OR_lo       = exp(b - 1.96 * se),
    OR_hi       = exp(b + 1.96 * se),
    method_s    = method_map[method],
    exposure_label = gsub("NAFLD", "MASLD", exposure_label),
    outcome_label  = gsub("NAFLD", "MASLD", outcome_label),
    comparison  = paste0(exposure_label, " \u2192 ", outcome_label),
    sig         = case_when(pval < 0.001 ~ "***",
                            pval < 0.01  ~ "**",
                            pval < 0.05  ~ "*",
                            TRUE         ~ ""),
    ci_text     = sprintf("%.2f (%.2f\u2013%.2f)%s", OR, OR_lo, OR_hi, sig),
    is_primary  = method_s == "IVW"
  ) %>%
  arrange(comparison,
          factor(method_s, levels = c("IVW", "Egger", "WM", "WMode")))

mr_plot$row_label <- paste0(
  ifelse(mr_plot$is_primary, mr_plot$comparison,
         paste0("  \u2514 ", mr_plot$method_s))
)
mr_plot$row_label <- factor(mr_plot$row_label,
                             levels = rev(unique(mr_plot$row_label)))

# Separate primary (IVW) from sensitivity for styling
x_min  <- min(mr_plot$OR_lo,  na.rm = TRUE) * 0.80
x_max0 <- max(mr_plot$OR_hi,  na.rm = TRUE) * 1.05
ci_x   <- x_max0 * 1.12   # position for CI text column

p_mr <- ggplot(mr_plot,
               aes(y = row_label, x = OR, xmin = OR_lo, xmax = OR_hi)) +
  geom_vline(xintercept = 1, linetype = "dashed",
             color = "#888888", linewidth = 0.5) +
  geom_errorbarh(
    aes(color = method_s, linewidth = is_primary),
    height = 0.20
  ) +
  geom_point(
    aes(color = method_s,
        size  = is_primary,
        shape = method_s)
  ) +
  geom_text(
    aes(x = ci_x, label = ci_text,
        fontface = ifelse(is_primary, "bold", "plain"),
        size     = is_primary),
    hjust = 0, show.legend = FALSE
  ) +
  scale_color_manual(values = method_colors, name = "Method") +
  scale_size_manual(values  = c("TRUE" = 3.8, "FALSE" = 2.2), guide = "none") +
  scale_linewidth_manual(values = c("TRUE" = 0.9, "FALSE" = 0.55), guide = "none") +
  scale_shape_manual(values = method_shapes, guide = "none") +
  scale_x_log10(
    limits = c(x_min, ci_x * 6.5),
    breaks = c(0.3, 0.5, 1, 2, 3, 5, 10),
    labels = c("0.3", "0.5", "1", "2", "3", "5", "10"),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    title = "Mendelian Randomization: MASLD \u2194 ALD",
    x     = "Odds ratio (95% CI, log scale)",
    y     = NULL
  ) +
  theme_pub(base_size = 10.5) +
  theme(
    axis.text.y        = element_text(
      size  = 8.5,
      face  = ifelse(rev(levels(mr_plot$row_label)) %in%
                       mr_plot$row_label[mr_plot$is_primary],
                     "bold", "plain")
    ),
    axis.line.y        = element_blank(),
    axis.ticks.y       = element_blank(),
    panel.grid.major.y = element_line(color = "#F2F2F2", linewidth = 0.3),
    legend.position    = c(0.11, 0.86),
    legend.title       = element_text(size = 8),
    legend.text        = element_text(size = 7.5),
    legend.key.size    = unit(0.35, "cm"),
    legend.box.background = element_rect(color = "#CCCCCC", linewidth = 0.3),
    legend.margin      = margin(3, 5, 3, 5)
  )

n_rows <- nrow(mr_plot)
h_mr   <- max(4.5, n_rows * 0.38 + 1.2)
ggsave(file.path(FIG_DIR, "MR_bidirectional_forest.pdf"), p_mr,
       width = 10, height = h_mr)
cat("  �?MR_bidirectional_forest.pdf\n")

# ─────────────────────────────────────────────────────────────
# FIG_CellDeconv_ME_Corr  (fix underscores + bar overflow)
# ─────────────────────────────────────────────────────────────
cat("�?Fig   �?CellDeconv ME Corr\n")

cor_mat <- read.csv(file.path(OUT_DIR, "celltype_ME_correlation.csv"),
                    row.names = 1)
if ("MEgrey" %in% colnames(cor_mat))
  cor_mat <- cor_mat[, colnames(cor_mat) != "MEgrey", drop = FALSE]

# Top 6 modules by maximum |r|
mod_str <- apply(abs(cor_mat), 2, max, na.rm = TRUE)
keep_m  <- names(sort(mod_str, decreasing = TRUE))[1:min(6, ncol(cor_mat))]
cor_main <- cor_mat[, keep_m, drop = FALSE]

# Replace underscores in cell-type names
fix_ct <- function(x) {
  x <- gsub("_", " ", x, fixed = TRUE)
  x <- sub("Kupffer Macrophages", "Kupffer/\nMacrophages", x, fixed = TRUE)
  x <- sub("HSC Myofibroblasts",  "HSC/\nMyofibroblasts", x, fixed = TRUE)
  x <- sub("NK T cells",          "NK/T cells",          x, fixed = TRUE)
  x <- sub("LSEC Endothelial",    "LSEC/\nEndothelial",  x, fixed = TRUE)
  x
}
mod_label <- function(x) sub("^ME", "", x)

cor_long <- as.data.frame(as.table(as.matrix(cor_main)),
                           stringsAsFactors = FALSE)
names(cor_long) <- c("CellType", "Module", "Correlation")
cor_long$CT_clean  <- fix_ct(cor_long$CellType)
cor_long$Mod_clean <- mod_label(cor_long$Module)
cor_long$Module   <- factor(cor_long$Module, levels = keep_m)
cor_long$CT_clean <- factor(cor_long$CT_clean,
                             levels = rev(fix_ct(rownames(cor_main))))

# Panel A: heatmap
p_heat <- ggplot(cor_long,
                 aes(x = Module, y = CT_clean, fill = Correlation)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(
    aes(label = ifelse(abs(Correlation) >= 0.40,
                       sprintf("%.2f", Correlation), "")),
    size  = 3.0,
    color = ifelse(abs(cor_long$Correlation) >= 0.68, "white", "#222222")
  ) +
  scale_fill_gradient2(
    low = SCALE_DIV_LO, mid = SCALE_DIV_MID, high = SCALE_DIV_HI,
    limits = c(-1, 1), name = "r",
    guide  = guide_colorbar(barwidth = 0.55, barheight = 7)
  ) +
  scale_x_discrete(labels = mod_label) +
  labs(
    title = "A  Module\u2013cell type correlation (top modules)",
    x     = "MASLD module eigengenes",
    y     = NULL
  ) +
  theme_pub(base_size = 10.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        axis.ticks  = element_blank(),
        axis.line   = element_blank())

# Panel B: horizontal bar chart
key_pairs <- cor_long %>%
  mutate(abs_r = abs(Correlation)) %>%
  arrange(desc(abs_r)) %>%
  slice_head(n = 8) %>%
  mutate(
    Pair = paste(CT_clean, Mod_clean, sep = " vs ME"),
    Pair = gsub("\n", " ", Pair, fixed = TRUE),   # flatten newlines for bar labels
    Pair = factor(Pair, levels = rev(unique(Pair)))
  )

# Compute x limits with enough room for labels
max_abs_r <- max(abs(key_pairs$Correlation), na.rm = TRUE)
xlim_lo   <- min(key_pairs$Correlation, na.rm = TRUE) - max_abs_r * 0.45
xlim_hi   <- max(key_pairs$Correlation, na.rm = TRUE) + max_abs_r * 0.38

p_bar <- ggplot(key_pairs,
                aes(x = Pair, y = Correlation, fill = Correlation > 0)) +
  geom_col(width = 0.72, alpha = 0.90) +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "grey40", linewidth = 0.4) +
  geom_text(
    aes(y     = Correlation + ifelse(Correlation > 0,  0.025, -0.025),
        label = sprintf("r\u2009=\u2009%.2f", Correlation),
        hjust = ifelse(Correlation > 0, 0, 1)),
    size = 3.0, color = "#333333"
  ) +
  scale_fill_manual(values = c("TRUE" = PAL_ALD, "FALSE" = PAL_MASLD),
                    guide = "none") +
  scale_y_continuous(limits = c(xlim_lo, xlim_hi)) +
  coord_flip() +
  labs(title = "B  Strongest module\u2013cell type associations",
       x = NULL, y = "Pearson correlation") +
  theme_pub(base_size = 10.5) +
  theme(legend.position = "none")

fig_corr <- p_heat / p_bar +
  patchwork::plot_layout(heights = c(1.05, 0.95))
ggsave(file.path(FIG_DIR, "Fig_CellDeconv_ME_Corr.pdf"), fig_corr,
       width = 8.4, height = 8.8)
cat("  �?Fig_CellDeconv_ME_Corr.pdf\n")

# ─────────────────────────────────────────────────────────────
# FIG_DirectContrast_Enrichment  (fix FDR label clipping)
# ─────────────────────────────────────────────────────────────
cat("�?Fig   �?DirectContrast Enrichment\n")

plot_df <- read_csv(file.path(TAB_DIR, "Fig10_degset_only_plot_data.csv"),
                    show_col_types = FALSE) %>%
  mutate(
    plot_nes     = ifelse(is.na(NES), 0, NES),
    pathway_label = factor(pathway_label,
                           levels = c("ALD-specific DEGs",
                                      "MASLD-specific DEGs",
                                      "Shared DEGs")),
    direction = case_when(
      is.na(NES) ~ "Not tested",
      NES >= 0   ~ "MASLD-enriched",
      TRUE       ~ "ALD/Steatosis-enriched"
    ),
    fdr_label = ifelse(
      !is.na(padj),
      paste0("FDR\u2009=\u2009", formatC(padj, format = "e", digits = 1)),
      NA_character_
    )
  )

df_non_na <- filter(plot_df, !is.na(NES))
df_na     <- filter(plot_df,  is.na(NES))

p_enrich <- ggplot(plot_df,
                   aes(x = plot_nes, y = pathway_label,
                       color = direction, shape = direction)) +
  geom_vline(xintercept = 0, linetype = "dashed",
             color = "grey60", linewidth = 0.4) +
  geom_point(size = 4, stroke = 0.8) +
  # FDR labels ABOVE the dot (nudge_y) �?avoids horizontal clipping
  geom_text(
    data = df_non_na,
    aes(x = plot_nes, y = pathway_label, label = fdr_label),
    nudge_y  = 0.30,
    hjust    = 0.5,
    size     = 2.85,
    color    = "#333333",
    inherit.aes = FALSE
  ) +
  # n.t. label
  geom_text(
    data = df_na,
    aes(x = 0, y = pathway_label, label = "n.t."),
    nudge_x = 0.08, hjust = 0,
    size = 2.85, color = "grey30",
    inherit.aes = FALSE
  ) +
  facet_wrap(~ contrast, ncol = 2, scales = "free_x") +
  scale_color_manual(
    values = c("MASLD-enriched"         = PAL_BLUE,
               "ALD/Steatosis-enriched" = PAL_RED,
               "Not tested"             = PAL_GREY),
    guide = "none"
  ) +
  scale_shape_manual(
    values = c("MASLD-enriched" = 16, "ALD/Steatosis-enriched" = 16,
               "Not tested" = 4),
    guide = "none"
  ) +
  labs(x = "Normalized enrichment score (NES)", y = NULL) +
  theme_pub(base_size = 11) +
  theme(
    strip.text    = element_text(face = "bold", size = 10.5),
    panel.spacing = unit(1.8, "lines")
  )

ggsave(file.path(FIG_DIR, "Fig_DirectContrast_Enrichment.pdf"),
       p_enrich, width = 9.5, height = 5.0)
cat("  �?Fig_DirectContrast_Enrichment.pdf\n")

# ─────────────────────────────────────────────────────────────
# FIG 6: scRNA cell-state panels (fix theme_bw �?theme_pub)
# ─────────────────────────────────────────────────────────────
cat("�?Fig 6  �?scRNA cell-state panels\n")

SCST_DIR <- "MASLD_ALD/output/data/scst_results"
f_scores6 <- file.path(SCST_DIR, "GSE202379_cell_state_module_scores.csv")
f_hubs6   <- file.path(SCST_DIR, "GSE202379_hub_expression_by_cell_state.csv")

if (!file.exists(f_scores6) || !file.exists(f_hubs6)) {
  cat("  �?scRNA summary files missing �?skipping Fig6\n")
} else {
  scores6 <- read_csv(f_scores6, show_col_types = FALSE) %>%
    mutate(cell_state = as.character(cell_state))

  # Panel 6A: brown score
  score6a_order <- scores6 %>% arrange(desc(brown_mean)) %>% pull(cell_state)
  scores6a <- scores6 %>%
    mutate(cell_state = factor(cell_state, levels = rev(score6a_order)))

  p6a <- ggplot(scores6a, aes(x = brown_mean, y = cell_state, fill = brown_mean)) +
    geom_col(width = 0.72, color = "white", linewidth = 0.3) +
    scale_fill_gradient(low = SCALE_FIB_LO, high = SCALE_FIB_HI, guide = "none") +
    labs(
      title = "A  Conserved brown-module score across cell states",
      x = "Mean brown-module score",
      y = NULL
    ) +
    theme_pub(base_size = 10)

  # Panel 6C: AH-immune score
  score6c_order <- scores6 %>% arrange(desc(ah_immune_mean)) %>% pull(cell_state)
  scores6c <- scores6 %>%
    mutate(cell_state = factor(cell_state, levels = rev(score6c_order)))

  p6c <- ggplot(scores6c, aes(x = ah_immune_mean, y = cell_state, fill = ah_immune_mean)) +
    geom_col(width = 0.72, color = "white", linewidth = 0.3) +
    scale_fill_gradient(low = "#FCE4CC", high = PAL_ALD, guide = "none") +
    labs(
      title = "C  AH-weighted immune-programme score across cell states",
      x = "Mean AH-immune score",
      y = NULL
    ) +
    theme_pub(base_size = 10)

  hubs6 <- read_csv(f_hubs6, show_col_types = FALSE) %>%
    mutate(cell_state = as.character(cell_state))

  as_z6 <- function(x) {
    s <- sd(x, na.rm = TRUE)
    if (!is.finite(s) || s == 0) return(rep(0, length(x)))
    (x - mean(x, na.rm = TRUE)) / s
  }

  mk_hub_panel6 <- function(genes, panel_title) {
    present <- intersect(genes, colnames(hubs6))
    if (length(present) == 0) return(NULL)
    d <- hubs6 %>%
      select(cell_state, all_of(present)) %>%
      pivot_longer(cols = all_of(present), names_to = "gene", values_to = "expr") %>%
      group_by(gene) %>%
      mutate(expr_z = as_z6(expr)) %>%
      ungroup()
    cs_order6 <- d %>%
      group_by(cell_state) %>%
      summarize(m = mean(expr_z, na.rm = TRUE), .groups = "drop") %>%
      arrange(desc(m)) %>% pull(cell_state)
    d <- d %>%
      mutate(
        cell_state = factor(cell_state, levels = rev(cs_order6)),
        gene       = factor(gene, levels = present)
      )
    ggplot(d, aes(x = gene, y = cell_state, fill = expr_z)) +
      geom_tile(color = "white", linewidth = 0.30) +
      scale_fill_gradient2(low = SCALE_DIV_LO, mid = SCALE_DIV_MID, high = SCALE_DIV_HI,
                           midpoint = 0, name = "Z-score") +
      labs(title = panel_title, x = NULL, y = NULL) +
      theme_pub(base_size = 10) +
      theme(
        axis.text.x = element_text(angle = 30, hjust = 1),
        axis.ticks  = element_blank(),
        axis.line   = element_blank()
      )
  }

  p6b <- mk_hub_panel6(c("AQP1", "LTBP2", "EFEMP1"),
                        "B  Fibrosis hub genes in cell states")
  p6d <- mk_hub_panel6(c("TYROBP", "MRC1", "IL10RA", "IL6R"),
                        "D  Differential immune-hub state restriction")

  # Save individual panels (as before) AND a combined 2×2 layout
  ggsave(file.path(FIG_DIR, "Fig6A_BrownScore_CellStates_GSE202379.pdf"),
         p6a, width = 6.4, height = 4.8)
  ggsave(file.path(FIG_DIR, "Fig6C_AHImmuneScore_CellStates_GSE202379.pdf"),
         p6c, width = 6.4, height = 4.8)
  if (!is.null(p6b))
    ggsave(file.path(FIG_DIR, "Fig6B_FibrosisHub_Heatmap_GSE202379.pdf"),
           p6b, width = 6.4, height = 4.8)
  if (!is.null(p6d))
    ggsave(file.path(FIG_DIR, "Fig6D_ImmuneHub_Heatmap_GSE202379.pdf"),
           p6d, width = 6.4, height = 4.8)

  if (!is.null(p6b) && !is.null(p6d)) {
    p6a_main <- p6a + labs(title = "C  Conserved brown-module score across cell states")
    p6b_main <- p6b + labs(title = "D  Fibrosis hub genes in cell states")
    p6c_main <- p6c + labs(title = "E  AH-weighted immune-programme score across cell states")
    p6d_main <- p6d + labs(title = "F  Differential immune-hub state restriction")

    fig6_combined <- (p6a_main | p6b_main) / (p6c_main | p6d_main) +
      patchwork::plot_annotation(
        theme = theme(plot.background = element_rect(fill = "white", color = NA))
      )
    ggsave(file.path(FIG_DIR, "Fig6_scRNA_Anchoring_GSE202379.pdf"),
           fig6_combined, width = 13, height = 9.6)
    cat("  �?Fig6 panels + Fig6_scRNA_Anchoring_GSE202379.pdf\n")
  } else {
    cat("  �?Fig6 individual panels\n")
  }
}

# ─────────────────────────────────────────────────────────────
# FIG 7: Pseudobulk + communication topology (theme_bw �?theme_pub)
# ─────────────────────────────────────────────────────────────
cat("�?Fig 7  �?Pseudobulk + communication topology\n")

f_pb7   <- file.path(SCST_DIR, "GSE202379_pseudobulk_module_scores.csv")
f_c202  <- file.path(SCST_DIR, "GSE202379_communication_topology_compartment.csv")
f_c236  <- file.path(SCST_DIR, "GSE236382_communication_topology_compartment.csv")

if (!file.exists(f_pb7) || !file.exists(f_c202) || !file.exists(f_c236)) {
  cat("  �?scRNA files missing �?skipping Fig7\n")
} else {
  col_control7 <- "#BDBDBD"
  col_brown7   <- "#8C6D31"
  col_ah7      <- "#D95F0E"

  format_p7 <- function(p) {
    if (!is.finite(p) || is.na(p)) return("n.s.")
    if (p < 2e-16)  return("< 2e-16")
    if (p < 1e-3)   return(formatC(p, format = "e", digits = 2))
    sprintf("%.3f", p)
  }

  calc_wilcox7 <- function(df, metric_col, facet_col, group_col = "disease_binary") {
    bind_rows(lapply(unique(df[[facet_col]]), function(cs) {
      d <- df[df[[facet_col]] == cs, , drop = FALSE]
      d <- d[is.finite(d[[metric_col]]), , drop = FALSE]
      if (nrow(d) < 4 || length(unique(d[[group_col]])) < 2)
        return(data.frame(cell_state = cs, p = NA_real_, p_adj_bh = NA_real_))
      p <- tryCatch(wilcox.test(d[[metric_col]] ~ d[[group_col]])$p.value,
                    error = function(e) NA_real_)
      data.frame(cell_state = cs, p = p, p_adj_bh = NA_real_)
    })) %>%
      mutate(p_adj_bh = p.adjust(p, method = "BH"))
  }

  pb7 <- read_csv(f_pb7, show_col_types = FALSE) %>%
    mutate(
      disease_binary = factor(disease_binary, levels = c("Control", "Disease")),
      cell_state     = as.character(cell_state)
    )

  fibro7  <- c("Stellate", "Cholangiocytes")
  immune7 <- c("Macrophages", "Neutrophils", "Lymphocytes")

  pa7_df    <- pb7 %>% filter(cell_state %in% fibro7) %>%
    mutate(cell_state = factor(cell_state, levels = fibro7))
  pa7_stats <- calc_wilcox7(pa7_df, "brown_score", "cell_state")
  pa7_ann   <- pa7_df %>%
    group_by(cell_state) %>%
    summarize(y = max(brown_score, na.rm = TRUE) * 1.09, .groups = "drop") %>%
    left_join(pa7_stats, by = "cell_state") %>%
    mutate(label = paste0("BH P = ", vapply(p_adj_bh, format_p7, character(1))))

  pA7 <- ggplot(pa7_df, aes(x = disease_binary, y = brown_score, fill = disease_binary)) +
    geom_boxplot(width = 0.58, outlier.shape = NA, alpha = 0.65) +
    geom_jitter(width = 0.12, size = 0.9, alpha = 0.50) +
    scale_fill_manual(values = c(Control = col_control7, Disease = col_brown7),
                      guide = "none") +
    facet_wrap(~ cell_state, scales = "free_y") +
    geom_text(data = pa7_ann,
              aes(x = 1.5, y = y, label = label),
              inherit.aes = FALSE, size = 2.85) +
    labs(title = "A  Fibrosis-module enrichment (fibrogenic compartments)",
         x = NULL, y = "Brown-module pseudobulk score") +
    theme_pub(base_size = 10)

  pb7_df    <- pb7 %>% filter(cell_state %in% immune7) %>%
    mutate(cell_state = factor(cell_state, levels = immune7))
  pb7_stats <- calc_wilcox7(pb7_df, "ah_immune_score", "cell_state")
  pb7_ann   <- pb7_df %>%
    group_by(cell_state) %>%
    summarize(y = max(ah_immune_score, na.rm = TRUE) * 1.09, .groups = "drop") %>%
    left_join(pb7_stats, by = "cell_state") %>%
    mutate(label = paste0("BH P = ", vapply(p_adj_bh, format_p7, character(1))))

  pB7 <- ggplot(pb7_df, aes(x = disease_binary, y = ah_immune_score, fill = disease_binary)) +
    geom_boxplot(width = 0.58, outlier.shape = NA, alpha = 0.65) +
    geom_jitter(width = 0.12, size = 0.9, alpha = 0.50) +
    scale_fill_manual(values = c(Control = col_control7, Disease = col_ah7),
                      guide = "none") +
    facet_wrap(~ cell_state, scales = "free_y") +
    geom_text(data = pb7_ann,
              aes(x = 1.5, y = y, label = label),
              inherit.aes = FALSE, size = 2.85) +
    labs(title = "B  AH immune-programme enrichment (immune compartments)",
         x = NULL, y = "AH-immune pseudobulk score") +
    theme_pub(base_size = 10)

  prep_comm7 <- function(f, ds_label) {
    read_csv(f, show_col_types = FALSE) %>%
      mutate(
        total_score = as.numeric(total_score),
        log_score   = log10(total_score + 1e-4),
        dataset     = ds_label
      )
  }
  c202_7 <- prep_comm7(f_c202, "MASLD (GSE202379)")
  c236_7 <- prep_comm7(f_c236, "AH-ALD (GSE236382)")

  log_range7 <- range(c(c202_7$log_score, c236_7$log_score), na.rm = TRUE)
  comm_theme7 <- theme_pub(base_size = 10) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1),
      axis.ticks  = element_blank(),
      axis.line   = element_blank(),
      panel.background = element_rect(fill = "white", color = NA)
    )

  make_comm7 <- function(d, title_text) {
    sender_lvl   <- unique(d$sender_compartment)
    receiver_lvl <- unique(d$receiver_compartment)
    ggplot(d, aes(x = factor(sender_compartment, levels = sender_lvl),
                  y = factor(receiver_compartment, levels = rev(receiver_lvl)),
                  fill = log_score)) +
      geom_tile(color = "white", linewidth = 0.30) +
      scale_fill_gradientn(
        colours = c("#F7FCF5", "#74C476", "#238B45"),
        limits  = log_range7, name = "log\u2081\u2080(score)"
      ) +
      labs(title = title_text,
           x = "Sender compartment", y = "Receiver compartment") +
      comm_theme7
  }

  pC7 <- make_comm7(c202_7, "C  MASLD communication topology (GSE202379)")
  pD7 <- make_comm7(c236_7, "D  AH communication topology (GSE236382)")

  fig7 <- (pA7 | pB7) / (pC7 | pD7) +
    patchwork::plot_annotation(
      theme = theme(plot.background = element_rect(fill = "white", color = NA))
    )
  ggsave(file.path(FIG_DIR, "Fig7_ABCD_Unified.pdf"), fig7, width = 14, height = 10)
  cat("  �?Fig7_ABCD_Unified.pdf\n")
}

# ─────────────────────────────────────────────────────────────
# FIG_ALD_Spectrum: ALD-specific DEG pattern summary
# ─────────────────────────────────────────────────────────────
cat("�?Fig   �?ALD Spectrum Heatmap (pattern + trajectories)\n")

f_ald_patterns <- file.path(TAB_DIR, "ALD_spectrum_DEG_patterns.csv")
if (!file.exists(f_ald_patterns)) {
  cat("  �?ALD_spectrum_DEG_patterns.csv not found �?skipping\n")
} else {
  stage_df_sp <- read.csv(f_ald_patterns, stringsAsFactors = FALSE, check.names = FALSE)
  if ("gene" %in% colnames(stage_df_sp)) rownames(stage_df_sp) <- stage_df_sp$gene

  pattern_levels_sp <- c(
    "Progressive_increase", "AH_peak", "Cirrhosis_peak",
    "Progressive_decrease", "Non_monotone"
  )
  pattern_labels_sp <- c(
    "Progressive\nincrease", "AH\npeak", "Cirrhosis\npeak",
    "Progressive\ndecrease", "Non-\nmonotone"
  )
  pattern_colors_sp <- c(
    "Progressive_increase" = "#1A9850",
    "AH_peak"              = "#D6604D",
    "Cirrhosis_peak"       = "#9970AB",
    "Progressive_decrease" = "#2166AC",
    "Non_monotone"         = "#888888"
  )

  patt_df_sp <- as.data.frame(table(stage_df_sp$pattern), stringsAsFactors = FALSE)
  names(patt_df_sp) <- c("pattern", "n")
  patt_df_sp$n    <- as.integer(patt_df_sp$n)
  total_sp        <- sum(patt_df_sp$n)
  patt_df_sp$pct  <- 100 * patt_df_sp$n / total_sp
  patt_df_sp$label <- paste0(patt_df_sp$n, " (", sprintf("%.1f%%", patt_df_sp$pct), ")")
  patt_df_sp$pattern <- factor(patt_df_sp$pattern, levels = pattern_levels_sp)
  patt_df_sp$fill_col <- pattern_colors_sp[as.character(patt_df_sp$pattern)]

  # x upper limit: longest bar + room for label
  xlim_sp <- max(patt_df_sp$pct, na.rm = TRUE) * 1.38

  p_pattern_sp <- ggplot(patt_df_sp,
                          aes(x = pct, y = reorder(as.character(pattern), pct),
                              fill = pattern)) +
    geom_col(alpha = 0.88, width = 0.70) +
    geom_text(aes(label = label), hjust = -0.06, size = 3.0, color = "#333333") +
    scale_fill_manual(values = pattern_colors_sp, guide = "none") +
    scale_y_discrete(labels = setNames(pattern_labels_sp, pattern_levels_sp)) +
    scale_x_continuous(limits = c(0, xlim_sp),
                       expand = expansion(mult = c(0, 0))) +
    labs(
      title = "A  ALD-specific DEG pattern classes across ALD spectrum",
      x     = "Proportion of ALD-specific genes (%)",
      y     = NULL
    ) +
    theme_pub(base_size = 11) +
    theme(plot.margin = margin(8, 14, 8, 8))

  # Representative trajectories
  stage_cols_sp <- c("ALD_Steatosis", "ALD_AH", "ALD_Cirrhosis")
  stage_cols_sp <- intersect(stage_cols_sp, colnames(stage_df_sp))

  if (length(stage_cols_sp) == 3 && "pattern" %in% colnames(stage_df_sp)) {
    stage_df_sp$dynamic_range <- apply(
      stage_df_sp[, stage_cols_sp, drop = FALSE], 1,
      function(x) diff(range(x, na.rm = TRUE))
    )
    key_patt_sp <- c("Progressive_increase","AH_peak","Cirrhosis_peak","Progressive_decrease")
    rep_genes_sp <- unlist(lapply(key_patt_sp, function(pn) {
      sub <- stage_df_sp[stage_df_sp$pattern == pn, , drop = FALSE]
      if (nrow(sub) == 0) return(character(0))
      sub <- sub[order(sub$dynamic_range, decreasing = TRUE), , drop = FALSE]
      head(rownames(sub), 2)
    }))

    if (length(rep_genes_sp) > 0) {
      rep_dat_sp <- stage_df_sp[rep_genes_sp,
                                c("pattern", stage_cols_sp), drop = FALSE]
      rep_dat_sp$gene <- rownames(rep_dat_sp)

      rep_long_sp <- reshape(
        rep_dat_sp,
        direction = "long",
        varying   = stage_cols_sp,
        v.names   = "mean_expr",
        timevar   = "stage",
        times     = stage_cols_sp,
        idvar     = c("gene", "pattern")
      )
      rep_long_sp <- as.data.frame(rep_long_sp)
      rownames(rep_long_sp) <- NULL
      rep_long_sp$stage   <- factor(rep_long_sp$stage,   levels = stage_cols_sp)
      rep_long_sp$pattern <- factor(rep_long_sp$pattern, levels = key_patt_sp)
      rep_long_sp$pattern <- droplevels(rep_long_sp$pattern)

      end_sp <- rep_long_sp %>% filter(stage == "ALD_Cirrhosis")

      # Assign a consistent, distinguishable color per gene
      gene_pal_sp <- setNames(
        scales::hue_pal()(length(unique(rep_long_sp$gene))),
        unique(rep_long_sp$gene)
      )

      p_traj_sp <- ggplot(rep_long_sp,
                           aes(x = stage, y = mean_expr,
                               group = gene, color = gene)) +
        geom_line(linewidth = 0.85, alpha = 0.90) +
        geom_point(size = 2.0, alpha = 0.95) +
        ggrepel::geom_text_repel(
          data = end_sp,
          aes(label = gene),
          direction = "y",
          nudge_x    = 0.25,
          hjust      = 0,
          size       = 2.7,
          show.legend = FALSE,
          segment.size = 0.3,
          segment.color = "grey60"
        ) +
        scale_color_manual(values = gene_pal_sp, guide = "none") +
        facet_wrap(~ pattern, scales = "free_y", ncol = 2) +
        coord_cartesian(clip = "off") +
        scale_x_discrete(
          labels = c(
            ALD_Steatosis  = "Steatosis",
            ALD_AH         = "AH",
            ALD_Cirrhosis  = "Cirrhosis"
          )
        ) +
        labs(
          title = "B  Representative gene trajectories by pattern class",
          x     = NULL,
          y     = "Mean normalized expression"
        ) +
        theme_pub(base_size = 10.5) +
        theme(
          strip.text    = element_text(face = "bold"),
          axis.text.x   = element_text(angle = 0),
          plot.margin   = margin(8, 32, 8, 8)
        )

      fig_spectrum_sp <- p_pattern_sp / p_traj_sp +
        patchwork::plot_layout(heights = c(1, 1.35))
      ggsave(file.path(FIG_DIR, "Fig_ALD_Spectrum_Heatmap.pdf"),
             fig_spectrum_sp, width = 10, height = 8.2)
      cat("  �?Fig_ALD_Spectrum_Heatmap.pdf\n")
    } else {
      cat("  �?No representative genes found �?saving pattern panel only\n")
      ggsave(file.path(FIG_DIR, "Fig_ALD_Spectrum_Heatmap.pdf"),
             p_pattern_sp, width = 7, height = 4)
    }
  } else {
    cat("  �?Stage columns missing �?saving pattern panel only\n")
    ggsave(file.path(FIG_DIR, "Fig_ALD_Spectrum_Heatmap.pdf"),
           p_pattern_sp, width = 7, height = 4)
  }
}

# ─────────────────────────────────────────────────────────────
# FIG 11: External robustness �?GSE240729 (fix label xlim + theme)
# ─────────────────────────────────────────────────────────────
cat("�?Fig 11 �?External robustness (GSE240729)\n")

EXT_DIR11   <- "MASLD_ALD/output/data/external/GSE240729"
f_scores11  <- file.path(EXT_DIR11, "GSE240729_signature_scores.csv")
f_trend11   <- file.path(TAB_DIR,   "GSE240729_signature_trend_by_stage.csv")
f_hub11     <- file.path(TAB_DIR,   "GSE240729_hub_directionality.csv")

if (!file.exists(f_scores11) || !file.exists(f_trend11) || !file.exists(f_hub11)) {
  cat("  �?GSE240729 output files missing �?skipping Fig11\n")
} else {
  scores11 <- read_csv(f_scores11, show_col_types = FALSE) %>%
    mutate(fib_stage = factor(fib_stage, levels = c("F0","F1","F2","F3","F4")))

  trend11 <- read_csv(f_trend11, show_col_types = FALSE) %>%
    mutate(
      fib_stage = factor(fib_stage, levels = c("F0","F1","F2","F3","F4")),
      signature = factor(signature,
        levels = c("brown_score","shared_score",
                   "masld_metabolic_score","ah_weighted_immune_score"),
        labels = c("Brown module","Shared DEG set",
                   "MASLD-enriched metabolic","AH-weighted immune"))
    )

  hub11 <- read_csv(f_hub11, show_col_types = FALSE) %>%
    mutate(direction = ifelse(is.na(rho), "NA",
                              ifelse(rho >= 0, "Positive", "Negative")))

  ct_brown11 <- suppressWarnings(
    cor.test(scores11$brown_score, as.numeric(sub("^F","",as.character(scores11$fib_stage))),
             method = "spearman", exact = FALSE))
  kw_brown11 <- kruskal.test(brown_score ~ fib_stage, data = scores11)

  p11A <- ggplot(scores11, aes(x = fib_stage, y = brown_score)) +
    geom_boxplot(fill = PAL_SHARED_FIBROSIS, alpha = 0.65, outlier.shape = NA, width = 0.60) +
    geom_jitter(width = 0.14, size = 1.5, alpha = 0.65, color = SCALE_FIB_HI) +
    annotate("text",
      x     = 4.55,
      y     = max(scores11$brown_score, na.rm = TRUE),
      hjust = 1, vjust = 1.3, size = 3.0,
      label = paste0(
        "Spearman rho = ",
        sprintf("%.2f", unname(ct_brown11$estimate)),
        "\nP = ",
        formatC(ct_brown11$p.value, format = "e", digits = 2),
        "\nKruskal-Wallis P = ",
        formatC(kw_brown11$p.value, format = "e", digits = 2)
      )
    ) +
    labs(
      title = "A  Brown-module score across fibrosis stages (GSE240729)",
      x     = "Fibrosis stage",
      y     = "Brown-module score (z-mean)"
    ) +
    theme_pub(base_size = 10.5)

  sig_pal11 <- c(
    "Brown module"              = PAL_SHARED_FIBROSIS,
    "Shared DEG set"            = "#4d4d4d",
    "MASLD-enriched metabolic"  = PAL_MASLD,
    "AH-weighted immune"        = PAL_ALD
  )

  p11B <- ggplot(trend11, aes(x = fib_stage, y = median_score,
                               color = signature, group = signature)) +
    geom_line(linewidth = 0.85) +
    geom_point(size = 2.2) +
    scale_color_manual(values = sig_pal11, name = NULL) +
    labs(
      title = "B  Prespecified signature trends across fibrosis stages",
      x     = "Fibrosis stage",
      y     = "Median signature score"
    ) +
    theme_pub(base_size = 10.5) +
    theme(legend.position = "bottom",
          legend.key.size = unit(0.38, "cm"))

  # Panel C: hub-gene correlation dotplot
  # Compute xlim with enough room for "FDR=X.Xe-XX" labels (~8 chars @ size 2.8)
  rho_range11 <- range(hub11$rho, na.rm = TRUE)
  rho_span11  <- diff(rho_range11)
  xlim_lo11   <- rho_range11[1] - rho_span11 * 0.15
  xlim_hi11   <- rho_range11[2] + rho_span11 * 0.68  # extra space for labels

  p11C <- ggplot(hub11, aes(x = rho, y = reorder(gene, rho), color = direction)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey65", linewidth = 0.4) +
    geom_point(size = 3.0) +
    geom_text(
      aes(label = ifelse(is.na(p_adj), "n.a.",
                         paste0("FDR\u2009=\u2009",
                                formatC(p_adj, format = "e", digits = 1)))),
      hjust = -0.12, size = 2.85, color = "#333333"
    ) +
    scale_color_manual(values = c(Positive = PAL_MASLD,
                                  Negative = PAL_ALD,
                                  "NA"     = PAL_CTRL),
                       guide = "none") +
    scale_x_continuous(limits = c(xlim_lo11, xlim_hi11),
                       expand = expansion(mult = c(0, 0))) +
    labs(
      title = "C  Hub-gene directionality vs fibrosis burden",
      x     = "Spearman rho (expression vs fibrosis stage)",
      y     = NULL
    ) +
    theme_pub(base_size = 10.5)

  fig11 <- (p11A | p11B) / p11C +
    patchwork::plot_layout(heights = c(1, 0.95)) +
    patchwork::plot_annotation(
      theme = theme(plot.background = element_rect(fill = "white", color = NA))
    )
  ggsave(file.path(FIG_DIR, "Fig11_ExternalRobustness_GSE240729.pdf"),
         fig11, width = 11, height = 8.2)
  cat("  �?Fig11_ExternalRobustness_GSE240729.pdf\n")
}

# ─────────────────────────────────────────────────────────────
cat("\n\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\n")
cat(" All improved figures saved to:\n  ", FIG_DIR, "\n")
cat("\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\n")
cat("Next step: recompile LaTeX\n  pdflatex MASLD_ALD_manuscript.tex\n")

# ==============================================================
# FIG_StageAware_ModuleEigengene
# Brown module eigengene across GSE135251 fibrosis stages
# ==============================================================
cat(">> Fig -- Stage-Aware Brown ME (GSE135251)\n")

masld_obj   <- readRDS(file.path(OUT_DIR, "GSE135251_MASLD_prepared.rds"))
wgcna_masld <- readRDS(file.path(OUT_DIR, "WGCNA_MASLD.rds"))

me_df <- as.data.frame(wgcna_masld$MEs)
me_df$sample_id_expr <- rownames(me_df)

pd <- masld_obj$pdata

stage_df <- left_join(
  me_df[, c("sample_id_expr", "MEbrown")],
  pd[, c("sample_id_expr", "fibrosis_stage", "paper_group")],
  by = "sample_id_expr"
) %>%
  filter(!is.na(MEbrown)) %>%
  mutate(
    fib_grp = case_when(
      paper_group == "Control"                      ~ "Ctrl",
      !is.na(fibrosis_stage) & fibrosis_stage == 0 ~ "F0",
      !is.na(fibrosis_stage) & fibrosis_stage == 1 ~ "F1",
      !is.na(fibrosis_stage) & fibrosis_stage == 2 ~ "F2",
      !is.na(fibrosis_stage) & fibrosis_stage == 3 ~ "F3",
      !is.na(fibrosis_stage) & fibrosis_stage == 4 ~ "F4",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(fib_grp)) %>%
  mutate(fib_grp = factor(fib_grp,
                           levels = c("Ctrl","F0","F1","F2","F3","F4")))

mean_df_st <- stage_df %>%
  group_by(fib_grp) %>%
  summarise(mean_ME = mean(MEbrown, na.rm = TRUE),
            se_ME   = sd(MEbrown,   na.rm = TRUE) / sqrt(n()),
            n       = n(), .groups = "drop")

stage_df$stage_num <- as.numeric(stage_df$fib_grp)
sp_st <- cor.test(stage_df$stage_num, stage_df$MEbrown,
                  method = "spearman", exact = FALSE)

sp_r_st <- sprintf("%.2f", unname(sp_st$estimate))
sp_p_st <- if (sp_st$p.value < 1e-15) {
  "< 1e-15"
} else {
  formatC(sp_st$p.value, format = "e", digits = 1)
}

fib_cols_st <- c(
  Ctrl = PAL_CTRL,
  F0   = SCALE_FIB_LO,
  F1   = "#E2CCA0",
  F2   = SCALE_FIB_MID,
  F3   = "#A8845A",
  F4   = SCALE_FIB_HI
)

p_stage <- ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "grey70", linewidth = 0.4) +
  geom_jitter(data   = stage_df,
              aes(x  = fib_grp, y = MEbrown, color = fib_grp),
              width  = 0.16, height = 0, size = 1.5, alpha = 0.50) +
  geom_line(data  = mean_df_st,
            aes(x = fib_grp, y = mean_ME, group = 1),
            color = "#444444", linewidth = 0.75) +
  geom_errorbar(data = mean_df_st,
                aes(x    = fib_grp,
                    ymin = mean_ME - se_ME,
                    ymax = mean_ME + se_ME),
                width = 0.14, color = "#222222", linewidth = 0.55) +
  geom_point(data  = mean_df_st,
             aes(x = fib_grp, y = mean_ME, fill = fib_grp),
             shape = 22, size = 5.2, color = "#111111", stroke = 0.5) +
  scale_color_manual(values = fib_cols_st, guide = "none") +
  scale_fill_manual(values  = fib_cols_st, guide = "none") +
  scale_x_discrete(labels = c(Ctrl = "Control",
                               F0 = "F0", F1 = "F1",
                               F2 = "F2", F3 = "F3", F4 = "F4")) +
  annotate("text",
           x     = 5.7,
           y     = max(stage_df$MEbrown, na.rm = TRUE) * 0.85,
           label = paste0("Spearman\nr = ", sp_r_st,
                          "\nP ", sp_p_st),
           size  = 3.1, hjust = 1, color = "#333333",
           fontface = "italic") +
  labs(
    title    = "Brown module eigengene increases with fibrosis severity",
    subtitle = paste0("GSE135251 MASLD-spectrum biopsy cohort (n\u2009=\u2009",
                      nrow(stage_df), " samples); mean \u00b1 SE shown"),
    x        = "Fibrosis stage",
    y        = "Brown module eigengene (MEbrown)"
  ) +
  theme_pub(base_size = 11)

ggsave(file.path(FIG_DIR, "Fig_StageAware_ModuleEigengene.pdf"),
       p_stage, width = 6.8, height = 4.8)
cat("  OK Fig_StageAware_ModuleEigengene.pdf\n")

# ==============================================================
# FIG_GSE126848_BrownModule_Group -- improved publication version
# Violin + boxplot + jitter + BH-adjusted significance brackets
# ==============================================================
cat(">> Fig -- GSE126848 Brown Module Group (improved)\n")

TAB_DIR_L  <- "MASLD_ALD/output/tables"
scores_126 <- read.csv(file.path(TAB_DIR_L, "GSE126848_brown_module_scores.csv"))
stats_126  <- read.csv(file.path(TAB_DIR_L, "GSE126848_brown_module_stats.csv"))
pw_126     <- read.csv(file.path(TAB_DIR_L, "GSE126848_brown_module_pairwise.csv"))

plot_126 <- scores_126 %>%
  filter(!is.na(group3)) %>%
  mutate(group3 = factor(group3,
                          levels = c("Control_nonNAFLD","NAFLD","NASH")))

sp_rho_126 <- stats_126$value[stats_126$metric ==
                               "spearman_rho_stage_vs_brown_me"]
kw_p_126   <- stats_126$value[stats_126$metric == "kruskal_p_group3"]
n_g126     <- table(plot_126$group3)

grp_labs_126 <- setNames(
  paste0(c("Control/\nnon-NAFLD", "NAFLD", "NASH"),
         "\n(n=",
         as.integer(n_g126[c("Control_nonNAFLD","NAFLD","NASH")]),
         ")"),
  c("Control_nonNAFLD","NAFLD","NASH")
)

pw_p_fn <- function(a, b) {
  v <- pw_126$adj_p_bh[pw_126$groupA == a & pw_126$groupB == b]
  if (length(v) == 0)
    v <- pw_126$adj_p_bh[pw_126$groupA == b & pw_126$groupB == a]
  if (length(v) == 0) return(NA_real_)
  v[1]
}
sig_lbl_fn <- function(p) {
  if (is.na(p))  return("ns")
  if (p < 0.001) return("***")
  if (p < 0.01)  return("**")
  if (p < 0.05)  return("*")
  sprintf("p=%.3f", p)
}

p_cn  <- pw_p_fn("NAFLD","Control_nonNAFLD")
p_csh <- pw_p_fn("NASH", "Control_nonNAFLD")

y_max_126   <- max(plot_126$brown_me, na.rm = TRUE)
y_rng_126   <- diff(range(plot_126$brown_me, na.rm = TRUE))
b1_y <- y_max_126 + y_rng_126 * 0.10
b2_y <- y_max_126 + y_rng_126 * 0.26
b_nudge <- y_rng_126 * 0.05
tick_drop <- y_rng_126 * 0.03

pal_126f <- c(
  Control_nonNAFLD = PAL_CTRL,
  NAFLD             = SCALE_FIB_MID,
  NASH              = SCALE_FIB_HI
)
pal_126c <- c(
  Control_nonNAFLD = "#777777",
  NAFLD             = "#9A7A3A",
  NASH              = "#5A3800"
)

p_126 <- ggplot(plot_126,
                aes(x = group3, y = brown_me, fill = group3)) +
  geom_violin(trim = FALSE, alpha = 0.25,
              linewidth = 0.30, color = "grey55") +
  geom_boxplot(outlier.shape = NA, alpha = 0.80,
               width = 0.21, linewidth = 0.40, color = "#333333") +
  geom_jitter(aes(color = group3),
              width = 0.10, height = 0, size = 1.9, alpha = 0.62) +
  # Bracket: NAFLD vs Control
  annotate("segment", x = 1, xend = 2,   y = b1_y, yend = b1_y,
           color = "#555555", linewidth = 0.45) +
  annotate("segment", x = 1, xend = 1,   y = b1_y, yend = b1_y - tick_drop,
           color = "#555555", linewidth = 0.45) +
  annotate("segment", x = 2, xend = 2,   y = b1_y, yend = b1_y - tick_drop,
           color = "#555555", linewidth = 0.45) +
  annotate("text",    x = 1.5, y = b1_y + b_nudge,
           label = sig_lbl_fn(p_cn), size = 3.4, color = "#333333") +
  # Bracket: NASH vs Control
  annotate("segment", x = 1, xend = 3,   y = b2_y, yend = b2_y,
           color = "#555555", linewidth = 0.45) +
  annotate("segment", x = 1, xend = 1,   y = b2_y, yend = b2_y - tick_drop,
           color = "#555555", linewidth = 0.45) +
  annotate("segment", x = 3, xend = 3,   y = b2_y, yend = b2_y - tick_drop,
           color = "#555555", linewidth = 0.45) +
  annotate("text",    x = 2,   y = b2_y + b_nudge,
           label = sig_lbl_fn(p_csh), size = 3.4, color = "#333333") +
  scale_fill_manual(values  = pal_126f, guide = "none") +
  scale_color_manual(values = pal_126c, guide = "none") +
  scale_x_discrete(labels = grp_labs_126) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
  labs(
    title    = "Brown module score in independent NAFLD cohort (GSE126848)",
    subtitle = paste0(
      "Ordered-category Spearman rho = ",
      sprintf("%.3f", sp_rho_126),
      ";  Kruskal-Wallis P = ",
      formatC(kw_p_126, format = "e", digits = 2)
    ),
    x = NULL,
    y = "Brown module eigengene-like score (PC1)"
  ) +
  theme_pub(base_size = 11)

ggsave(file.path(FIG_DIR, "Fig_GSE126848_BrownModule_Group.pdf"),
       p_126, width = 6.8, height = 5.5)
cat("  OK Fig_GSE126848_BrownModule_Group.pdf\n")
