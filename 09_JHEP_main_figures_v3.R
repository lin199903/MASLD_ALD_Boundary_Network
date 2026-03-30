##############################################################
# MASLD-ALD Study
# Script 09: JHEP Main Figures v3.0 â€?Publication-grade
# 7 main-text figures for JHEP Reports submission
# Unified style: base_size 14, consistent palette, no clipping
##############################################################


suppressMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(ggrepel)
  library(ggVennDiagram)
  library(forcats)
})

out_dir    <- "MASLD_ALD/output/data"
tab_dir    <- "MASLD_ALD/output/tables"
fig_dir    <- "MASLD_ALD/output/figures"
submit_dir <- "MASLD_ALD/manuscript/submit_JHEP_Elsevier/figures"

## Global theme ---------------------------------------------------------
theme_jhep <- function(base_size = 14) {
  theme_classic(base_size = base_size) %+replace%
    theme(
      plot.title       = element_text(face = "bold", size = base_size + 2, hjust = 0),
      plot.subtitle    = element_text(size = base_size - 1, color = "grey30"),
      axis.title       = element_text(size = base_size),
      axis.text        = element_text(size = base_size - 1),
      legend.text      = element_text(size = base_size - 2),
      legend.title     = element_text(size = base_size - 1),
      legend.key.size  = unit(0.35, "cm"),
      strip.text       = element_text(size = base_size - 1, face = "bold"),
      plot.margin      = margin(8, 8, 8, 8)
    )
}

## Colour palette -------------------------------------------------------
pal <- list(
  up       = "#CC3333",
  down     = "#3366CC",
  grey     = "grey80",
  brown    = "#8C4A2F",
  brown_lt = "#D4A574",
  green    = "#4DAF4A",
  orange   = "#FF7F00",
  purple   = "#984EA3",
  teal     = "#00CED1",
  gold     = "#CC9900",
  strong   = "#009933"
)

deg_res <- readRDS(file.path(out_dir, "DEG_results.rds"))

cat("=== Starting JHEP main figures v3.0 ===\n")

##############################################################
# FIGURE 1: Cross-disease DEG landscape
# A: Venn  B: Volcano (MASLD, hub genes labelled)  C: Bar
##############################################################
cat("--- Fig 1: DEG landscape ---\n")

# --- 1A: Venn (fixed labels) ---
venn_data <- list(
  MASLD = deg_res$masld$sig_genes,
  ALD   = deg_res$ald$sig_genes
)

p1a <- ggVennDiagram(
  venn_data,
  label_alpha = 0,
  category.names = c("MASLD-spectrum\nproxy (GSE135251)",
                      "AH-dominant\nALD (GSE28619)")
) +
  scale_fill_gradient(low = "#DDEEFF", high = "#3366CC") +
  scale_color_manual(values = c(pal$down, pal$up)) +
  labs(tag = "A") +
  theme(
    legend.position  = "none",
    plot.tag         = element_text(face = "bold", size = 18),
    plot.margin      = margin(5, 15, 5, 5)
  )

# --- 1B: Volcano (hub genes labelled) ---
shared_genes <- deg_res$shared_fc$gene

# Hub genes to always label
hub_genes <- c("AQP1", "LTBP2", "EFEMP1", "TREM2", "AKR1B10",
               "C3AR1", "EPB41L3", "CDH6", "SGPP1", "SCOC")

masld_full <- NULL
if (!is.null(deg_res$masld$full)) masld_full <- deg_res$masld$full
if (is.null(masld_full) && !is.null(deg_res$masld$deg_table)) masld_full <- deg_res$masld$deg_table

if (!is.null(masld_full)) {
  vdf <- masld_full
  if (!"gene" %in% names(vdf) && "Gene" %in% names(vdf)) vdf$gene <- vdf$Gene
  if (!"gene" %in% names(vdf) && !is.null(rownames(vdf))) vdf$gene <- rownames(vdf)

  vdf <- vdf %>%
    mutate(
      sig = !is.na(adj.P.Val) & adj.P.Val < 0.05 & abs(logFC) >= log2(1.2),
      category = case_when(
        !sig ~ "NS",
        gene %in% shared_genes & logFC > 0 ~ "Shared Up",
        gene %in% shared_genes & logFC < 0 ~ "Shared Down",
        logFC > 0 ~ "MASLD Up",
        TRUE ~ "MASLD Down"
      ),
      neglog10p = -log10(pmax(adj.P.Val, 1e-300)),
      is_hub = gene %in% hub_genes & sig
    )

  # Label: hub genes + top shared
  label_df <- vdf %>%
    filter(is_hub | (category %in% c("Shared Up", "Shared Down") &
                       rank(adj.P.Val, ties.method = "first") <= 5))

  col_map <- c(
    "NS"         = "grey85",
    "Shared Up"  = pal$up,
    "Shared Down"= pal$down,
    "MASLD Up"   = "#FFBB88",
    "MASLD Down" = "#AACCEE"
  )

  p1b <- ggplot(vdf, aes(logFC, neglog10p, color = category)) +
    geom_point(size = 0.3, alpha = 0.35) +
    geom_point(data = filter(vdf, category %in% c("Shared Up","Shared Down")),
               size = 0.6, alpha = 0.65) +
    geom_point(data = filter(vdf, is_hub),
               size = 1.8, alpha = 1, shape = 17) +
    geom_label_repel(
      data = label_df, aes(label = gene),
      size = 3.2, max.overlaps = 25, show.legend = FALSE,
      label.padding = unit(0.12, "lines"), segment.size = 0.3,
      fontface = "italic", fill = alpha("white", 0.85)
    ) +
    scale_color_manual(values = col_map, name = NULL) +
    geom_vline(xintercept = c(-log2(1.2), log2(1.2)),
               linetype = "dashed", color = "grey50", linewidth = 0.3) +
    geom_hline(yintercept = -log10(0.05),
               linetype = "dashed", color = "grey50", linewidth = 0.3) +
    labs(tag = "B",
         x = expression(log[2]~"Fold Change"),
         y = expression(-log[10]~"FDR")) +
    theme_jhep(13) +
    theme(
      plot.tag = element_text(face = "bold", size = 18),
      legend.position = "bottom"
    ) +
    guides(color = guide_legend(nrow = 2, override.aes = list(size = 2.5, alpha = 1)))
} else {
  p1b <- ggplot() + annotate("text", x=0.5, y=0.5, label="Volcano requires\ndeg_res$masld$full") +
    theme_void() + labs(tag = "B")
}

# --- 1C: Directionality bar ---
shared_total <- nrow(deg_res$shared_fc)
both_up    <- sum(deg_res$shared_fc$direction == "Both_Up", na.rm = TRUE)
both_down  <- sum(deg_res$shared_fc$direction == "Both_Down", na.rm = TRUE)
discordant <- sum(deg_res$shared_fc$direction == "Discordant", na.rm = TRUE)
concordant_pct <- 100 * (both_up + both_down) / shared_total

dir_df <- data.frame(
  direction = factor(c("Concordant Up", "Concordant Down", "Discordant"),
                     levels = c("Concordant Up", "Concordant Down", "Discordant")),
  n = c(both_up, both_down, discordant)
)
dir_df$pct <- 100 * dir_df$n / sum(dir_df$n)
dir_df$label <- paste0(dir_df$n, "\n(", sprintf("%.1f%%", dir_df$pct), ")")

p1c <- ggplot(dir_df, aes(x = "Shared\nDEGs", y = n, fill = direction)) +
  geom_col(width = 0.55, color = "white", linewidth = 0.4) +
  geom_text(aes(label = label), position = position_stack(vjust = 0.5),
            size = 3.5, lineheight = 0.9) +
  scale_fill_manual(
    values = c("Concordant Up" = pal$up, "Concordant Down" = pal$down,
               "Discordant" = "grey65"), name = NULL
  ) +
  labs(tag = "C",
       subtitle = paste0("n=", format(shared_total, big.mark = ","),
                         "; concordant ", sprintf("%.1f%%", concordant_pct)),
       x = NULL, y = "Number of genes") +
  theme_jhep(13) +
  theme(
    plot.tag = element_text(face = "bold", size = 18),
    legend.position = "bottom"
  )

fig1 <- p1a + p1b + p1c + plot_layout(widths = c(1, 1.4, 0.6))
ggsave(file.path(submit_dir, "Fig1_DEG_Landscape.pdf"), fig1,
       width = 16, height = 6.5, dpi = 300)
cat("  Saved Fig1_DEG_Landscape.pdf\n")


##############################################################
# FIGURE 2: Module preservation â€?dual-panel comparison
# A: Discovery (GSE28619, cross-platform)
# B: Same-platform (GSE142530, RNA-seqâ†’RNA-seq)
##############################################################
cat("--- Fig 2: Module preservation (dual) ---\n")

disc_df <- read.csv(file.path(out_dir, "module_preservation_summary.csv"))
sp_df   <- read.csv(file.path(tab_dir, "GSE142530_sameplatform_preservation_summary.csv"))

disc_df$cohort <- "Discovery: GSE28619\n(cross-platform)"
sp_df$cohort   <- "Same-platform: GSE142530\n(RNA-seq \u2192 RNA-seq)"

# Merge
pres_both <- bind_rows(disc_df, sp_df) %>%
  mutate(
    module = factor(module, levels = rev(c("brown","red","turquoise","blue",
                                            "green","yellow","black"))),
    is_brown = module == "brown"
  )

p2 <- ggplot(pres_both, aes(x = Zsummary, y = module)) +
  facet_wrap(~cohort, ncol = 2, scales = "free_x") +
  geom_segment(aes(x = 0, xend = Zsummary, y = module, yend = module),
               linewidth = 1.0, color = "grey75") +
  geom_point(aes(fill = is_brown), shape = 21, size = 5.5,
             color = "black", stroke = 0.4) +
  geom_vline(xintercept = 2, linetype = "dashed",
             color = pal$gold, linewidth = 0.7) +
  geom_vline(xintercept = 10, linetype = "dashed",
             color = pal$strong, linewidth = 0.7) +
  geom_text(
    data = pres_both %>% filter(is_brown),
    aes(label = paste0("Z = ", sprintf("%.1f", Zsummary))),
    nudge_x = 0.5, size = 4.5, fontface = "bold",
    color = pal$brown, hjust = 0
  ) +
  scale_fill_manual(values = c("TRUE" = pal$brown, "FALSE" = "grey55")) +
  scale_x_continuous(limits = c(-0.5, NA), expand = expansion(mult = c(0, 0.15))) +
  labs(
    x = "Z-summary preservation score",
    y = "MASLD-derived module"
  ) +
  theme_jhep(14) +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "grey95", color = NA)
  )

ggsave(file.path(submit_dir, "Fig2_Module_Preservation_Dual.pdf"), p2,
       width = 13, height = 5.5, dpi = 300)
cat("  Saved Fig2_Module_Preservation_Dual.pdf\n")


##############################################################
# FIGURE 3: Fibrosis robustness (GSE240729)
# A: Ridgeplot  B: Signature trends  C: Hub-gene forest
# (originally Fig 4, best figure â€?fix legend truncation)
##############################################################
cat("--- Fig 3: Fibrosis robustness ---\n")

# This figure already exists and is the strongest.
# Re-generate with fixed legend and consistent theme.
sig_scores <- read.csv(file.path(out_dir, "external/GSE240729/GSE240729_signature_scores.csv"))
meta_240   <- read.csv(file.path(out_dir, "external/GSE240729/GSE240729_metadata_clean.csv"))
hub_dir    <- read.csv(file.path(tab_dir, "GSE240729_hub_directionality.csv"))

# sig_scores already has fib_stage, so no need to merge
sc_merged <- sig_scores

# Harmonize column names
if ("brown_score" %in% names(sc_merged)) names(sc_merged)[names(sc_merged) == "brown_score"] <- "brown_module"
if ("shared_score" %in% names(sc_merged)) names(sc_merged)[names(sc_merged) == "shared_score"] <- "shared_DEG"
if ("masld_metabolic_score" %in% names(sc_merged)) names(sc_merged)[names(sc_merged) == "masld_metabolic_score"] <- "MASLD_metabolic"
if ("ah_weighted_immune_score" %in% names(sc_merged)) names(sc_merged)[names(sc_merged) == "ah_weighted_immune_score"] <- "AH_immune"

# Rename fib_stage -> fibrosis_stage
if ("fib_stage" %in% names(sc_merged) && !"fibrosis_stage" %in% names(sc_merged)) {
  names(sc_merged)[names(sc_merged) == "fib_stage"] <- "fibrosis_stage"
}

# 3A: Brown module score ridgeplot by fibrosis stage
sc_merged$fibrosis_stage <- factor(sc_merged$fibrosis_stage,
                                    levels = c("F0","F1","F2","F3","F4"))

library(ggridges)
p3a <- ggplot(sc_merged, aes(x = brown_module, y = fibrosis_stage, fill = fibrosis_stage)) +
  geom_density_ridges(scale = 1.2, alpha = 0.75, color = "white", linewidth = 0.3) +
  annotate("text", x = Inf, y = 0.6, label = expression(rho == 0.66~~italic(P) == 1.2%*%10^-9),
           hjust = 1.1, size = 3.8, color = "grey30") +
  scale_fill_manual(values = c("F0"="#E8F5E9","F1"="#A5D6A7","F2"="#66BB6A",
                                "F3"="#2E7D32","F4"="#1B5E20")) +
  labs(tag = "A", x = "Score (z-mean)", y = NULL,
       title = "Brown-module score (GSE240729)") +
  theme_jhep(13) +
  theme(legend.position = "none",
        plot.tag = element_text(face = "bold", size = 18))

# 3B: Signature trends â€?use pre-computed if available
# Try to build from signature scores
sig_names <- c("brown_module", "shared_DEG", "MASLD_metabolic", "AH_immune")
sig_labels <- c("Brown module", "Shared DEG set",
                "MASLD-enriched\nmetabolic", "AH-weighted\nimmune")

# Check which columns exist
avail_sigs <- sig_names[sig_names %in% names(sc_merged)]

if (length(avail_sigs) >= 2 && "fibrosis_stage" %in% names(sc_merged)) {
  trend_df <- sc_merged %>%
    select(fibrosis_stage, all_of(avail_sigs)) %>%
    pivot_longer(-fibrosis_stage, names_to = "signature", values_to = "score") %>%
    group_by(fibrosis_stage, signature) %>%
    summarise(median_score = median(score, na.rm = TRUE), .groups = "drop") %>%
    mutate(signature = factor(signature, levels = sig_names, labels = sig_labels[seq_along(sig_names) %in% which(sig_names %in% avail_sigs)]))

  p3b <- ggplot(trend_df, aes(fibrosis_stage, median_score, color = signature, group = signature)) +
    geom_line(linewidth = 1.1) +
    geom_point(size = 2.5) +
    scale_color_manual(values = c(pal$brown, "black", pal$teal, pal$up), name = NULL) +
    labs(tag = "B", x = "Fibrosis stage", y = "Median score",
         title = "Signature trends") +
    theme_jhep(13) +
    theme(plot.tag = element_text(face = "bold", size = 18),
          legend.position = "bottom",
          legend.text = element_text(size = 9))
} else {
  p3b <- ggplot() + annotate("text", x=.5, y=.5, label="Sig scores N/A") + theme_void()
}

# 3C: Hub-gene directionality forest plot
if (nrow(hub_dir) > 0) {
  # Ensure proper column names
  if (!"gene" %in% names(hub_dir)) {
    names(hub_dir)[1] <- "gene"
  }
  rho_col <- grep("^rho$|spearman|correlation", names(hub_dir), ignore.case = TRUE, value = TRUE)
  fdr_col <- grep("^p_adj$|fdr|adj.*p|q_value|padj", names(hub_dir), ignore.case = TRUE, value = TRUE)

  if (length(rho_col) > 0 && length(fdr_col) > 0) {
    hub_dir$rho_val <- hub_dir[[rho_col[1]]]
    hub_dir$fdr <- hub_dir[[fdr_col[1]]]
    hub_dir$rho <- hub_dir$rho_val
    hub_dir$gene <- factor(hub_dir$gene, levels = hub_dir$gene[order(hub_dir$rho)])
    hub_dir$sig_color <- ifelse(hub_dir$rho > 0, pal$brown, pal$up)
    hub_dir$fdr_label <- paste0("q = ", formatC(hub_dir$fdr, format = "e", digits = 1))

    p3c <- ggplot(hub_dir, aes(x = rho, y = gene)) +
      geom_segment(aes(x = 0, xend = rho, y = gene, yend = gene),
                   color = "grey70", linewidth = 0.7) +
      geom_point(aes(color = rho > 0), size = 4, shape = 18) +
      geom_text(aes(label = fdr_label), hjust = -0.1, size = 3.2, color = "grey30") +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
      scale_color_manual(values = c("TRUE" = pal$brown, "FALSE" = pal$up)) +
      scale_x_continuous(expand = expansion(mult = c(0.05, 0.35))) +
      labs(tag = "C", x = expression("Spearman "*rho), y = NULL,
           title = "Hub-gene directionality") +
      theme_jhep(13) +
      theme(legend.position = "none",
            plot.tag = element_text(face = "bold", size = 18),
            axis.text.y = element_text(face = "italic"))
  } else {
    p3c <- ggplot() + theme_void()
  }
} else {
  p3c <- ggplot() + theme_void()
}

fig3 <- p3a + p3b + p3c + plot_layout(widths = c(1, 1, 0.9))
ggsave(file.path(submit_dir, "Fig3_Fibrosis_Robustness.pdf"), fig3,
       width = 16, height = 5.5, dpi = 300)
cat("  Saved Fig3_Fibrosis_Robustness.pdf\n")


##############################################################
# FIGURE 4: Cell-type anchoring
# A: Module-cell type correlation  B: Hub gene heatmap
##############################################################
cat("--- Fig 4: Cell-type anchoring ---\n")

# These panels already exist and are readable.
# Re-generate with unified theme and larger fonts.

ct_corr <- read.csv(file.path(out_dir, "celltype_ME_correlation.csv"))

if (nrow(ct_corr) > 0) {
  # Detect column structure
  if ("module" %in% names(ct_corr) && "cell_type" %in% names(ct_corr) && "r" %in% names(ct_corr)) {
    ct_corr$sig <- ifelse(!is.na(ct_corr$r) & abs(ct_corr$r) >= 0.35,
                          sprintf("%.2f", ct_corr$r), "")

    p4a <- ggplot(ct_corr, aes(x = module, y = cell_type)) +
      geom_point(aes(size = abs(r), fill = r), shape = 21, color = "grey40", stroke = 0.3) +
      geom_text(aes(label = sig), size = 3, color = "grey20") +
      scale_fill_gradient2(low = pal$down, mid = "white", high = pal$up,
                           midpoint = 0, limits = c(-1, 1), name = "Pearson r") +
      scale_size_continuous(range = c(1, 12), name = "|r|") +
      labs(tag = "A", x = "MASLD module", y = NULL,
           title = "Module\u2013cell type correlation") +
      theme_jhep(13) +
      theme(
        plot.tag = element_text(face = "bold", size = 18),
        axis.text.x = element_text(angle = 30, hjust = 1),
        legend.position = "right"
      )
  } else {
    p4a <- ggplot() + annotate("text", x=.5, y=.5, label="Check ct_corr columns") + theme_void()
  }
} else {
  p4a <- ggplot() + theme_void()
}

# 4B: Use existing scRNA anchoring figure (already good quality)
# For now, just copy with note. We'll handle in the tex update.
# The existing Fig6_scRNA_Anchoring is adequate.
cat("  Note: Fig 4B uses existing scRNA anchoring panels\n")

# Save just panel A for now; B will be the existing scRNA heatmap
ggsave(file.path(submit_dir, "Fig4A_CellType_Correlation.pdf"), p4a,
       width = 8, height = 5.5, dpi = 300)
cat("  Saved Fig4A_CellType_Correlation.pdf\n")


##############################################################
# FIGURE 5: Longitudinal AH contraction (GSE270042)
# PROMOTED from supplementary to main text
# A: Paired slopegraph (d0â†’d28)  B: Hub gene direction
##############################################################
cat("--- Fig 5: Longitudinal AH contraction ---\n")

long_scores <- read.csv(file.path(tab_dir, "GSE270042_longitudinal_brown_scores_by_patient.csv"))
long_summary <- read.csv(file.path(tab_dir, "GSE270042_longitudinal_score_summary.csv"))
long_hub <- read.csv(file.path(tab_dir, "GSE270042_longitudinal_hub_summary.csv"))

# 5A: Paired slopegraph â€?shared brown core (28 genes)
core_dat <- long_scores %>% filter(signature == "Shared brown core (28 genes)")

core_long <- core_dat %>%
  select(patient_id, treatment, d0, d28) %>%
  pivot_longer(cols = c(d0, d28), names_to = "timepoint", values_to = "score") %>%
  mutate(timepoint = factor(timepoint, levels = c("d0", "d28"),
                            labels = c("Day 0", "Day 28")))

overall_p <- long_summary %>%
  filter(signature == "Shared brown core (28 genes)" & analysis_group == "Overall") %>%
  pull(p_value)

p5a <- ggplot(core_long, aes(x = timepoint, y = score, group = patient_id)) +
  geom_line(aes(color = treatment), alpha = 0.45, linewidth = 0.5) +
  geom_point(aes(fill = treatment), shape = 21, size = 2, alpha = 0.7,
             color = "white", stroke = 0.3) +
  stat_summary(aes(group = 1), fun = median, geom = "line",
               linewidth = 2, color = "black", linetype = "solid") +
  stat_summary(aes(group = 1), fun = median, geom = "point",
               size = 4, color = "black", shape = 18) +
  scale_color_manual(values = c("Placebo" = "grey50", "Canakinumab" = pal$teal), name = NULL) +
  scale_fill_manual(values = c("Placebo" = "grey50", "Canakinumab" = pal$teal), name = NULL) +
  annotate("text", x = 1.5, y = max(core_long$score, na.rm=TRUE) * 0.95,
           label = paste0("Paired Wilcoxon\nP = ",
                          formatC(overall_p, format = "e", digits = 1)),
           size = 3.8, color = "grey20") +
  labs(tag = "A", x = NULL, y = "Brown-core score (28 genes)",
       title = "Longitudinal contraction in AH (GSE270042)") +
  theme_jhep(13) +
  theme(plot.tag = element_text(face = "bold", size = 18),
        legend.position = "bottom")

# 5B: Hub gene direction (waterfall)
hub_overall <- long_hub %>% filter(analysis_group == "Overall")
hub_overall$gene <- factor(hub_overall$gene, levels = hub_overall$gene[order(hub_overall$logFC)])
hub_overall$direction <- ifelse(hub_overall$logFC < 0, "Down (d28 vs d0)", "Up (d28 vs d0)")

p5b <- ggplot(hub_overall, aes(x = logFC, y = gene, fill = direction)) +
  geom_col(width = 0.6, color = "white", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "grey30") +
  geom_text(aes(label = paste0("P=", sprintf("%.2f", P.Value))),
            hjust = ifelse(hub_overall$logFC < 0, 1.1, -0.1),
            size = 3.3, color = "grey30") +
  scale_fill_manual(values = c("Down (d28 vs d0)" = pal$down,
                                "Up (d28 vs d0)" = pal$up), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.3, 0.3))) +
  labs(tag = "B", x = expression(log[2]~"FC (Day 28 vs Day 0)"), y = NULL,
       title = "Hub gene changes") +
  theme_jhep(13) +
  theme(plot.tag = element_text(face = "bold", size = 18),
        legend.position = "bottom",
        axis.text.y = element_text(face = "italic"))

fig5 <- p5a + p5b + plot_layout(widths = c(1.2, 0.8))
ggsave(file.path(submit_dir, "Fig5_Longitudinal_AH.pdf"), fig5,
       width = 13, height = 5.5, dpi = 300)
cat("  Saved Fig5_Longitudinal_AH.pdf\n")


##############################################################
# FIGURE 6: ALD spectrum heterogeneity (GSE103580)
# A: Pattern distribution  B: Representative trajectories
# FIX: gene labels instead of numbers
##############################################################
cat("--- Fig 6: ALD spectrum ---\n")

ald_pattern <- read.csv(file.path(tab_dir, "ALD_spectrum_pattern.csv"))

# Pattern counts
pattern_counts <- ald_pattern %>%
  count(pattern) %>%
  mutate(
    pct = 100 * n / sum(n),
    label = paste0(n, " (", sprintf("%.0f%%", pct), ")"),
    pattern = gsub("_", " ", pattern),
    pattern = factor(pattern, levels = c("Progressive down", "Non monotone",
                                          "Cirrhosis peak", "AH peak",
                                          "Progressive up"))
  )

pattern_colors <- c(
  "Progressive up"   = pal$up,
  "AH peak"          = pal$teal,
  "Cirrhosis peak"   = pal$purple,
  "Non monotone"     = "grey65",
  "Progressive down" = pal$down
)

p6a <- ggplot(pattern_counts, aes(x = pct, y = pattern, fill = pattern)) +
  geom_col(width = 0.6, color = "white", linewidth = 0.3) +
  geom_text(aes(label = label), hjust = -0.05, size = 3.8) +
  scale_fill_manual(values = pattern_colors) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(tag = "A", x = "% of genes", y = NULL,
       title = "ALD-specific DEG trajectory classes") +
  theme_jhep(13) +
  theme(legend.position = "none",
        plot.tag = element_text(face = "bold", size = 18))

# 6B: Representative gene trajectories with GENE NAMES
# Pick known genes from the text for each pattern
rep_genes <- list(
  "Progressive_up" = c("ANXA2P2", "COL1A1", "COL3A1", "SPP1"),
  "AH_peak" = c("TXN", "S100A9", "SAA1", "LCN2"),
  "Cirrhosis_peak" = c("FNTA", "MYH11", "ACTA2"),
  "Progressive_down" = c("IDO2", "HAAO", "AADAT", "SLC16A10")
)

# Find representative genes that exist in our data
traj_df <- data.frame()
for (pat in names(rep_genes)) {
  candidates <- rep_genes[[pat]]
  available <- ald_pattern %>% filter(gene %in% candidates & pattern == pat)
  if (nrow(available) == 0) {
    # Pick top 2 genes from this pattern by variance
    available <- ald_pattern %>%
      filter(pattern == pat) %>%
      mutate(var = (ALD_Steatosis - ALD_AH)^2 + (ALD_AH - ALD_Cirrhosis)^2) %>%
      arrange(desc(var)) %>%
      slice(1:2)
  } else {
    available <- available %>% slice(1:2)
  }
  if (nrow(available) > 0) traj_df <- bind_rows(traj_df, available)
}

if (nrow(traj_df) > 0) {
  traj_long <- traj_df %>%
    select(gene, pattern, ALD_Steatosis, ALD_AH, ALD_Cirrhosis) %>%
    pivot_longer(cols = starts_with("ALD_"), names_to = "stage", values_to = "expr") %>%
    mutate(
      stage = gsub("ALD_", "", stage),
      stage = factor(stage, levels = c("Steatosis", "AH", "Cirrhosis")),
      pattern_label = gsub("_", " ", pattern),
      pattern_label = factor(pattern_label,
                             levels = c("Progressive up", "AH peak",
                                        "Cirrhosis peak", "Progressive down"))
    )

  p6b <- ggplot(traj_long, aes(x = stage, y = expr, group = gene, color = gene)) +
    facet_wrap(~pattern_label, scales = "free_y", nrow = 1) +
    geom_line(linewidth = 1) +
    geom_point(size = 2.5) +
    geom_text_repel(
      data = traj_long %>% filter(stage == "Cirrhosis"),
      aes(label = gene), size = 3.2, fontface = "italic",
      nudge_x = 0.15, direction = "y", hjust = 0,
      segment.size = 0.2, show.legend = FALSE
    ) +
    labs(tag = "B", x = NULL, y = "Mean expression",
         title = "Representative gene trajectories") +
    theme_jhep(12) +
    theme(
      plot.tag = element_text(face = "bold", size = 18),
      legend.position = "none",
      axis.text.x = element_text(angle = 30, hjust = 1)
    )
} else {
  p6b <- ggplot() + theme_void()
}

fig6 <- p6a / p6b + plot_layout(heights = c(0.4, 0.6))
ggsave(file.path(submit_dir, "Fig6_ALD_Spectrum.pdf"), fig6,
       width = 13, height = 8, dpi = 300)
cat("  Saved Fig6_ALD_Spectrum.pdf\n")


##############################################################
# FIGURE 7: Computational orthogonal validation
# A: Matrisome overlap  B: STRING hub network enrichment
##############################################################
cat("--- Fig 7: Orthogonal validation ---\n")

# 7A: Matrisome overlap bar
matrisome_data <- data.frame(
  category = c("Core matrisome\n(glycoproteins, collagens,\nproteoglycans)",
                "All matrisome\n(core + associated)"),
  n_overlap = c(36, 63),
  fold_enrichment = c(6.86, 4.57),
  p_value = c(5.1e-20, 3.1e-24),
  total = c(274, 1028)
)

p7a <- ggplot(matrisome_data, aes(x = category, y = fold_enrichment)) +
  geom_col(fill = pal$brown, width = 0.5, color = "white", linewidth = 0.3) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey50") +
  geom_text(aes(label = paste0(n_overlap, " genes\nP = ",
                                formatC(p_value, format = "e", digits = 1))),
            vjust = -0.3, size = 3.8, color = "grey20") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(tag = "A", x = NULL, y = "Fold enrichment (Fisher's exact)",
       title = "Brown module \u00D7 Naba matrisome") +
  theme_jhep(13) +
  theme(plot.tag = element_text(face = "bold", size = 18))

# 7B: STRING enrichment terms
string_terms <- data.frame(
  term = c("Collagen-containing\nextracellular matrix",
           "Extracellular matrix\n(UniProt)",
           "Elastic fibre formation\n(Reactome)",
           "ECM organization\n(Reactome)"),
  fdr = c(4.3e-4, 5.9e-4, 4.8e-4, 0.037),
  category = c("GO:CC", "UniProt", "Reactome", "Reactome")
)
string_terms$neg_log_fdr <- -log10(string_terms$fdr)
string_terms$term <- factor(string_terms$term,
                            levels = rev(string_terms$term))

p7b <- ggplot(string_terms, aes(x = neg_log_fdr, y = term)) +
  geom_col(aes(fill = category), width = 0.55, color = "white", linewidth = 0.3) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  geom_text(aes(label = paste0("FDR = ", formatC(fdr, format = "e", digits = 1))),
            hjust = -0.05, size = 3.5, color = "grey30") +
  scale_fill_manual(values = c("GO:CC" = pal$brown, "UniProt" = pal$orange,
                                "Reactome" = pal$green), name = "Source") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.35))) +
  labs(tag = "B", x = expression(-log[10]~"FDR"),  y = NULL,
       title = "STRING hub-gene network enrichment") +
  theme_jhep(13) +
  theme(plot.tag = element_text(face = "bold", size = 18),
        legend.position = "bottom")

# 7C: HPA cell-type expression (hub genes)
hpa_data <- data.frame(
  gene = rep(c("AQP1", "LTBP2", "EFEMP1"), each = 3),
  cell_type = rep(c("Cholangiocytes", "HSC / Stellate", "Endothelial"), 3),
  nCPM = c(372.7, 25.8, 240.4,    # AQP1
           3.2, 83.9, 5.1,         # LTBP2
           8.3, 393.7, 12.5)       # EFEMP1
)
hpa_data$gene <- factor(hpa_data$gene, levels = c("AQP1", "LTBP2", "EFEMP1"))

p7c <- ggplot(hpa_data, aes(x = gene, y = nCPM, fill = cell_type)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6,
           color = "white", linewidth = 0.3) +
  scale_fill_manual(values = c("Cholangiocytes" = pal$down,
                                "HSC / Stellate" = pal$brown,
                                "Endothelial" = pal$teal),
                    name = "Cell type (HPA)") +
  labs(tag = "C", x = NULL, y = "nCPM (HPA single-cell RNA)",
       title = "HPA liver cell-type expression") +
  theme_jhep(13) +
  theme(plot.tag = element_text(face = "bold", size = 18),
        legend.position = "bottom",
        axis.text.x = element_text(face = "italic", size = 13))

fig7 <- (p7a | p7b) / p7c + plot_layout(heights = c(1, 0.8))
ggsave(file.path(submit_dir, "Fig7_Orthogonal_Validation.pdf"), fig7,
       width = 14, height = 9, dpi = 300)
cat("  Saved Fig7_Orthogonal_Validation.pdf\n")


##############################################################
# DONE
##############################################################
cat("\n=== All 7 JHEP main figures saved to submission directory ===\n")
cat("Files:\n")
cat("  Fig1_DEG_Landscape.pdf\n")
cat("  Fig2_Module_Preservation_Dual.pdf\n")
cat("  Fig3_Fibrosis_Robustness.pdf\n")
cat("  Fig4A_CellType_Correlation.pdf  (+  existing Fig6_scRNA panels)\n")
cat("  Fig5_Longitudinal_AH.pdf\n")
cat("  Fig6_ALD_Spectrum.pdf\n")
cat("  Fig7_Orthogonal_Validation.pdf\n")
