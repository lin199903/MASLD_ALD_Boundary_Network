##############################################################
# MASLD-ALD Study �?JHEP Figures v4.0
# Professional publication-quality figures
# Uses config_jhep_v2.R (theme_pub, pal, save_plot)
#
# Generates 7 main figures + Graphical Abstract:
#   Fig 1: Cross-disease DEG landscape (Venn + Volcano + Bar)
#   Fig 2: Module preservation (dual panel)
#   Fig 3: Longitudinal AH contraction (GSE270042)
#   Fig 4: Cell-type anchoring (correlation + scRNA heatmap)
#   Fig 5: Fibrosis robustness (GSE240729)
#   Fig 6: ALD spectrum heterogeneity (GSE103580)
#   Fig 7: Selective downstream convergence (conceptual)
#   GA:    Graphical Abstract
##############################################################

source("MASLD_ALD/scripts/config_jhep_v2.R")

suppressMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(ggrepel)
  library(ggVennDiagram)
  library(forcats)
  library(ggridges)
})

out_dir    <- "MASLD_ALD/output/data"
tab_dir    <- "MASLD_ALD/output/tables"
fig_dir    <- "MASLD_ALD/output/figures"
submit_dir <- "MASLD_ALD/manuscript/submit_JHEP_Elsevier/figures"
dir.create(submit_dir, recursive = TRUE, showWarnings = FALSE)

deg_res <- readRDS(file.path(out_dir, "DEG_results.rds"))

cat("=== Starting JHEP figures v4.0 (publication-grade) ===\n\n")

##############################################################
# FIGURE 1: Cross-disease DEG landscape
# A: Venn  B: Volcano (MASLD, hub genes labelled)  C: Bar
##############################################################
cat("--- Fig 1: DEG landscape ---\n")

# --- 1A: Venn ---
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
  scale_fill_gradient(low = "#DDEEFF", high = pal$blue) +
  scale_color_manual(values = c(pal$blue, pal$red)) +
  labs(tag = "A") +
  theme(
    legend.position = "none",
    plot.tag = element_text(face = "bold", size = TAG_SIZE),
    plot.margin = margin(5, 15, 5, 5)
  )

# --- 1B: Volcano (hub genes labelled) ---
shared_genes <- deg_res$shared_fc$gene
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

  label_df <- vdf %>%
    filter(is_hub | (category %in% c("Shared Up", "Shared Down") &
                       rank(adj.P.Val, ties.method = "first") <= 5))

  col_map <- c(
    "NS"          = pal$ns,
    "Shared Up"   = pal$shared_up,
    "Shared Down" = pal$shared_down,
    "MASLD Up"    = pal$masld_up,
    "MASLD Down"  = pal$masld_down
  )

  p1b <- ggplot(vdf, aes(logFC, neglog10p, color = category)) +
    geom_point(size = 1.0, alpha = 0.35) +
    geom_point(data = filter(vdf, category %in% c("Shared Up", "Shared Down")),
               size = 1.5, alpha = 0.7) +
    geom_point(data = filter(vdf, is_hub),
               size = 2.5, alpha = 1, shape = 17) +
    geom_label_repel(
      data = label_df, aes(label = gene),
      size = LABEL_SIZE, max.overlaps = 25, show.legend = FALSE,
      label.padding = unit(0.15, "lines"), segment.size = 0.3,
      fontface = "italic", fill = alpha("white", 0.88)
    ) +
    scale_color_manual(values = col_map, name = NULL) +
    geom_vline(xintercept = c(-log2(1.2), log2(1.2)),
               linetype = "dashed", color = "grey60", linewidth = 0.4) +
    geom_hline(yintercept = -log10(0.05),
               linetype = "dashed", color = "grey60", linewidth = 0.4) +
    labs(tag = "B",
         x = expression(log[2]~"Fold Change"),
         y = expression(-log[10]~"FDR")) +
    theme_pub(12) +
    theme(legend.position = "bottom") +
    guides(color = guide_legend(nrow = 2, override.aes = list(size = 2.5, alpha = 1)))
} else {
  p1b <- ggplot() + annotate("text", x = 0.5, y = 0.5,
           label = "Volcano requires\ndeg_res$masld$full") +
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
  geom_col(width = 0.5, color = "white", linewidth = 0.5) +
  geom_text(aes(label = label), position = position_stack(vjust = 0.5),
            size = LABEL_SIZE, lineheight = 0.9) +
  scale_fill_manual(
    values = c("Concordant Up" = pal$red, "Concordant Down" = pal$blue,
               "Discordant" = pal$grey), name = NULL
  ) +
  labs(tag = "C",
       subtitle = paste0("n = ", format(shared_total, big.mark = ","),
                         ";  concordant ", sprintf("%.1f%%", concordant_pct)),
       x = NULL, y = "Number of genes") +
  theme_pub(12) +
  theme(legend.position = "bottom",
        panel.grid.major.x = element_blank())

fig1 <- p1a + p1b + p1c + plot_layout(widths = c(1, 1.4, 0.6))
save_plot(file.path(submit_dir, "Fig1_DEG_Landscape"), fig1,
          width = 16, height = 6.5)


##############################################################
# FIGURE 2: Module preservation �?dual-panel comparison
##############################################################
cat("--- Fig 2: Module preservation (dual) ---\n")

disc_df <- read.csv(file.path(out_dir, "module_preservation_summary.csv"))
sp_df   <- read.csv(file.path(tab_dir, "GSE142530_sameplatform_preservation_summary.csv"))

disc_df$cohort <- "Discovery: GSE28619\n(cross-platform)"
sp_df$cohort   <- "Same-platform: GSE142530\n(RNA-seq \u2192 RNA-seq)"

pres_both <- bind_rows(disc_df, sp_df) %>%
  mutate(
    module = factor(module, levels = rev(c("brown", "red", "turquoise", "blue",
                                            "green", "yellow", "black"))),
    is_brown = module == "brown"
  )

p2 <- ggplot(pres_both, aes(x = Zsummary, y = module)) +
  facet_wrap(~cohort, ncol = 2, scales = "free_x") +
  geom_segment(aes(x = 0, xend = Zsummary, y = module, yend = module),
               linewidth = 0.8, color = "grey75") +
  geom_point(aes(fill = is_brown), shape = 21, size = 5,
             color = pal$black, stroke = 0.5) +
  geom_vline(xintercept = 2, linetype = "dashed",
             color = pal$gold, linewidth = 0.6) +
  geom_vline(xintercept = 10, linetype = "dashed",
             color = pal$green, linewidth = 0.6) +
  geom_text(
    data = pres_both %>% filter(is_brown),
    aes(label = paste0("Z = ", sprintf("%.1f", Zsummary))),
    nudge_x = 0.5, size = 4, fontface = "bold",
    color = pal$brown, hjust = 0
  ) +
  scale_fill_manual(values = c("TRUE" = pal$brown, "FALSE" = "grey60")) +
  scale_x_continuous(limits = c(-0.5, NA), expand = expansion(mult = c(0, 0.15))) +
  labs(x = "Z-summary preservation score", y = "MASLD-derived module") +
  theme_pub(13) +
  theme(legend.position = "none")

save_plot(file.path(submit_dir, "Fig2_Module_Preservation_Dual"), p2,
          width = 13, height = 5.5)


##############################################################
# FIGURE 3: Longitudinal AH contraction (GSE270042)
# A: Paired slopegraph (d0 �?d28)  B: Hub gene direction
##############################################################
cat("--- Fig 3: Longitudinal AH contraction ---\n")

long_scores  <- read.csv(file.path(tab_dir, "GSE270042_longitudinal_brown_scores_by_patient.csv"))
long_summary <- read.csv(file.path(tab_dir, "GSE270042_longitudinal_score_summary.csv"))
long_hub     <- read.csv(file.path(tab_dir, "GSE270042_longitudinal_hub_summary.csv"))

# 3A: Paired slopegraph �?shared brown core (28 genes)
core_dat <- long_scores %>% filter(signature == "Shared brown core (28 genes)")

core_long <- core_dat %>%
  select(patient_id, treatment, d0, d28) %>%
  pivot_longer(cols = c(d0, d28), names_to = "timepoint", values_to = "score") %>%
  mutate(timepoint = factor(timepoint, levels = c("d0", "d28"),
                            labels = c("Day 0", "Day 28")))

overall_p <- long_summary %>%
  filter(signature == "Shared brown core (28 genes)" & analysis_group == "Overall") %>%
  pull(p_value)

p3a <- ggplot(core_long, aes(x = timepoint, y = score, group = patient_id)) +
  geom_line(aes(color = treatment), alpha = 0.4, linewidth = 0.5) +
  geom_point(aes(fill = treatment), shape = 21, size = PT_SIZE, alpha = PT_ALPHA,
             color = "white", stroke = 0.4) +
  stat_summary(aes(group = 1), fun = median, geom = "line",
               linewidth = 1.8, color = pal$black, linetype = "solid") +
  stat_summary(aes(group = 1), fun = median, geom = "point",
               size = 3.5, color = pal$black, shape = 18) +
  scale_color_manual(values = c("Placebo" = pal$grey, "Canakinumab" = pal$cyan), name = NULL) +
  scale_fill_manual(values = c("Placebo" = pal$grey, "Canakinumab" = pal$cyan), name = NULL) +
  annotate("text", x = 1.5, y = max(core_long$score, na.rm = TRUE) * 0.95,
           label = paste0("Paired Wilcoxon\nP = ",
                          formatC(overall_p, format = "e", digits = 1)),
           size = 3.8, color = "grey30") +
  labs(tag = "A", x = NULL, y = "Brown-core score (28 genes)",
       title = "Longitudinal contraction in AH (GSE270042)") +
  theme_pub(12) +
  theme(legend.position = "bottom",
        panel.grid.major.x = element_blank())

# 3B: Hub gene direction (waterfall)
hub_overall <- long_hub %>% filter(analysis_group == "Overall")
hub_overall$gene <- factor(hub_overall$gene, levels = hub_overall$gene[order(hub_overall$logFC)])
hub_overall$direction <- ifelse(hub_overall$logFC < 0, "Down (d28 vs d0)", "Up (d28 vs d0)")

p3b <- ggplot(hub_overall, aes(x = logFC, y = gene, fill = direction)) +
  geom_col(width = 0.55, color = "white", linewidth = 0.4) +
  geom_vline(xintercept = 0, color = "grey40") +
  geom_text(aes(label = paste0("P = ", sprintf("%.2f", P.Value))),
            hjust = ifelse(hub_overall$logFC < 0, 1.1, -0.1),
            size = LABEL_SIZE, color = "grey30") +
  scale_fill_manual(values = c("Down (d28 vs d0)" = pal$blue,
                                "Up (d28 vs d0)" = pal$red), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.3, 0.3))) +
  labs(tag = "B", x = expression(log[2]~"FC (Day 28 vs Day 0)"), y = NULL,
       title = "Hub gene changes") +
  theme_pub(12) +
  theme(legend.position = "bottom",
        axis.text.y = element_text(face = "italic"))

fig3 <- p3a + p3b + plot_layout(widths = c(1.2, 0.8))
save_plot(file.path(submit_dir, "Fig5_Longitudinal_AH"), fig3,
          width = 13, height = 5.5)


##############################################################
# FIGURE 4: Cell-type anchoring
# A: Module–cell type correlation bubble  B: scRNA anchoring
##############################################################
cat("--- Fig 4: Cell-type anchoring ---\n")

ct_corr_raw <- read.csv(file.path(out_dir, "celltype_ME_correlation.csv"))

# Handle matrix format: rows = cell types, cols = ME modules
if (nrow(ct_corr_raw) > 0) {
  # First column is cell_type (may be unnamed or "X")
  ct_names <- ct_corr_raw[[1]]
  ct_mat   <- ct_corr_raw[, -1, drop = FALSE]

  ct_corr <- data.frame()
  for (j in seq_len(ncol(ct_mat))) {
    ct_corr <- rbind(ct_corr, data.frame(
      cell_type = ct_names,
      module    = gsub("^ME", "", names(ct_mat)[j]),
      r         = ct_mat[[j]],
      stringsAsFactors = FALSE
    ))
  }

  ct_corr$sig <- ifelse(!is.na(ct_corr$r) & abs(ct_corr$r) >= 0.35,
                        sprintf("%.2f", ct_corr$r), "")
  ct_corr$cell_type <- gsub("_", " ", ct_corr$cell_type)

  p4a <- ggplot(ct_corr, aes(x = module, y = cell_type)) +
    geom_point(aes(size = abs(r), fill = r), shape = 21,
               color = "grey40", stroke = 0.4) +
    geom_text(aes(label = sig), size = 3, color = "grey20") +
    scale_fill_gradient2(low = pal$blue, mid = "white", high = pal$red,
                         midpoint = 0, limits = c(-1, 1), name = "Pearson r") +
    scale_size_continuous(range = c(1.5, 11), name = "|r|") +
    labs(tag = "A", x = "MASLD module", y = NULL,
         title = "Module\u2013cell type correlation") +
    theme_pub(12) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1),
          legend.position = "right",
          panel.grid.major = element_blank())
} else {
  p4a <- ggplot() + annotate("text", x = .5, y = .5, label = "ct_corr data missing") +
    theme_void()
}

ggsave(file.path(submit_dir, "Fig_CellDeconv_ME_Corr.pdf"), p4a,
       width = 8.4, height = 5.5, device = cairo_pdf)
ggsave(file.path(submit_dir, "Fig_CellDeconv_ME_Corr.png"), p4a,
       width = 8.4, height = 5.5, dpi = PLOT_DPI)
cat("  Saved Fig_CellDeconv_ME_Corr.pdf + .png\n")

# Fig 4B: scRNA anchoring (regenerate from saved data)
sc_file <- file.path(out_dir, "external/GSE202379/sc_anchor_pseudobulk_results.rds")
if (file.exists(sc_file)) {
  sc_res <- readRDS(sc_file)

  # Panel B1: Brown-score across cell states
  if (!is.null(sc_res$cell_state_scores)) {
    css <- sc_res$cell_state_scores
    if ("cell_state" %in% names(css) && "brown_score" %in% names(css)) {
      css$cell_state <- reorder(css$cell_state, css$brown_score, FUN = median)
      p4b1 <- ggplot(css, aes(x = cell_state, y = brown_score)) +
        geom_boxplot(width = BOX_WIDTH, fill = alpha(pal$brown, 0.3),
                     color = pal$brown, outlier.shape = NA) +
        geom_jitter(width = 0.15, size = 1.2, alpha = 0.4, color = pal$brown) +
        coord_flip() +
        labs(tag = "B", x = NULL, y = "Brown-module score",
             title = "scRNA cell-state anchoring (GSE202379)") +
        theme_pub(11)
    } else {
      p4b1 <- NULL
    }
  } else {
    p4b1 <- NULL
  }

  # Panel B2: Hub gene heatmap across cell types
  if (!is.null(sc_res$hub_heatmap_data)) {
    hm <- sc_res$hub_heatmap_data
    if (all(c("gene", "cell_type", "mean_expr") %in% names(hm))) {
      p4b2 <- ggplot(hm, aes(x = cell_type, y = gene, fill = mean_expr)) +
        geom_tile(color = "white", linewidth = 0.5) +
        scale_fill_gradient2(low = pal$blue, mid = "white", high = pal$red,
                             midpoint = 0, name = "Scaled\nexpr") +
        labs(tag = "C", x = NULL, y = NULL,
             title = "Hub gene expression by cell type") +
        theme_pub(10) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
              axis.text.y = element_text(face = "italic"))
    } else {
      p4b2 <- NULL
    }
  } else {
    p4b2 <- NULL
  }

  if (!is.null(p4b1) && !is.null(p4b2)) {
    fig4b <- p4b1 / p4b2
    save_plot(file.path(submit_dir, "Fig6_scRNA_Anchoring_GSE202379"), fig4b,
              width = 9, height = 8)
  } else if (!is.null(p4b1)) {
    save_plot(file.path(submit_dir, "Fig6_scRNA_Anchoring_GSE202379"), p4b1,
              width = 8, height = 5)
  } else {
    cat("  Note: scRNA panel data unavailable �?using existing Fig6_scRNA file\n")
  }
} else {
  cat("  Note: GSE202379 RDS not found �?using existing Fig6_scRNA file\n")
}


##############################################################
# FIGURE 5: Fibrosis robustness (GSE240729)
# A: Ridgeplot  B: Signature trends  C: Hub-gene forest
##############################################################
cat("--- Fig 5: Fibrosis robustness ---\n")

sig_scores <- read.csv(file.path(out_dir, "external/GSE240729/GSE240729_signature_scores.csv"))
hub_dir    <- read.csv(file.path(tab_dir, "GSE240729_hub_directionality.csv"))

sc_merged <- sig_scores
# Harmonize column names
if ("brown_score" %in% names(sc_merged)) names(sc_merged)[names(sc_merged) == "brown_score"] <- "brown_module"
if ("shared_score" %in% names(sc_merged)) names(sc_merged)[names(sc_merged) == "shared_score"] <- "shared_DEG"
if ("masld_metabolic_score" %in% names(sc_merged)) names(sc_merged)[names(sc_merged) == "masld_metabolic_score"] <- "MASLD_metabolic"
if ("ah_weighted_immune_score" %in% names(sc_merged)) names(sc_merged)[names(sc_merged) == "ah_weighted_immune_score"] <- "AH_immune"
if ("fib_stage" %in% names(sc_merged) && !"fibrosis_stage" %in% names(sc_merged)) {
  names(sc_merged)[names(sc_merged) == "fib_stage"] <- "fibrosis_stage"
}

sc_merged$fibrosis_stage <- factor(sc_merged$fibrosis_stage,
                                    levels = c("F0", "F1", "F2", "F3", "F4"))

# 5A: Brown module score ridgeplot
p5a <- ggplot(sc_merged, aes(x = brown_module, y = fibrosis_stage, fill = fibrosis_stage)) +
  geom_density_ridges(scale = 1.2, alpha = 0.75, color = "white", linewidth = 0.4) +
  annotate("text", x = Inf, y = 0.6,
           label = expression(rho == 0.66~~italic(P) == 1.2 %*% 10^-9),
           hjust = 1.1, size = 3.8, color = "grey30") +
  scale_fill_manual(values = pal$fib) +
  labs(tag = "A", x = "Score (z-mean)", y = NULL,
       title = "Brown-module score (GSE240729)") +
  theme_pub(12) +
  theme(legend.position = "none")

# 5B: Signature trends
sig_names  <- c("brown_module", "shared_DEG", "MASLD_metabolic", "AH_immune")
sig_labels <- c("Brown module", "Shared DEG set", "MASLD-enriched\nmetabolic", "AH-weighted\nimmune")
avail_sigs <- sig_names[sig_names %in% names(sc_merged)]

if (length(avail_sigs) >= 2 && "fibrosis_stage" %in% names(sc_merged)) {
  avail_labels <- sig_labels[sig_names %in% avail_sigs]
  trend_df <- sc_merged %>%
    select(fibrosis_stage, all_of(avail_sigs)) %>%
    pivot_longer(-fibrosis_stage, names_to = "signature", values_to = "score") %>%
    group_by(fibrosis_stage, signature) %>%
    summarise(median_score = median(score, na.rm = TRUE), .groups = "drop") %>%
    mutate(signature = factor(signature, levels = avail_sigs, labels = avail_labels))

  trend_colors <- c(pal$brown, pal$black, pal$cyan, pal$red)
  names(trend_colors) <- sig_labels[1:length(avail_sigs)]

  p5b <- ggplot(trend_df, aes(fibrosis_stage, median_score, color = signature, group = signature)) +
    geom_line(linewidth = 1.0) +
    geom_point(size = PT_SIZE) +
    scale_color_manual(values = trend_colors, name = NULL) +
    labs(tag = "B", x = "Fibrosis stage", y = "Median score",
         title = "Signature trends") +
    theme_pub(12) +
    theme(legend.position = "bottom",
          legend.text = element_text(size = 9))
} else {
  p5b <- ggplot() + annotate("text", x = .5, y = .5, label = "Sig scores N/A") + theme_void()
}

# 5C: Hub-gene directionality forest
if (nrow(hub_dir) > 0) {
  if (!"gene" %in% names(hub_dir)) names(hub_dir)[1] <- "gene"
  rho_col <- grep("^rho$|spearman|correlation", names(hub_dir), ignore.case = TRUE, value = TRUE)
  fdr_col <- grep("^p_adj$|fdr|adj.*p|q_value|padj", names(hub_dir), ignore.case = TRUE, value = TRUE)

  if (length(rho_col) > 0 && length(fdr_col) > 0) {
    hub_dir$rho_val <- hub_dir[[rho_col[1]]]
    hub_dir$fdr     <- hub_dir[[fdr_col[1]]]
    hub_dir$rho     <- hub_dir$rho_val
    hub_dir$gene    <- factor(hub_dir$gene, levels = hub_dir$gene[order(hub_dir$rho)])
    hub_dir$fdr_label <- paste0("q = ", formatC(hub_dir$fdr, format = "e", digits = 1))

    p5c <- ggplot(hub_dir, aes(x = rho, y = gene)) +
      geom_segment(aes(x = 0, xend = rho, y = gene, yend = gene),
                   color = "grey70", linewidth = 0.6) +
      geom_point(aes(color = rho > 0), size = 3.5, shape = 18) +
      geom_text(aes(label = fdr_label), hjust = -0.1, size = 3.2, color = "grey30") +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
      scale_color_manual(values = c("TRUE" = pal$brown, "FALSE" = pal$red)) +
      scale_x_continuous(expand = expansion(mult = c(0.05, 0.35))) +
      labs(tag = "C", x = expression("Spearman " * rho), y = NULL,
           title = "Hub-gene directionality") +
      theme_pub(12) +
      theme(legend.position = "none",
            axis.text.y = element_text(face = "italic"))
  } else {
    p5c <- ggplot() + theme_void()
  }
} else {
  p5c <- ggplot() + theme_void()
}

fig5 <- p5a + p5b + p5c + plot_layout(widths = c(1, 1, 0.9))
save_plot(file.path(submit_dir, "Fig3_Fibrosis_Robustness"), fig5,
          width = 16, height = 5.5)


##############################################################
# FIGURE 6: ALD spectrum heterogeneity (GSE103580)
# A: Pattern distribution  B: Representative trajectories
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
  "Progressive up"   = pal$red,
  "AH peak"          = pal$cyan,
  "Cirrhosis peak"   = pal$purple,
  "Non monotone"     = pal$grey,
  "Progressive down" = pal$blue
)

p6a <- ggplot(pattern_counts, aes(x = pct, y = pattern, fill = pattern)) +
  geom_col(width = 0.55, color = "white", linewidth = 0.4) +
  geom_text(aes(label = label), hjust = -0.05, size = LABEL_SIZE) +
  scale_fill_manual(values = pattern_colors) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(tag = "A", x = "% of genes", y = NULL,
       title = "ALD-specific DEG trajectory classes") +
  theme_pub(12) +
  theme(legend.position = "none",
        panel.grid.major.y = element_blank())

# 6B: Representative gene trajectories
rep_genes <- list(
  "Progressive_up"   = c("ANXA2P2", "COL1A1", "COL3A1", "SPP1"),
  "AH_peak"          = c("TXN", "S100A9", "SAA1", "LCN2"),
  "Cirrhosis_peak"   = c("FNTA", "MYH11", "ACTA2"),
  "Progressive_down" = c("IDO2", "HAAO", "AADAT", "SLC16A10")
)

traj_df <- data.frame()
for (pat in names(rep_genes)) {
  candidates <- rep_genes[[pat]]
  available <- ald_pattern %>% filter(gene %in% candidates & pattern == pat)
  if (nrow(available) == 0) {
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
    geom_line(linewidth = 0.9) +
    geom_point(size = PT_SIZE) +
    geom_text_repel(
      data = traj_long %>% filter(stage == "Cirrhosis"),
      aes(label = gene), size = 3.2, fontface = "italic",
      nudge_x = 0.2, direction = "y", hjust = 0,
      segment.size = 0.2, show.legend = FALSE
    ) +
    labs(tag = "B", x = NULL, y = "Mean expression",
         title = "Representative gene trajectories") +
    theme_pub(11) +
    theme(legend.position = "none",
          axis.text.x = element_text(angle = 30, hjust = 1))
} else {
  p6b <- ggplot() + theme_void()
}

fig6 <- p6a / p6b + plot_layout(heights = c(0.4, 0.6))
save_plot(file.path(submit_dir, "Fig6_ALD_Spectrum"), fig6,
          width = 13, height = 8)


##############################################################
# FIGURE 7: Selective Downstream Convergence �?Conceptual
# (Schematic �?manual ggplot2 annotation)
##############################################################
cat("--- Fig 7: Conceptual schematic ---\n")

# Professional colour scheme
col_masld      <- "#3C5488"      # deep blue
col_ald        <- "#E64B35"      # muted red
col_center     <- "#8C510A"      # brown
col_center_bg  <- "#FFF8E7"      # very light amber
col_bottom     <- "#666666"      # neutral grey
col_arrow      <- "#333333"      # near-black

p7 <- ggplot() +
  coord_cartesian(xlim = c(0, 10), ylim = c(0, 10), expand = FALSE) +
  theme_void() +
  theme(
    plot.background  = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.margin      = margin(12, 12, 12, 12, "pt")
  )

# ── TOP: MASLD box (left) ──
masld_x <- c(0.4, 4.6)
masld_y <- c(7.6, 9.7)

p7 <- p7 +
  geom_rect(aes(xmin = masld_x[1], xmax = masld_x[2],
                ymin = masld_y[1], ymax = masld_y[2]),
            fill = alpha(col_masld, 0.08), colour = col_masld,
            linewidth = 0.8, linetype = "solid") +
  annotate("text", x = mean(masld_x), y = 9.35,
           label = "MASLD-specific programs",
           fontface = "bold", size = 4.5, colour = col_masld) +
  annotate("text", x = mean(masld_x), y = 8.85,
           label = "Metabolism  |  Insulin signaling\nUbiquitin proteolysis",
           size = 3.3, colour = "grey25", lineheight = 0.9) +
  annotate("text", x = mean(masld_x), y = 8.15,
           label = "5 / 7 modules NOT preserved (Z \u2264 2)",
           size = 2.8, colour = "grey50", fontface = "italic")

# ── TOP: ALD box (right) ──
ald_x <- c(5.4, 9.6)
ald_y <- c(7.6, 9.7)

p7 <- p7 +
  geom_rect(aes(xmin = ald_x[1], xmax = ald_x[2],
                ymin = ald_y[1], ymax = ald_y[2]),
            fill = alpha(col_ald, 0.08), colour = col_ald,
            linewidth = 0.8, linetype = "solid") +
  annotate("text", x = mean(ald_x), y = 9.35,
           label = "AH-dominant ALD-specific programs",
           fontface = "bold", size = 4.5, colour = col_ald) +
  annotate("text", x = mean(ald_x), y = 8.85,
           label = "Tryptophan metabolism\nImmune hubs (TYROBP, HCK)",
           size = 3.3, colour = "grey25", lineheight = 0.9) +
  annotate("text", x = mean(ald_x), y = 8.15,
           label = "Stage-heterogeneous across ALD spectrum",
           size = 2.8, colour = "grey50", fontface = "italic")

# ── ARROWS converging ──
arrow_spec <- arrow(length = unit(0.2, "cm"), type = "closed")

p7 <- p7 +
  geom_segment(aes(x = mean(masld_x), y = masld_y[1] - 0.08,
                   xend = 4.3, yend = 6.92),
               colour = col_arrow, linewidth = 1.0, arrow = arrow_spec) +
  geom_segment(aes(x = mean(ald_x), y = ald_y[1] - 0.08,
                   xend = 5.7, yend = 6.92),
               colour = col_arrow, linewidth = 1.0, arrow = arrow_spec) +
  annotate("text", x = 5.0, y = 7.35,
           label = "Selective downstream convergence",
           size = 3.5, colour = col_arrow, fontface = "bold.italic")

# ── MIDDLE: Central fibrosis / ECM box ──
ctr_x <- c(1.5, 8.5)
ctr_y <- c(4.0, 6.85)

p7 <- p7 +
  # Glow effect
  geom_rect(aes(xmin = ctr_x[1] - 0.15, xmax = ctr_x[2] + 0.15,
                ymin = ctr_y[1] - 0.12, ymax = ctr_y[2] + 0.12),
            fill = alpha(col_center, 0.06), colour = NA) +
  # Main box
  geom_rect(aes(xmin = ctr_x[1], xmax = ctr_x[2],
                ymin = ctr_y[1], ymax = ctr_y[2]),
            fill = col_center_bg, colour = col_center,
            linewidth = 1.2) +
  annotate("text", x = 5.0, y = 6.50,
           label = "Shared fibrosis / ECM remodeling effector layer",
           fontface = "bold", size = 4.8, colour = "#6B4D1A") +
  annotate("text", x = 5.0, y = 5.95,
           label = "Brown module (479 genes)  \u2022  28-gene shared core subset",
           size = 3.5, colour = "grey25") +
  annotate("text", x = 5.0, y = 5.45,
           label = "Cross-platform Z = 8.9   |   Same-platform Z = 17.4",
           size = 3.2, colour = "grey40") +
  annotate("text", x = 5.0, y = 4.90,
           label = "Hub genes:   AQP1  \u00B7  LTBP2  \u00B7  EFEMP1",
           size = 3.8, colour = "#6B4D1A", fontface = "bold") +
  annotate("text", x = 5.0, y = 4.40,
           label = "Stromal\u2013ductular niche  (HSC r = 0.79,  Cholangiocyte r = 0.85)",
           size = 3.0, colour = "grey45", fontface = "italic")

# ── ARROW down to bottom ──
p7 <- p7 +
  geom_segment(aes(x = 5.0, y = ctr_y[1] - 0.08,
                   xend = 5.0, yend = 3.08),
               colour = col_arrow, linewidth = 1.0, arrow = arrow_spec)

# ── BOTTOM: Interpretation framework ──
bot_x <- c(1.8, 8.2)
bot_y <- c(1.3, 3.0)

p7 <- p7 +
  geom_rect(aes(xmin = bot_x[1], xmax = bot_x[2],
                ymin = bot_y[1], ymax = bot_y[2]),
            fill = alpha(col_bottom, 0.05), colour = col_bottom,
            linewidth = 0.7, linetype = "dashed") +
  annotate("text", x = 5.0, y = 2.50,
           label = "Fibrosis-prioritised interpretation framework",
           fontface = "bold", size = 4.2, colour = "grey25") +
  annotate("text", x = 5.0, y = 1.85,
           label = "Hypothesis-generating anchor, not a direct MetALD molecular definition",
           size = 2.8, colour = "grey50", fontface = "italic")

# ── Side axis labels ──
p7 <- p7 +
  annotate("text", x = 0.15, y = mean(c(masld_y[1], ctr_y[2])),
           label = "Divergent", angle = 90,
           size = 2.8, colour = "grey55", fontface = "italic") +
  annotate("text", x = 0.15, y = mean(c(ctr_y[1], bot_y[2])),
           label = "Convergent", angle = 90,
           size = 2.8, colour = "grey55", fontface = "italic")

save_plot(file.path(submit_dir, "Fig8_Selective_Convergence"), p7,
          width = 10, height = 7)


##############################################################
# GRAPHICAL ABSTRACT
##############################################################
cat("--- Graphical Abstract ---\n")

ga <- ggplot() +
  coord_cartesian(xlim = c(0, 12), ylim = c(0, 8), expand = FALSE) +
  theme_void() +
  theme(
    plot.background  = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.margin      = margin(10, 10, 10, 10)
  )

# Left panel: Study design
ga <- ga +
  # MASLD cohort box
  geom_rect(aes(xmin = 0.3, xmax = 3.0, ymin = 5.5, ymax = 7.5),
            fill = alpha(col_masld, 0.1), colour = col_masld, linewidth = 0.6) +
  annotate("text", x = 1.65, y = 7.1, label = "MASLD\n(GSE135251)",
           fontface = "bold", size = 3.5, colour = col_masld, lineheight = 0.85) +
  annotate("text", x = 1.65, y = 6.1, label = "n = 216\nF0\u2013F4",
           size = 2.8, colour = "grey35", lineheight = 0.85) +

  # ALD cohort box
  geom_rect(aes(xmin = 0.3, xmax = 3.0, ymin = 0.5, ymax = 2.5),
            fill = alpha(col_ald, 0.1), colour = col_ald, linewidth = 0.6) +
  annotate("text", x = 1.65, y = 2.1, label = "AH-dominant ALD\n(GSE28619)",
           fontface = "bold", size = 3.5, colour = col_ald, lineheight = 0.85) +
  annotate("text", x = 1.65, y = 1.1, label = "n = 22\nAcute hepatitis",
           size = 2.8, colour = "grey35", lineheight = 0.85) +

  # Arrows converging to center
  geom_segment(aes(x = 3.1, y = 6.5, xend = 4.3, yend = 4.5),
               colour = col_arrow, linewidth = 0.8,
               arrow = arrow(length = unit(0.15, "cm"), type = "closed")) +
  geom_segment(aes(x = 3.1, y = 1.5, xend = 4.3, yend = 3.5),
               colour = col_arrow, linewidth = 0.8,
               arrow = arrow(length = unit(0.15, "cm"), type = "closed"))

# Center panel: Key finding
ga <- ga +
  geom_rect(aes(xmin = 4.2, xmax = 7.8, ymin = 2.8, ymax = 5.2),
            fill = col_center_bg, colour = col_center, linewidth = 1.0) +
  annotate("text", x = 6.0, y = 4.7, label = "Brown module",
           fontface = "bold", size = 4.5, colour = "#6B4D1A") +
  annotate("text", x = 6.0, y = 4.15, label = "479 genes | Z = 8.9\u201317.4",
           size = 3.2, colour = "grey30") +
  annotate("text", x = 6.0, y = 3.65, label = "AQP1 \u00B7 LTBP2 \u00B7 EFEMP1",
           size = 3.2, fontface = "bold.italic", colour = "#6B4D1A") +
  annotate("text", x = 6.0, y = 3.15, label = "HSC + cholangiocyte niche",
           size = 2.8, colour = "grey40")

# Right panel: Validation
ga <- ga +
  geom_segment(aes(x = 7.9, y = 4.0, xend = 8.5, yend = 4.0),
               colour = col_arrow, linewidth = 0.8,
               arrow = arrow(length = unit(0.15, "cm"), type = "closed")) +

  # Validation stack
  annotate("text", x = 10.2, y = 7.0, label = "4 independent bulk cohorts",
           size = 3.0, colour = "grey30") +
  annotate("text", x = 10.2, y = 6.3, label = "GSE240729 fibrosis staging",
           size = 3.0, colour = "grey30") +
  annotate("text", x = 10.2, y = 5.6, label = "scRNA cell-type anchoring",
           size = 3.0, colour = "grey30") +
  annotate("text", x = 10.2, y = 4.9, label = "Longitudinal AH contraction",
           size = 3.0, colour = "grey30") +
  annotate("text", x = 10.2, y = 4.0, label = "Orthogonal support",
           size = 3.0, fontface = "bold", colour = "grey25") +

  # Conclusion
  geom_rect(aes(xmin = 4.2, xmax = 7.8, ymin = 0.5, ymax = 1.8),
            fill = alpha(col_bottom, 0.05), colour = col_bottom,
            linewidth = 0.5, linetype = "dashed") +
  geom_segment(aes(x = 6.0, y = 2.75, xend = 6.0, yend = 1.85),
               colour = col_arrow, linewidth = 0.7,
               arrow = arrow(length = unit(0.12, "cm"), type = "closed")) +
  annotate("text", x = 6.0, y = 1.35,
           label = "Selective downstream convergence\nat the metabolic\u2013alcohol boundary",
           size = 3.0, fontface = "bold", colour = "grey25", lineheight = 0.85) +
  annotate("text", x = 6.0, y = 0.75,
           label = "Fibrosis-prioritised interpretation framework",
           size = 2.5, colour = "grey50", fontface = "italic")

save_plot(file.path(submit_dir, "Graphical_Abstract_JHEP"), ga,
          width = 12, height = 8)


##############################################################
cat("\n=== All JHEP v4.0 figures saved ===\n")
cat("Output directory:", submit_dir, "\n")
cat("Files:\n")
cat("  Fig1_DEG_Landscape.pdf/.png\n")
cat("  Fig2_Module_Preservation_Dual.pdf/.png\n")
cat("  Fig5_Longitudinal_AH.pdf/.png           (= main-text Fig 3)\n")
cat("  Fig_CellDeconv_ME_Corr.pdf/.png         (= main-text Fig 4A)\n")
cat("  Fig6_scRNA_Anchoring_GSE202379.pdf/.png  (= main-text Fig 4B)\n")
cat("  Fig3_Fibrosis_Robustness.pdf/.png       (= main-text Fig 5)\n")
cat("  Fig6_ALD_Spectrum.pdf/.png              (= main-text Fig 6)\n")
cat("  Fig8_Selective_Convergence.pdf/.png     (= main-text Fig 7)\n")
cat("  Graphical_Abstract_JHEP.pdf/.png\n")
