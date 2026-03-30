## Script 27: Assemble updated Fig 5 �?Fibrosis Anchor + External Robustness
## PURPOSE : Figure layout change only �?NO new statistical analysis.
##           All data loaded from pre-computed CSV files produced by
##           scripts 23 (external robustness) and 26 (functional anchor).
## OUTPUT  : submit_HI_Springer/figures/Fig5_FibrosisAnchor_Combined.pdf

library(ggplot2)
library(cowplot)
library(dplyr)
library(tidyr)

## ── paths ──────────────────────────────────────────────────────────────────
root <- "."

corr_csv   <- file.path(root, "output/results/26_functional_anchor_brown_module/MEbrown_signature_correlations.csv")
scores_csv <- file.path(root, "output/data/external/GSE240729/GSE240729_signature_scores.csv")
trends_csv <- file.path(root, "output/tables/GSE240729_signature_trend_by_stage.csv")
hub_csv    <- file.path(root, "output/tables/GSE240729_hub_directionality.csv")
out_fig    <- file.path(root, "manuscript/submit_HI_Springer/figures/Fig5_FibrosisAnchor_Combined.pdf")

## ── load pre-computed data ─────────────────────────────────────────────────
sig_corr  <- read.csv(corr_csv,   stringsAsFactors = FALSE)
gse_score <- read.csv(scores_csv, stringsAsFactors = FALSE)
sig_trend <- read.csv(trends_csv, stringsAsFactors = FALSE)
hub_dir   <- read.csv(hub_csv,    stringsAsFactors = FALSE)

fib_lvls <- c("F0","F1","F2","F3","F4")

## ══════════════════════════════════════════════════════════════════════════
## PANEL A : brown-module score vs fibrosis stage (GSE240729)
## ══════════════════════════════════════════════════════════════════════════
gse_score$fib_stage <- factor(gse_score$fib_stage, levels = fib_lvls)

pA <- ggplot(gse_score, aes(x = fib_stage, y = brown_score, fill = fib_stage)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.75, width = 0.55) +
  geom_jitter(width = 0.15, size = 0.9, alpha = 0.45, colour = "grey30") +
  scale_fill_manual(values = c(
    "F0" = "#E8F5E9", "F1" = "#A5D6A7",
    "F2" = "#66BB6A", "F3" = "#388E3C", "F4" = "#1B5E20"
  )) +
  annotate("text", x = 3, y = max(gse_score$brown_score, na.rm = TRUE) * 1.08,
           label = "Spearman \u03c1 = 0.66, P = 1.2\u00d710\u207b\u2079\nKruskal\u2013Wallis P = 7.3\u00d710\u207b\u2076",
           size = 2.6, hjust = 0.5, colour = "grey20") +
  labs(x = "Fibrosis stage", y = "Brown-module score (scaled z)",
       title = "GSE240729 (n = 67)") +
  theme_cowplot(font_size = 9) +
  theme(legend.position = "none",
        plot.title = element_text(size = 8, colour = "grey30"))

## ══════════════════════════════════════════════════════════════════════════
## PANEL B-LEFT : MEbrown vs 7 signatures barplot (discovery cohort)
## ══════════════════════════════════════════════════════════════════════════
sig_corr$category <- case_when(
  sig_corr$signature == "FIBROSIS_BROWN"                                       ~ "Internal concordance\ncheck",
  sig_corr$signature %in% c("HSC_ACTIVATION","TGFB_SIGNALING","ECM_COLLAGEN","EMT") ~ "Fibrosis-centered",
  TRUE                                                                          ~ "Comparison"
)

## readable y-axis labels
label_map <- c(
  "FIBROSIS_BROWN"  = "FIBROSIS_BROWN\n(internal ref.)",
  "HSC_ACTIVATION"  = "HSC_ACTIVATION",
  "TGFB_SIGNALING"  = "TGFB_SIGNALING",
  "ECM_COLLAGEN"    = "ECM_COLLAGEN",
  "EMT"             = "EMT",
  "MASLD_METABOLIC" = "MASLD_METABOLIC",
  "AH_IMMUNE"       = "AH_IMMUNE"
)
sig_corr$sig_label <- label_map[sig_corr$signature]

## ordering: fibrosis sigs (high r �?low), then reference, then comparison
ord <- c("HSC_ACTIVATION","TGFB_SIGNALING","ECM_COLLAGEN","EMT",
         "FIBROSIS_BROWN","MASLD_METABOLIC","AH_IMMUNE")
sig_corr$sig_label <- factor(sig_corr$sig_label,
                              levels = rev(label_map[ord]))

cat_colours <- c(
  "Fibrosis-centered"         = "#1565C0",
  "Internal concordance\ncheck" = "#78909C",
  "Comparison"                = "#E65100"
)

pB_left <- ggplot(sig_corr, aes(x = sig_label, y = spearman_r, fill = category)) +
  geom_col(width = 0.65) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  coord_flip() +
  scale_fill_manual(values = cat_colours, name = NULL) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1.0)) +
  labs(x = NULL,
       y = expression(paste("Spearman ", italic(r), " (", italic(ME)[brown], " vs signature)")),
       title = "Discovery cohort (GSE135251, n = 216)") +
  theme_cowplot(font_size = 8) +
  theme(
    legend.position   = "bottom",
    legend.text       = element_text(size = 6.5),
    axis.text.y       = element_text(size = 7),
    plot.title        = element_text(size = 8, colour = "grey30"),
    legend.key.size   = unit(0.35, "cm")
  ) +
  guides(fill = guide_legend(nrow = 3))

## ══════════════════════════════════════════════════════════════════════════
## PANEL B-RIGHT : 7 prespecified signatures, stage trends in GSE240729
##   Data source: gse240729_signature_trends.csv (script 26)
##   Columns: FIBROSIS_BROWN, ECM_COLLAGEN, TGFB_SIGNALING, EMT,
##            HSC_ACTIVATION, MASLD_METABOLIC, AH_IMMUNE, sample, fib_stage
## ══════════════════════════════════════════════════════════════════════════
gse240729_trends_csv <- file.path(
  root, "output/results/26_functional_anchor_brown_module/gse240729_signature_trends.csv"
)
sig7_wide <- read.csv(gse240729_trends_csv, stringsAsFactors = FALSE)
sig7_wide$fib_stage <- factor(sig7_wide$fib_stage, levels = fib_lvls)

## compute per-stage medians (no new analysis �?just aggregating saved scores)
sig7_long <- sig7_wide |>
  select(fib_stage, FIBROSIS_BROWN, ECM_COLLAGEN, TGFB_SIGNALING,
         EMT, HSC_ACTIVATION, MASLD_METABOLIC, AH_IMMUNE) |>
  tidyr::pivot_longer(-fib_stage, names_to = "signature", values_to = "score") |>
  group_by(fib_stage, signature) |>
  summarise(median_score = median(score, na.rm = TRUE), .groups = "drop")

## category assignment (mirrors B-left grouping logic)
sig7_long$category <- case_when(
  sig7_long$signature == "FIBROSIS_BROWN"                                           ~ "Internal ref.",
  sig7_long$signature %in% c("ECM_COLLAGEN","TGFB_SIGNALING","HSC_ACTIVATION","EMT") ~ "Fibrosis-centered",
  TRUE                                                                                ~ "Comparison"
)

sig_label7 <- c(
  "FIBROSIS_BROWN"  = "FIBROSIS_BROWN (ref.)",
  "ECM_COLLAGEN"    = "ECM_COLLAGEN",
  "TGFB_SIGNALING"  = "TGFB_SIGNALING",
  "HSC_ACTIVATION"  = "HSC_ACTIVATION",
  "EMT"             = "EMT",
  "MASLD_METABOLIC" = "MASLD_METABOLIC",
  "AH_IMMUNE"       = "AH_IMMUNE"
)
sig7_long$sig_clean <- sig_label7[sig7_long$signature]

colour_trend <- c(
  "FIBROSIS_BROWN (ref.)" = "#78909C",
  "ECM_COLLAGEN"          = "#1565C0",
  "TGFB_SIGNALING"        = "#0277BD",
  "HSC_ACTIVATION"        = "#1976D2",
  "EMT"                   = "#42A5F5",
  "MASLD_METABOLIC"       = "#E65100",
  "AH_IMMUNE"             = "#6A1B9A"
)
ltype_trend <- c(
  "FIBROSIS_BROWN (ref.)" = "dotted",
  "ECM_COLLAGEN"          = "solid",
  "TGFB_SIGNALING"        = "solid",
  "HSC_ACTIVATION"        = "solid",
  "EMT"                   = "solid",
  "MASLD_METABOLIC"       = "dashed",
  "AH_IMMUNE"             = "dashed"
)
sig7_long$sig_clean <- factor(sig7_long$sig_clean,
                               levels = c("FIBROSIS_BROWN (ref.)",
                                          "ECM_COLLAGEN","TGFB_SIGNALING",
                                          "HSC_ACTIVATION","EMT",
                                          "MASLD_METABOLIC","AH_IMMUNE"))

pB_right <- ggplot(sig7_long,
                   aes(x = fib_stage, y = median_score,
                       group = sig_clean, colour = sig_clean,
                       linetype = sig_clean)) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 1.9) +
  scale_colour_manual(values = colour_trend, name = NULL) +
  scale_linetype_manual(values = ltype_trend, name = NULL) +
  labs(x = "Fibrosis stage", y = "Median ssGSEA score",
       title = "External cohort (GSE240729, n = 67)") +
  theme_cowplot(font_size = 8) +
  theme(
    legend.position  = "bottom",
    legend.text      = element_text(size = 6.5),
    plot.title       = element_text(size = 8, colour = "grey30"),
    legend.key.size  = unit(0.5, "cm")
  ) +
  guides(colour   = guide_legend(nrow = 4),
         linetype = guide_legend(nrow = 4))

## ══════════════════════════════════════════════════════════════════════════
## PANEL C : hub-gene directionality vs fibrosis burden
## ══════════════════════════════════════════════════════════════════════════
hub_dir$gene <- factor(hub_dir$gene, levels = hub_dir$gene[order(hub_dir$rho)])
hub_dir$sig_flag <- ifelse(hub_dir$p_adj < 0.001, "FDR<0.001",
                    ifelse(hub_dir$p_adj < 0.05,  "FDR<0.05", "n.s."))
hub_dir$sig_flag <- factor(hub_dir$sig_flag, levels = c("FDR<0.001","FDR<0.05","n.s."))

pC <- ggplot(hub_dir, aes(x = gene, y = rho, fill = direction, alpha = sig_flag)) +
  geom_col(width = 0.6) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  coord_flip() +
  scale_fill_manual(values = c("Positive" = "#1565C0", "Negative" = "#B71C1C"),
                    name = "Direction") +
  scale_alpha_manual(values = c("FDR<0.001" = 1, "FDR<0.05" = 0.75, "n.s." = 0.4),
                     name = "Significance") +
  labs(x = NULL, y = expression(paste("Spearman ", rho, " (vs fibrosis stage)")),
       title = "Hub-gene directionality (GSE240729)") +
  theme_cowplot(font_size = 9) +
  theme(
    legend.position = "bottom",
    legend.text     = element_text(size = 7),
    plot.title      = element_text(size = 8, colour = "grey30"),
    legend.key.size = unit(0.4, "cm")
  ) +
  guides(fill  = guide_legend(nrow = 1),
         alpha = guide_legend(nrow = 1))

## ══════════════════════════════════════════════════════════════════════════
## COMPOSE FINAL FIGURE
## Layout: A (full width) / B-left | B-right / C (full width)
## ══════════════════════════════════════════════════════════════════════════
row_B <- plot_grid(
  pB_left, pB_right,
  nrow = 1, labels = c("B", ""),
  label_size = 11, align = "h", axis = "tb",
  rel_widths = c(1, 1.15)
)

fig_final <- plot_grid(
  pA,   row_B,  pC,
  nrow  = 3,
  labels = c("A", "", "C"),
  label_size = 11,
  rel_heights = c(1.25, 1.45, 0.9)
)

## ── save ───────────────────────────────────────────────────────────────────
ggsave(out_fig, fig_final,
       width = 10, height = 13,
       device = cairo_pdf)

message("Saved: ", out_fig)
