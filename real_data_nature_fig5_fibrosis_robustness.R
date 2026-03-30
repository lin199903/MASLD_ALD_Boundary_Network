##############################################################
# real_data_nature_fig5_fibrosis_robustness.R
#
# Nature-style redraw of Figure 5 using the external fibrosis
# robustness cohort and hub-level correlation summary only.
##############################################################

source("MASLD_ALD/scripts/real_data_nature_theme.R")

cat("=== real_data_nature: Figure 5 ===\n")

sig_scores <- read.csv(file.path(out_dir, "external/GSE240729/GSE240729_signature_scores.csv")) %>%
  mutate(
    fib_stage = factor(fib_stage, levels = c("F0", "F1", "F2", "F3", "F4")),
    brown_score = as.numeric(brown_score)
  )

stage_cols <- c(
  "F0" = "#7EA6C5",
  "F1" = "#8EC3D0",
  "F2" = "#E5B769",
  "F3" = "#D9855B",
  "F4" = "#9169B0"
)

panelA <- ggplot(sig_scores, aes(x = fib_stage, y = brown_score, fill = fib_stage)) +
  geom_boxplot(width = 0.56, outlier.shape = NA, color = "black", linewidth = 0.7, alpha = 0.75) +
  geom_point(
    position = position_jitter(width = 0.12, height = 0),
    shape = 21,
    size = 2.1,
    stroke = 0.25,
    alpha = 0.55,
    color = "black",
    fill = "white"
  ) +
  annotate(
    "label",
    x = 3.05,
    y = max(sig_scores$brown_score, na.rm = TRUE) * 1.04,
    label = "Spearman rho = 0.66\nP = 1.16 x 10^-9",
    hjust = 0,
    vjust = 1,
    size = 11 / .pt,
    fill = alpha("white", 0.96),
    linewidth = 0.25
  ) +
  scale_fill_manual(values = stage_cols, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.14))) +
  labs(
    title = "A. Brown-Module Score by Fibrosis Stage",
    x = "Fibrosis stage",
    y = "Brown-module score"
  ) +
  theme_real_data_nature(base_size = 12.5) +
  theme(
    panel.grid.major.x = element_blank(),
    plot.margin = margin(8, 8, 8, 8)
  )

hub_df <- read.csv(file.path(tab_dir, "GSE240729_hub_directionality.csv")) %>%
  mutate(
    rho = as.numeric(rho),
    p_adj = as.numeric(p_adj),
    gene = factor(gene, levels = rev(c("LTBP2", "AQP1", "EFEMP1", "TREM2", "AKR1B10", "IL6R", "IL10RA"))),
    direction = ifelse(rho >= 0, "Positive", "Negative"),
    sig_label = significance_stars(p_adj)
  )

panelB <- ggplot(hub_df, aes(x = rho, y = gene)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = pal_real_nature$divider, linewidth = 0.8) +
  geom_segment(aes(x = 0, xend = rho, yend = gene), color = pal_real_nature$divider, linewidth = 1.0) +
  annotate("segment", x = -0.45, xend = 1.00, y = 2.5, yend = 2.5, color = pal_real_nature$divider, linewidth = 0.9) +
  geom_point(aes(fill = direction), shape = 21, size = 4.4, color = "black", stroke = 0.35) +
  geom_text(
    aes(x = ifelse(rho >= 0, rho + 0.055, rho - 0.055), label = sig_label),
    hjust = ifelse(hub_df$rho >= 0, 0, 1),
    size = 11 / .pt,
    color = pal_real_nature$text
  ) +
  scale_fill_manual(values = c("Positive" = pal_real_nature$shared_dark, "Negative" = pal_real_nature$up), guide = "none") +
  scale_x_continuous(limits = c(-0.50, 1.02), expand = expansion(mult = c(0, 0.02))) +
  labs(
    title = "B. Hub-Level Correlation with Fibrosis",
    x = "Spearman rho",
    y = NULL
  ) +
  theme_real_data_nature_compact(base_size = 11.8) +
  theme(
    axis.text.y = element_text(face = "italic"),
    plot.margin = margin(8, 8, 8, 8)
  )

fig5 <- panelA | panelB

save_real_data_nature(
  file.path(real_data_nature_main_dir, "real_data_nature_Fig5_Fibrosis_Robustness"),
  fig5,
  width = 12.8,
  height = 5.9
)

cat("Saved real_data_nature Figure 5 to ", real_data_nature_main_dir, "\n", sep = "")
