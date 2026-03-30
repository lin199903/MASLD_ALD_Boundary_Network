##############################################################
# real_data_nature_fig3_ald_spectrum.R
#
# Nature-style redraw of Figure 3 using the stage-resolved ALD
# appraisal table only.
##############################################################

source("MASLD_ALD/scripts/real_data_nature_theme.R")

cat("=== real_data_nature: Figure 3 ===\n")

ald_pattern <- read.csv(file.path(tab_dir, "ALD_spectrum_pattern.csv"))

pattern_df <- ald_pattern %>%
  count(pattern) %>%
  mutate(
    pattern_clean = recode(
      pattern,
      Progressive_up = "Progressive increase",
      AH_peak = "AH peak",
      Cirrhosis_peak = "Cirrhosis enriched",
      Variable = "Non-monotonic",
      Progressive_down = "Progressive decrease"
    ),
    pct = 100 * n / sum(n),
    label = paste0(scales::comma(n), " (", sprintf("%.1f%%", pct), ")"),
    pattern_clean = factor(
      pattern_clean,
      levels = c(
        "Progressive increase",
        "AH peak",
        "Cirrhosis enriched",
        "Non-monotonic",
        "Progressive decrease"
      )
    )
  )

pattern_cols <- c(
  "Progressive increase" = pal_real_nature$shared_dark,
  "AH peak" = pal_real_nature$up,
  "Cirrhosis enriched" = "#7A88B8",
  "Non-monotonic" = "#9D9D9D",
  "Progressive decrease" = "#134B68"
)

panelA <- ggplot(pattern_df, aes(x = pct, y = forcats::fct_rev(pattern_clean), fill = pattern_clean)) +
  geom_col(width = 0.64, color = "black", linewidth = 0.7, show.legend = FALSE) +
  geom_text(aes(label = label), hjust = -0.06, size = 11 / .pt, color = pal_real_nature$text) +
  scale_fill_manual(values = pattern_cols) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.20))) +
  scale_y_discrete(expand = expansion(add = c(0.35, 0.15))) +
  labs(
    title = "A. Stage Heterogeneity Across the ALD Spectrum",
    x = "% of AH-dominant ALD-weighted genes",
    y = NULL
  ) +
  theme_real_data_nature(base_size = 12.5) +
  theme(
    axis.title.y = element_text(angle = 90, vjust = 0.5),
    panel.grid.major.y = element_blank(),
    plot.margin = margin(8, 18, 8, 8)
  )

traj_genes <- tibble::tribble(
  ~pattern, ~gene, ~gene_col,
  "Progressive_up", "AQP1", "#8C510A",
  "Progressive_up", "LTBP2", "#D69600",
  "AH_peak", "LCN2", "#C5332B",
  "AH_peak", "TXN", "#F28E8E",
  "Progressive_down", "IDO2", "#134B68",
  "Progressive_down", "HAAO", "#4C84A7"
)

traj_df <- ald_pattern %>%
  inner_join(traj_genes, by = c("pattern", "gene")) %>%
  select(gene, pattern, gene_col, ALD_Steatosis, ALD_AH, ALD_Cirrhosis) %>%
  pivot_longer(
    cols = starts_with("ALD_"),
    names_to = "stage",
    values_to = "expr"
  ) %>%
  mutate(
    stage = factor(gsub("ALD_", "", stage), levels = c("Steatosis", "AH", "Cirrhosis")),
    stage_num = as.numeric(stage),
    trajectory = recode(
      pattern,
      Progressive_up = "Fibrogenic increase",
      AH_peak = "AH peak",
      Progressive_down = "Tryptophan decrease"
    ),
    trajectory = factor(
      trajectory,
      levels = c(
        "Fibrogenic increase",
        "AH peak",
        "Tryptophan decrease"
      )
    )
  )

traj_labels <- traj_df %>%
  group_by(gene, trajectory) %>%
  slice_max(order_by = expr, n = 1, with_ties = FALSE) %>%
  ungroup()

panelB <- ggplot(traj_df, aes(x = stage_num, y = expr, group = gene)) +
  geom_line(aes(color = gene), linewidth = 1.35, alpha = 0.95) +
  geom_point(aes(color = gene), size = 3.0, alpha = 0.98) +
  geom_label_repel(
    data = traj_labels,
    aes(label = gene, color = gene),
    size = 10.5 / .pt,
    fontface = "italic",
    fill = alpha("white", 0.92),
    label.size = 0.18,
    label.padding = unit(0.12, "lines"),
    min.segment.length = 0,
    box.padding = 0.25,
    point.padding = 0.15,
    segment.size = 0.32,
    seed = 123,
    show.legend = FALSE
  ) +
  facet_wrap(~trajectory, nrow = 1, scales = "free_y") +
  scale_color_manual(values = setNames(traj_genes$gene_col, traj_genes$gene)) +
  scale_x_continuous(breaks = 1:3, labels = c("Steat.", "AH", "Cirr.")) +
  labs(
    title = "B. Representative Trajectories",
    x = NULL,
    y = "Mean expression"
  ) +
  theme_real_data_nature_compact(base_size = 11.5) +
  theme(
    axis.title.y = element_text(angle = 90, vjust = 0.5),
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    strip.text = element_text(size = 11.5, face = "bold"),
    panel.spacing.x = unit(0.5, "cm"),
    legend.position = "none",
    plot.margin = margin(8, 8, 8, 8)
  )

fig3 <- panelA | panelB

save_real_data_nature(
  file.path(real_data_nature_main_dir, "real_data_nature_Fig3_ALD_Spectrum"),
  fig3,
  width = 14.8,
  height = 6.2
)

cat("Saved real_data_nature Figure 3 to ", real_data_nature_main_dir, "\n", sep = "")
