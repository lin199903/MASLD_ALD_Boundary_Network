##############################################################
# real_data_nature_fig4_celltype_anchoring.R
#
# Nature-style redraw of Figure 4 using contextual single-cell
# projection and bulk module-cell-type correlation outputs.
##############################################################

source("MASLD_ALD/scripts/real_data_nature_theme.R")

cat("=== real_data_nature: Figure 4 ===\n")

ct_corr <- read.csv(
  file.path(out_dir, "celltype_ME_correlation.csv"),
  row.names = 1,
  check.names = FALSE
)

css <- read.csv(file.path(out_dir, "scst_results/GSE202379_cell_state_module_scores.csv")) %>%
  mutate(
    cell_state_clean = clean_cell_state_label(cell_state),
    n_cells = as.numeric(n_cells),
    brown_mean = as.numeric(brown_mean),
    highlight = ifelse(cell_state %in% c("Cholangiocytes", "Stellate"), "Highlighted", "Other")
  ) %>%
  filter(!cell_state %in% c("unknown", "B-cell 1", "B-cell 2")) %>%
  arrange(desc(brown_mean)) %>%
  mutate(
    cell_state_clean = factor(cell_state_clean, levels = rev(unique(cell_state_clean)))
  )

css_labels <- css %>%
  filter(cell_state %in% c("Cholangiocytes", "Stellate")) %>%
  mutate(label = sprintf("%.3f", brown_mean))

panelA <- ggplot(css, aes(x = brown_mean, y = cell_state_clean)) +
  geom_segment(aes(x = 0, xend = brown_mean, yend = cell_state_clean), color = pal_real_nature$divider, linewidth = 0.9) +
  geom_point(
    aes(size = n_cells, fill = highlight),
    shape = 21,
    color = "black",
    stroke = 0.5,
    alpha = 0.98
  ) +
  geom_text(
    data = css_labels,
    aes(label = label),
    hjust = -0.18,
    size = 10.5 / .pt,
    color = pal_real_nature$text,
    fontface = "bold"
  ) +
  geom_vline(xintercept = 0, color = pal_real_nature$divider, linewidth = 0.7) +
  scale_fill_manual(values = c("Highlighted" = pal_real_nature$shared, "Other" = "white"), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
  scale_size_continuous(range = c(2.8, 10.5), name = "Cells") +
  labs(
    title = "A. Brown-Module Scores by Cell State",
    x = "Mean brown-module score",
    y = NULL
  ) +
  theme_real_data_nature(base_size = 12.5) +
  theme(
    panel.grid.major.y = element_blank(),
    legend.position = "right",
    plot.margin = margin(8, 8, 8, 8)
  )

hub_long <- read.csv(file.path(out_dir, "scst_results/GSE202379_hub_expression_by_cell_state.csv")) %>%
  pivot_longer(-cell_state, names_to = "gene", values_to = "expr_value") %>%
  filter(gene %in% c("AQP1", "LTBP2", "EFEMP1", "TREM2")) %>%
  mutate(
    cell_state_clean = clean_cell_state_label(cell_state),
    expr_value = as.numeric(expr_value)
  ) %>%
  filter(cell_state_clean %in% c("Cholangiocytes", "Stellate", "Endothelial", "Macrophages", "Hepatocytes", "Neutrophils")) %>%
  mutate(
    gene = factor(gene, levels = c("AQP1", "LTBP2", "EFEMP1", "TREM2")),
    cell_state_clean = factor(cell_state_clean, levels = rev(c("Cholangiocytes", "Stellate", "Endothelial", "Macrophages", "Hepatocytes", "Neutrophils")))
  )

panelB <- ggplot(hub_long, aes(x = gene, y = cell_state_clean)) +
  geom_point(
    aes(size = expr_value),
    shape = 21,
    color = "black",
    fill = pal_real_nature$shared_dark,
    stroke = 0.35,
    alpha = 0.88
  ) +
  scale_size_continuous(range = c(2.4, 11.0), name = "Relative expression") +
  labs(
    title = "B. Hub-Gene Localization Across Key Cell States",
    x = NULL,
    y = NULL
  ) +
  theme_real_data_nature_compact(base_size = 11.5) +
  theme(
    axis.text.x = element_text(face = "italic", angle = 25, hjust = 1),
    panel.grid = element_blank(),
    legend.position = "right",
    plot.margin = margin(8, 8, 8, 8)
  )

ct_long <- ct_corr %>%
  tibble::rownames_to_column("cell_state") %>%
  pivot_longer(-cell_state, names_to = "module", values_to = "corr") %>%
  mutate(
    cell_state_clean = clean_cell_state_label(cell_state),
    module_clean = factor(clean_module_label(gsub("^ME", "", module)), levels = clean_module_label(c("turquoise", "yellow", "blue", "black", "green", "brown", "red"))),
    cell_state_clean = factor(cell_state_clean, levels = rev(clean_cell_state_label(rownames(ct_corr))))
  )

brown_outline <- ct_long %>% filter(module_clean == "Brown")
brown_labels <- ct_long %>%
  filter(module_clean == "Brown", cell_state_clean %in% c("Cholangiocytes", "HSC / myofibroblasts")) %>%
  mutate(label = sprintf("%.2f", corr))

panelC <- ggplot(ct_long, aes(x = module_clean, y = cell_state_clean, fill = corr)) +
  geom_tile(color = "white", linewidth = 0.7) +
  geom_tile(data = brown_outline, fill = NA, color = "black", linewidth = 0.9) +
  geom_text(data = brown_labels, aes(label = label), size = 10 / .pt, color = pal_real_nature$text, fontface = "bold") +
  scale_fill_gradient2(low = "#2F6AA3", mid = "white", high = "#C5332B", midpoint = 0, limits = c(-1, 1), name = "Correlation") +
  labs(
    title = "C. Bulk Module-Cell-State Correlation",
    x = NULL,
    y = NULL
  ) +
  theme_real_data_nature_compact(base_size = 11.2) +
  theme(
    axis.text.x = element_text(angle = 35, hjust = 1),
    panel.grid = element_blank(),
    legend.position = "right",
    plot.margin = margin(8, 8, 8, 8)
  )

fig4 <- panelA / (panelB | panelC) + plot_layout(heights = c(0.95, 1.05))

save_real_data_nature(
  file.path(real_data_nature_main_dir, "real_data_nature_Fig4_CellType_Anchoring"),
  fig4,
  width = 13.8,
  height = 11.2
)

cat("Saved real_data_nature Figure 4 to ", real_data_nature_main_dir, "\n", sep = "")
