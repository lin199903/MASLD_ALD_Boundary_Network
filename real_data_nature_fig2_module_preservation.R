##############################################################
# real_data_nature_fig2_module_preservation.R
#
# Nature-style redraw of Figure 2 using real preservation and
# WGCNA-derived module context only.
##############################################################

source("MASLD_ALD/scripts/real_data_nature_theme.R")

cat("=== real_data_nature: Figure 2 ===\n")

disc_df <- read.csv(file.path(out_dir, "module_preservation_summary.csv"))
sp_df <- read.csv(file.path(tab_dir, "GSE142530_sameplatform_preservation_summary.csv"))
wgcna_masld <- readRDS(file.path(out_dir, "WGCNA_MASLD.rds"))
ct_corr <- read.csv(file.path(out_dir, "celltype_ME_correlation.csv"), row.names = 1, check.names = FALSE)

module_order <- c("brown", "red", "turquoise", "blue", "green", "yellow", "black")
module_labels <- setNames(clean_module_label(module_order), module_order)

pres_df <- bind_rows(
  disc_df %>% mutate(cohort = "Cross-platform discovery"),
  sp_df %>% mutate(cohort = "Same-platform RNA-seq")
) %>%
  filter(module %in% module_order) %>%
  mutate(
    module = factor(module, levels = rev(module_order)),
    module_label = factor(module_labels[as.character(module)], levels = rev(module_labels[module_order])),
    cohort = factor(cohort, levels = c("Cross-platform discovery", "Same-platform RNA-seq"))
  )

panelA <- ggplot(pres_df, aes(x = Zsummary, y = module_label, fill = cohort)) +
  geom_col(position = position_dodge(width = 0.70), width = 0.60, color = "black", linewidth = 0.45) +
  geom_vline(xintercept = 2, linetype = "dashed", color = pal_real_nature$red, linewidth = 0.8) +
  geom_vline(xintercept = 10, linetype = "dashed", color = pal_real_nature$green, linewidth = 0.8) +
  geom_text(
    data = pres_df %>% filter(module == "brown"),
    aes(label = sprintf("%.1f", Zsummary)),
    position = position_dodge(width = 0.70),
    hjust = -0.15,
    size = 11 / .pt,
    fontface = "bold",
    color = pal_real_nature$shared_dark
  ) +
  annotate("text", x = 2.15, y = 0.45, label = "Z = 2", hjust = 0, size = 10 / .pt, color = pal_real_nature$red) +
  annotate("text", x = 10.15, y = 0.45, label = "Z = 10", hjust = 0, size = 10 / .pt, color = pal_real_nature$green) +
  scale_fill_manual(values = c(
    "Cross-platform discovery" = pal_real_nature$discovery,
    "Same-platform RNA-seq" = pal_real_nature$same_platform
  )) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(
    title = "A. Module Preservation Across ALD Cohorts",
    x = "Preservation Z-score",
    y = NULL,
    fill = NULL
  ) +
  theme_real_data_nature_compact(base_size = 12) +
  theme(
    legend.position = "top",
    panel.grid.major.y = element_blank()
  )

me_cols <- grep("^ME", names(wgcna_masld$MEs), value = TRUE)
me_cols <- setdiff(me_cols, "MEgrey")
me_corr <- cor(wgcna_masld$MEs[, me_cols], use = "pairwise.complete.obs")
colnames(me_corr) <- gsub("^ME", "", colnames(me_corr))
rownames(me_corr) <- gsub("^ME", "", rownames(me_corr))
me_corr <- me_corr[module_order, module_order]

heat_df <- as.data.frame(as.table(me_corr)) %>%
  rename(module_x = Var1, module_y = Var2, corr = Freq) %>%
  mutate(
    module_x = factor(module_labels[module_x], levels = module_labels[module_order]),
    module_y = factor(module_labels[module_y], levels = rev(module_labels[module_order]))
  )

panelB <- ggplot(heat_df, aes(x = module_x, y = module_y, fill = corr)) +
  geom_tile(color = "white", linewidth = 0.7) +
  scale_fill_gradient2(low = "#2F6AA3", mid = "white", high = "#C5332B", midpoint = 0, limits = c(-1, 1)) +
  labs(
    title = "B. Module Eigengene Correlation",
    x = NULL,
    y = NULL,
    fill = "Correlation"
  ) +
  theme_real_data_nature_compact(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    panel.grid = element_blank()
  )

size_df <- as.data.frame(table(wgcna_masld$gene_colors), stringsAsFactors = FALSE) %>%
  rename(module = Var1, n_genes = Freq) %>%
  filter(module %in% module_order) %>%
  mutate(
    module = factor(module, levels = module_order),
    module_label = factor(module_labels[as.character(module)], levels = module_labels[module_order]),
    fill = unname(module_palette[as.character(module)])
  )

panelC <- ggplot(size_df, aes(x = module_label, y = n_genes)) +
  geom_col(aes(fill = fill), width = 0.62, color = "black", linewidth = 0.65, show.legend = FALSE) +
  scale_fill_identity() +
  labs(
    title = "C. Module Sizes",
    x = NULL,
    y = "Number of Genes"
  ) +
  theme_real_data_nature_compact(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5)
  )

ct_long <- ct_corr %>%
  tibble::rownames_to_column("cell_state") %>%
  select(cell_state, all_of(paste0("ME", module_order))) %>%
  pivot_longer(-cell_state, names_to = "module", values_to = "corr") %>%
  mutate(
    module = gsub("^ME", "", module),
    module_label = factor(module_labels[module], levels = module_labels[module_order]),
    cell_state = factor(gsub("_", " ", cell_state), levels = rev(gsub("_", " ", rownames(ct_corr))))
  )

panelD <- ggplot(ct_long, aes(x = module_label, y = cell_state, fill = corr)) +
  geom_tile(color = "white", linewidth = 0.6) +
  scale_fill_gradient2(low = "#2F6AA3", mid = "white", high = "#C5332B", midpoint = 0, limits = c(-1, 1)) +
  labs(
    title = "D. Module-Cell-State Correlation",
    x = NULL,
    y = NULL,
    fill = "Correlation"
  ) +
  theme_real_data_nature_compact(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5),
    panel.grid = element_blank()
  )

fig2 <- (panelA | panelB) / (panelC | panelD)

save_real_data_nature(
  file.path(real_data_nature_main_dir, "real_data_nature_Fig2_Module_Preservation"),
  fig2,
  width = 14.2,
  height = 10.8
)

cat("Saved real_data_nature Figure 2 to ", real_data_nature_main_dir, "\n", sep = "")
