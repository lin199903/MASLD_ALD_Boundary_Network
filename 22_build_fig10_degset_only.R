##############################################################
# MASLD-ALD Study
# Script 22: Rebuild Figure 10 using DEG sets only
# - Shared_DEGs
# - MASLD_specific
# - ALD_specific
##############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ggplot2)
})

ROOT_DIR <- ".."
PROJ_DIR <- file.path(ROOT_DIR, "MASLD_ALD")
TAB_DIR <- file.path(PROJ_DIR, "output", "tables")
FIG_DIR <- file.path(PROJ_DIR, "output", "figures")

core_sets <- c("Shared_DEGs", "MASLD_specific", "ALD_specific")
set_labels <- c(
  Shared_DEGs = "Shared DEGs",
  MASLD_specific = "MASLD-specific DEGs",
  ALD_specific = "ALD-specific DEGs"
)
set_levels <- rev(unname(set_labels))

f_masld <- file.path(TAB_DIR, "fgsea_module_MASLD_vs_Control.csv")
f_ah <- file.path(TAB_DIR, "fgsea_module_AH_vs_Steatosis.csv")

if (!file.exists(f_masld) || !file.exists(f_ah)) {
  stop("Required fgsea tables not found in output/tables.")
}

df_masld <- read_csv(f_masld, show_col_types = FALSE) %>%
  filter(pathway %in% core_sets) %>%
  mutate(contrast = "GSE135251: MASLD vs Control")

df_ah <- read_csv(f_ah, show_col_types = FALSE) %>%
  filter(pathway %in% core_sets) %>%
  mutate(contrast = "GSE103580: AH vs Steatosis")

plot_df <- bind_rows(df_masld, df_ah) %>%
  mutate(
    pathway_label = recode(pathway, !!!set_labels),
    pathway_label = factor(pathway_label, levels = set_levels)
  )

plot_df <- tidyr::complete(
  plot_df,
  contrast,
  pathway = core_sets,
  fill = list(NES = NA_real_, pval = NA_real_, padj = NA_real_, size = NA_real_)
) %>%
  mutate(
    pathway_label = recode(pathway, !!!set_labels),
    pathway_label = factor(pathway_label, levels = set_levels),
    plot_nes = ifelse(is.na(NES), 0, NES),
    direction = case_when(
      is.na(NES) ~ "Not tested",
      NES >= 0 ~ "MASLD-enriched",
      TRUE ~ "ALD/Steatosis-enriched"
    )
  )

df_non_na <- plot_df %>% filter(!is.na(NES))
df_na <- plot_df %>% filter(is.na(NES))

p <- ggplot(plot_df, aes(x = plot_nes, y = pathway_label, color = direction, shape = direction)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60", linewidth = 0.4) +
  geom_point(size = 3, stroke = 0.9) +
  geom_text(
    data = df_non_na,
    aes(
      x = plot_nes,
      y = pathway_label,
      label = paste0("FDR=", formatC(padj, format = "e", digits = 1))
    ),
    inherit.aes = FALSE,
    nudge_x = ifelse(df_non_na$NES >= 0, 0.10, -0.10),
    hjust = ifelse(df_non_na$NES >= 0, 0, 1),
    size = 2.8,
    color = "black"
  ) +
  geom_text(
    data = df_na,
    aes(x = plot_nes, y = pathway_label, label = "n.t."),
    inherit.aes = FALSE,
    nudge_x = 0.10,
    hjust = 0,
    size = 2.8,
    color = "grey25"
  ) +
  facet_wrap(~ contrast, ncol = 2) +
  scale_color_manual(
    values = c(
      "MASLD-enriched" = "#2166AC",
      "ALD/Steatosis-enriched" = "#D6604D",
      "Not tested" = "#6E6E6E"
    )
  ) +
  scale_shape_manual(values = c("MASLD-enriched" = 16, "ALD/Steatosis-enriched" = 16, "Not tested" = 4)) +
  labs(
    x = "Normalized enrichment score (NES)",
    y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    strip.text = element_text(face = "bold"),
    legend.position = "none"
  )

ggsave(
  filename = file.path(FIG_DIR, "Fig_DirectContrast_Enrichment.pdf"),
  plot = p,
  width = 9.0,
  height = 4.8
)

write_csv(
  plot_df %>% select(contrast, pathway, pathway_label, NES, pval, padj, direction),
  file.path(TAB_DIR, "Fig10_degset_only_plot_data.csv")
)

cat("Saved: Fig_DirectContrast_Enrichment.pdf (DEG-set only)\n")
cat("Saved: Fig10_degset_only_plot_data.csv\n")
