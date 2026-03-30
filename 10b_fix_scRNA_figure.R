##############################################################
# 10b: Regenerate Fig6_scRNA_Anchoring with publication style
# Uses pre-computed summary CSVs (no Seurat needed)
##############################################################

source("MASLD_ALD/scripts/config_jhep_v2.R")

suppressMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

submit_dir <- "MASLD_ALD/manuscript/submit_JHEP_Elsevier/figures"
data_dir   <- "MASLD_ALD/output/data/scst_results"

# ── Load data ────────────────────────────────────────────────
css <- read.csv(file.path(data_dir, "GSE202379_cell_state_module_scores.csv"))
hub <- read.csv(file.path(data_dir, "GSE202379_hub_expression_by_cell_state.csv"))

cat("Cell states:", nrow(css), "\n")
cat("Hub data cols:", ncol(hub), "\n")

# ── Panel A: Cell-state × signature heatmap ──────────────────
scores_long <- css %>%
  select(cell_state, brown_mean, shared_mean, masld_mean, ah_immune_mean) %>%
  pivot_longer(-cell_state, names_to = "signature", values_to = "score") %>%
  mutate(
    signature = recode(signature,
      brown_mean = "Brown module",
      shared_mean = "Shared DEG",
      masld_mean = "MASLD metabolic",
      ah_immune_mean = "AH immune"
    ),
    signature = factor(signature, levels = c("Brown module", "Shared DEG",
                                              "MASLD metabolic", "AH immune"))
  )

# Order cell states by brown_mean
cs_order <- css$cell_state[order(css$brown_mean, decreasing = TRUE)]
scores_long$cell_state <- factor(scores_long$cell_state, levels = cs_order)

pA <- ggplot(scores_long, aes(x = signature, y = cell_state, fill = score)) +
  geom_tile(color = "white", linewidth = 0.6) +
  scale_fill_gradient2(
    low = pal$blue, mid = "#FFFDE7", high = pal$red,
    midpoint = median(scores_long$score, na.rm = TRUE),
    name = "Mean\nscore"
  ) +
  labs(tag = "A", x = NULL, y = NULL,
       title = "scRNA cell-state anchoring (GSE202379)") +
  theme_pub(11) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1),
    panel.grid = element_blank(),
    panel.border = element_blank()
  )

# ── Panel B: Hub gene expression by cell type ────────────────
# hub csv: genes as columns, cell_state as last column
hub_long <- hub %>%
  pivot_longer(-cell_state, names_to = "gene", values_to = "pct_expr") %>%
  filter(gene %in% c("AQP1", "LTBP2", "EFEMP1", "TREM2", "TYROBP"))

# Focus on relevant cell types
key_cells <- c("Cholangiocytes", "Stellate", "Endothelial", "Hepatocytes",
               "Macrophage", "Kupffer")
hub_filtered <- hub_long %>%
  filter(cell_state %in% key_cells | grepl("Stellate|Cholan|Endo|Hepato|Macro|Kupffer", cell_state, ignore.case = TRUE))

if (nrow(hub_filtered) == 0) hub_filtered <- hub_long  # fallback to all

hub_filtered$gene <- factor(hub_filtered$gene,
                             levels = c("AQP1", "LTBP2", "EFEMP1", "TREM2", "TYROBP"))

pB <- ggplot(hub_filtered, aes(x = cell_state, y = gene, fill = pct_expr)) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = ifelse(pct_expr >= 0.05, sprintf("%.0f%%", pct_expr * 100), "")),
            size = 2.5, color = "grey20") +
  scale_fill_gradient(low = "white", high = pal$brown, name = "% expressed") +
  labs(tag = "B", x = NULL, y = NULL,
       title = "Hub gene expression by cell type") +
  theme_pub(10) +
  theme(
    axis.text.x = element_text(angle = 40, hjust = 1),
    axis.text.y = element_text(face = "italic"),
    panel.grid = element_blank(),
    panel.border = element_blank()
  )

fig <- pA / pB + plot_layout(heights = c(1, 0.7))
save_plot(file.path(submit_dir, "Fig6_scRNA_Anchoring_GSE202379"), fig,
          width = 9, height = 9)
cat("Done\n")
