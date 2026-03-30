##############################################################
# real_data_nature_theme.R
#
# Truthful Nature-style figure infrastructure for the MASLD_ALD
# manuscript. This script is intentionally separated from the
# mock/demo Nature generators and only points to manuscript-
# grounded data sources.
##############################################################


suppressMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(ggrepel)
  library(scales)
  library(forcats)
})

pal_real_nature <- list(
  masld = "#3C78A1",
  ald = "#A6457C",
  shared = "#D69600",
  shared_dark = "#8C510A",
  discovery = "#7A8691",
  same_platform = "#D69600",
  brown = "#9C5F00",
  red = "#D84A3A",
  turquoise = "#59B8AE",
  blue = "#557FB8",
  green = "#1F9D7A",
  yellow = "#E8C94C",
  black = "#3A3A3A",
  up = "#E03C31",
  down = "#3C78A1",
  ns = "#D9D9D9",
  text = "#222222",
  grid = "#C7C7C7",
  divider = "#D0D0D0",
  white = "#FFFFFF"
)

real_data_nature_root <- "MASLD_ALD/manuscript/submit_JHEP_Elsevier/JHEP_NEW/figures/real_data_nature"
real_data_nature_main_dir <- file.path(real_data_nature_root, "main")
real_data_nature_supp_dir <- file.path(real_data_nature_root, "supplementary")
real_data_nature_ref_dir <- file.path(real_data_nature_supp_dir, "reference_truthful_assets")

dir.create(real_data_nature_root, recursive = TRUE, showWarnings = FALSE)
dir.create(real_data_nature_main_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(real_data_nature_supp_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(real_data_nature_ref_dir, recursive = TRUE, showWarnings = FALSE)

out_dir <- "MASLD_ALD/output/data"
tab_dir <- "MASLD_ALD/output/tables"
main_submit_dir <- "MASLD_ALD/manuscript/submit_JHEP_Elsevier/JHEP_NEW"
supp_submit_dir <- "MASLD_ALD/manuscript/submit_JHEP_Elsevier"

theme_real_data_nature <- function(base_size = 13, base_family = "Arial") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.line = element_line(linewidth = 1.05, color = "black"),
      axis.ticks = element_line(linewidth = 0.9, color = "black"),
      axis.ticks.length = unit(0.18, "cm"),
      axis.text = element_text(size = base_size, color = "black"),
      axis.text.x = element_text(margin = margin(t = 4)),
      axis.text.y = element_text(margin = margin(r = 4)),
      axis.title = element_text(size = base_size + 2, color = "black"),
      axis.title.x = element_text(margin = margin(t = 10)),
      axis.title.y = element_text(margin = margin(r = 10)),
      panel.grid.major.y = element_line(color = pal_real_nature$grid, linewidth = 0.75),
      panel.grid.major.x = element_line(color = alpha(pal_real_nature$grid, 0.65), linewidth = 0.55),
      panel.grid.minor = element_blank(),
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.key.size = unit(0.42, "cm"),
      legend.text = element_text(size = base_size - 1),
      legend.title = element_text(size = base_size, face = "bold"),
      plot.title = element_text(size = base_size + 7, face = "bold", hjust = 0, margin = margin(b = 10)),
      plot.subtitle = element_text(size = base_size, color = pal_real_nature$text, hjust = 0, margin = margin(b = 6)),
      plot.caption = element_text(size = base_size - 2, color = pal_real_nature$text, hjust = 1),
      strip.background = element_blank(),
      strip.text = element_text(size = base_size + 1, face = "bold", color = "black"),
      plot.margin = margin(6, 6, 6, 6),
      complete = TRUE
    )
}

theme_real_data_nature_compact <- function(base_size = 11, base_family = "Arial") {
  theme_real_data_nature(base_size = base_size, base_family = base_family) +
    theme(
      axis.title = element_text(size = base_size + 1),
      axis.text = element_text(size = base_size),
      legend.text = element_text(size = base_size - 1),
      legend.title = element_text(size = base_size),
      plot.title = element_text(size = base_size + 5)
    )
}

save_real_data_nature <- function(path, plot, width = 7, height = 5, dpi = 600) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  base <- sub("\\.[^.]+$", "", path)

  ggsave(
    filename = paste0(base, ".pdf"),
    plot = plot,
    width = width,
    height = height,
    device = grDevices::cairo_pdf,
    bg = "white"
  )

  ggsave(
    filename = paste0(base, ".png"),
    plot = plot,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )

  grDevices::tiff(
    filename = paste0(base, ".tiff"),
    width = width,
    height = height,
    units = "in",
    res = dpi,
    compression = "lzw",
    bg = "white"
  )
  print(plot)
  grDevices::dev.off()
}

normalize_deg_table <- function(tbl) {
  if (!"gene" %in% names(tbl) && "Gene" %in% names(tbl)) {
    tbl$gene <- tbl$Gene
  }
  if (!"gene" %in% names(tbl) && !is.null(rownames(tbl))) {
    tbl$gene <- rownames(tbl)
  }
  tbl
}

clean_module_label <- function(x) {
  paste0(toupper(substr(x, 1, 1)), substring(x, 2))
}

clean_cell_state_label <- function(x) {
  x <- gsub("_", " ", x)
  x <- gsub("Kupffer Macrophages", "Kupffer / macrophages", x)
  x <- gsub("HSC Myofibroblasts", "HSC / myofibroblasts", x)
  x <- gsub("LSEC Endothelial", "LSEC / endothelial", x)
  x <- gsub("NK T cells", "NK / T cells", x)
  x <- gsub("^B cells$", "B cells", x, ignore.case = TRUE)
  x <- gsub("^unknown$", "Unknown", x, ignore.case = TRUE)
  x
}

significance_stars <- function(q) {
  dplyr::case_when(
    is.na(q) ~ "",
    q < 1e-3 ~ "***",
    q < 0.05 ~ "*",
    TRUE ~ "ns"
  )
}

module_palette <- c(
  brown = pal_real_nature$brown,
  red = pal_real_nature$red,
  turquoise = pal_real_nature$turquoise,
  blue = pal_real_nature$blue,
  green = pal_real_nature$green,
  yellow = pal_real_nature$yellow,
  black = pal_real_nature$black
)

supplementary_figure_registry <- tibble::tribble(
  ~supp_figure, ~current_asset, ~target_script, ~status,
  "S1", "FigX_A_functional_anchor_dotplot_Optimized_v3.pdf", "real_data_nature_supp_S1_functional_anchor.R", "pending_restyle",
  "S2", "FigX_B_MEbrown_signature_barplot_Optimized_v3.pdf", "real_data_nature_supp_S2_signature_characterization.R", "pending_restyle",
  "S3", "FigX_C_external_signature_trends_Optimized_v3.pdf", "real_data_nature_supp_S3_external_trends.R", "pending_restyle",
  "S4", "FigS4_scRNA_Anchoring_GSE202379_Optimized_v3.pdf", "real_data_nature_supp_S4_contextual_localization.R", "pending_restyle",
  "S5", "FigS5_ALD_Spectrum_Heatmap_Optimized_v3.pdf", "real_data_nature_supp_S5_stage_heatmap.R", "pending_restyle",
  "S6", "FigS9A_summary_enrichment_dotplot_Optimized_v3.pdf", "real_data_nature_supp_S6_virtual_ko.R", "pending_restyle",
  "S7", "FigS7A_DEG_threshold_sensitivity_counts_Optimized_v3.pdf", "real_data_nature_supp_S7_sensitivity.R", "pending_restyle",
  "S8", "FigS8_External_AH_Bulk_Corroboration_Optimized_v3.pdf", "real_data_nature_supp_S8_external_AH_bulk.R", "pending_restyle",
  "S9", "FigS9_Longitudinal_AH_Optimized_v3.pdf", "real_data_nature_supp_S9_longitudinal_AH.R", "pending_restyle",
  "S10", "Fig7_Orthogonal_Support_Optimized_v3.pdf", "real_data_nature_supp_S10_orthogonal_support.R", "pending_restyle"
)
