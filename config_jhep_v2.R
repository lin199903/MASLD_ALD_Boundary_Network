##############################################################
# config_jhep_v2.R �?Unified publication style for JHEP v2
# Inspired by OTUD4_Readout_Refactor/config.R + submission_pack
# Usage: source("scripts/config_jhep_v2.R") at top of any plot script
##############################################################

# ── Colour palette ────────────────────────────────────────────
pal <- list(
  blue     = "#3C5488",   # deep blue  (Nature-style)
  red      = "#E64B35",   # muted red
  grey     = "#999999",   # neutral grey
  cyan     = "#4DBBD5",   # teal/cyan
  brown    = "#8C510A",   # WGCNA brown �?earthy
  brown_lt = "#D8B365",   # light brown
  green    = "#00A087",   # muted green (Nature-style)
  orange   = "#F39B7F",   # soft orange
  purple   = "#8491B4",   # lavender-grey
  gold     = "#B09C85",   # warm tan
  black    = "#333333",   # near-black for text/lines

  # Semantic aliases
  up       = "#E64B35",
  down     = "#3C5488",
  ns       = "#DDDDDD",
  shared_up   = "#E64B35",
  shared_down = "#3C5488",
  masld_up    = "#F39B7F",
  masld_down  = "#91B3D7",

  # Fibrosis stage gradient (green �?dark green)
  fib = c(F0 = "#E8F5E9", F1 = "#A5D6A7", F2 = "#66BB6A",
          F3 = "#2E7D32", F4 = "#1B5E20")
)

# ── Theme ─────────────────────────────────────────────────────
theme_pub <- function(base_size = 13) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      # Grid
      panel.grid.minor   = ggplot2::element_blank(),
      panel.grid.major   = ggplot2::element_line(color = "grey92", linewidth = 0.3),
      panel.border       = ggplot2::element_rect(color = "grey40", linewidth = 0.5),

      # Strip (facets)
      strip.background   = ggplot2::element_rect(fill = "grey95", color = NA),
      strip.text         = ggplot2::element_text(size = base_size - 1, face = "bold",
                                                  margin = ggplot2::margin(4, 0, 4, 0)),

      # Text
      plot.title         = ggplot2::element_text(size = base_size + 1, face = "bold",
                                                  margin = ggplot2::margin(b = 4)),
      plot.subtitle      = ggplot2::element_text(size = base_size - 2, color = "grey35"),
      axis.title         = ggplot2::element_text(size = base_size),
      axis.text          = ggplot2::element_text(size = base_size - 1.5, color = "grey20"),

      # Legend
      legend.background  = ggplot2::element_rect(fill = "transparent"),
      legend.key         = ggplot2::element_rect(fill = "transparent"),
      legend.title       = ggplot2::element_text(size = base_size - 1.5, face = "bold"),
      legend.text        = ggplot2::element_text(size = base_size - 2),
      legend.key.size    = ggplot2::unit(0.4, "cm"),

      # Panel tag (A, B, C)
      plot.tag           = ggplot2::element_text(size = 14, face = "bold"),

      # Margins
      plot.margin        = ggplot2::margin(t = 6, r = 8, b = 6, l = 6)
    )
}

# ── Save helper ───────────────────────────────────────────────
PLOT_DPI <- 300

save_plot <- function(path, plot, width = 7, height = 5, dpi = PLOT_DPI) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  # Strip extension if present
  base <- sub("\\.[^.]+$", "", path)
  ggplot2::ggsave(paste0(base, ".pdf"), plot, width = width, height = height,
                  device = grDevices::cairo_pdf)
  ggplot2::ggsave(paste0(base, ".png"), plot, width = width, height = height, dpi = dpi)
  message("Saved: ", base, ".pdf + .png")
}

# ── Point size defaults ───────────────────────────────────────
PT_SIZE      <- 2.0    # default geom_point size
PT_ALPHA     <- 0.65   # default point alpha
BOX_WIDTH    <- 0.45   # boxplot width
LABEL_SIZE   <- 3.5    # geom_text / geom_label size
TAG_SIZE     <- 14     # plot.tag size (A, B, C)

cat("config_jhep_v2.R loaded �?theme_pub + pal + save_plot ready\n")
