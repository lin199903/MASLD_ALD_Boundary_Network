##############################################################################
# 09_fig8_conceptual_schematic.R
# Figure 8: Selective Downstream Convergence �?Conceptual Schematic
# MASLD-ALD cross-etiology paper for JHEP Reports
##############################################################################

library(ggplot2)
library(grid)

# ── colour palette ──────────────────────────────────────────────────────────
col_masld   <- "#5B7FA5"   # steel blue
col_ald     <- "#C27264"   # muted coral / terracotta
col_center  <- "#D4A843"   # gold / amber
col_center_fill <- "#FDF0D0"  # very light amber for central box fill
col_bottom  <- "#8C8C8C"   # neutral grey for bottom box
col_arrow   <- "#4A4A4A"   # dark grey arrows
col_bg      <- "white"

# ── canvas dimensions (arbitrary coordinate system 0-10) ────────────────────
# Top boxes:     y ~ 8.0�?.2
# Central box:   y ~ 4.5�?.5
# Bottom box:    y ~ 1.5�?.7
# Arrows fill the gaps

# ── helper: rounded-rect-like boxes via geom_rect + geom_label ─────────────

p <- ggplot() +
  coord_cartesian(xlim = c(0, 10), ylim = c(0, 10), expand = FALSE) +
  theme_void() +
  theme(
    plot.background  = element_rect(fill = col_bg, colour = NA),
    panel.background = element_rect(fill = col_bg, colour = NA),
    plot.margin = margin(8, 8, 8, 8, "pt")
  )

# ════════════════════════════════════════════════════════════════════════════
# TOP LAYER �?two etiology boxes
# ════════════════════════════════════════════════════════════════════════════

# --- MASLD box (left) ---
masld_x <- c(0.6, 4.5)
masld_y <- c(7.8, 9.6)

p <- p +
  # box fill
  geom_rect(aes(xmin = masld_x[1], xmax = masld_x[2],
                ymin = masld_y[1], ymax = masld_y[2]),
            fill = alpha(col_masld, 0.12), colour = col_masld,
            linewidth = 0.7) +
  # Title
 annotate("text", x = mean(masld_x), y = 9.30,
           label = "MASLD-specific programs",
           fontface = "bold", size = 5 * 0.352778, # convert pt to mm
           colour = col_masld) +
  # Subtitle
  annotate("text", x = mean(masld_x), y = 8.88,
           label = "Metabolism  |  Insulin signaling  |  Ubiquitin proteolysis",
           size = 3.6 * 0.352778, colour = "grey25") +
  # Annotation line
  annotate("text", x = mean(masld_x), y = 8.42,
           label = "5 / 7 modules NOT preserved  (Z \u2264 2)",
           size = 3 * 0.352778, colour = "grey45", fontface = "italic")

# --- ALD box (right) ---
ald_x <- c(5.5, 9.4)
ald_y <- c(7.8, 9.6)

p <- p +
  geom_rect(aes(xmin = ald_x[1], xmax = ald_x[2],
                ymin = ald_y[1], ymax = ald_y[2]),
            fill = alpha(col_ald, 0.12), colour = col_ald,
            linewidth = 0.7) +
  annotate("text", x = mean(ald_x), y = 9.30,
           label = "AH-dominant ALD-specific programs",
           fontface = "bold", size = 5 * 0.352778,
           colour = col_ald) +
  annotate("text", x = mean(ald_x), y = 8.88,
           label = "Tryptophan metabolism  |  Immune hubs (TYROBP, HCK)",
           size = 3.6 * 0.352778, colour = "grey25") +
  annotate("text", x = mean(ald_x), y = 8.42,
           label = "Stage-heterogeneous across ALD spectrum",
           size = 3 * 0.352778, colour = "grey45", fontface = "italic")

# ════════════════════════════════════════════════════════════════════════════
# CONVERGING ARROWS  (top boxes �?central box)
# ════════════════════════════════════════════════════════════════════════════

arrow_spec <- arrow(length = unit(0.18, "cm"), type = "closed")

# Left arrow: from MASLD box bottom-center �?central box top-left area
p <- p +
  geom_segment(aes(x = mean(masld_x), y = masld_y[1] - 0.05,
                   xend = 4.2,        yend = 6.85),
               colour = col_arrow, linewidth = 0.9,
               arrow = arrow_spec) +
  # Right arrow: from ALD box bottom-center �?central box top-right area
  geom_segment(aes(x = mean(ald_x), y = ald_y[1] - 0.05,
                   xend = 5.8,       yend = 6.85),
               colour = col_arrow, linewidth = 0.9,
               arrow = arrow_spec)

# Small "convergence" label between arrows
p <- p +
  annotate("text", x = 5.0, y = 7.45,
           label = "Selective convergence",
           size = 3.2 * 0.352778, colour = col_arrow, fontface = "bold.italic")

# ════════════════════════════════════════════════════════════════════════════
# MIDDLE LAYER �?Central fibrosis / ECM box  (highlighted)
# ════════════════════════════════════════════════════════════════════════════

ctr_x <- c(1.8, 8.2)
ctr_y <- c(4.2, 6.75)

p <- p +
  # Subtle outer glow (slightly larger rect behind)
  geom_rect(aes(xmin = ctr_x[1] - 0.12, xmax = ctr_x[2] + 0.12,
                ymin = ctr_y[1] - 0.10, ymax = ctr_y[2] + 0.10),
            fill = alpha(col_center, 0.10), colour = NA) +
  # Main box
 geom_rect(aes(xmin = ctr_x[1], xmax = ctr_x[2],
                ymin = ctr_y[1], ymax = ctr_y[2]),
            fill = col_center_fill, colour = col_center,
            linewidth = 1.0) +
  # Title
  annotate("text", x = 5.0, y = 6.38,
           label = "Shared fibrosis / ECM remodeling effector layer",
           fontface = "bold", size = 5.2 * 0.352778,
           colour = "#7A6420") +
  # Module identity
  annotate("text", x = 5.0, y = 5.92,
           label = "Brown module  (479 genes)",
           size = 4.2 * 0.352778, colour = "grey25") +
  # Preservation stats
  annotate("text", x = 5.0, y = 5.48,
           label = "Cross-platform  Z = 8.9    |    Same-platform  Z = 17.4",
           size = 3.5 * 0.352778, colour = "grey35") +
  # Hub genes
  annotate("text", x = 5.0, y = 5.00,
           label = "Hub genes:   AQP1  \u00B7  LTBP2  \u00B7  EFEMP1",
           size = 3.8 * 0.352778, colour = "#7A6420", fontface = "bold") +
  # Niche annotation
  annotate("text", x = 5.0, y = 4.55,
           label = "Stromal\u2013ductular niche   (HSC  r = 0.79,   Cholangiocyte  r = 0.85)",
           size = 3.2 * 0.352778, colour = "grey40", fontface = "italic")

# ════════════════════════════════════════════════════════════════════════════
# ARROW from central box �?bottom
# ════════════════════════════════════════════════════════════════════════════

p <- p +
  geom_segment(aes(x = 5.0, y = ctr_y[1] - 0.05,
                   xend = 5.0, yend = 3.05),
               colour = col_arrow, linewidth = 0.9,
               arrow = arrow_spec)

# ════════════════════════════════════════════════════════════════════════════
# BOTTOM LAYER �?Interpretation framework
# ════════════════════════════════════════════════════════════════════════════

bot_x <- c(2.2, 7.8)
bot_y <- c(1.5, 2.95)

p <- p +
  geom_rect(aes(xmin = bot_x[1], xmax = bot_x[2],
                ymin = bot_y[1], ymax = bot_y[2]),
            fill = alpha(col_bottom, 0.06), colour = col_bottom,
            linewidth = 0.6, linetype = "dashed") +
  annotate("text", x = 5.0, y = 2.52,
           label = "Fibrosis-prioritised interpretation framework",
           fontface = "bold", size = 4.5 * 0.352778,
           colour = "grey30") +
  annotate("text", x = 5.0, y = 1.95,
           label = "Hypothesis-generating, not a direct MetALD molecular definition",
           size = 3 * 0.352778, colour = "grey50", fontface = "italic")

# ════════════════════════════════════════════════════════════════════════════
# Small decorative side labels for etiology axis
# ════════════════════════════════════════════════════════════════════════════

# Left vertical label
p <- p +
  annotate("text", x = 0.25, y = mean(c(masld_y[1], ctr_y[2])),
           label = "Divergent", angle = 90,
           size = 3 * 0.352778, colour = "grey60", fontface = "italic") +
  annotate("text", x = 0.25, y = mean(c(ctr_y[1], bot_y[2])),
           label = "Convergent", angle = 90,
           size = 3 * 0.352778, colour = "grey60", fontface = "italic")

# ════════════════════════════════════════════════════════════════════════════
# SAVE
# ════════════════════════════════════════════════════════════════════════════

out_dir1 <- "MASLD_ALD/output/figures"
out_dir2 <- "MASLD_ALD/manuscript/submit_JHEP_Elsevier/figures"

dir.create(out_dir1, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir2, recursive = TRUE, showWarnings = FALSE)

outfile1 <- file.path(out_dir1, "Fig8_Selective_Convergence.pdf")
outfile2 <- file.path(out_dir2, "Fig8_Selective_Convergence.pdf")

ggsave(outfile1, plot = p, width = 10, height = 7, dpi = 300, device = cairo_pdf)
message("Saved: ", outfile1)

file.copy(outfile1, outfile2, overwrite = TRUE)
message("Copied: ", outfile2)

message("Done �?Figure 8 conceptual schematic generated.")
