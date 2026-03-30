##############################################################
# Fix Fig 1 (Venn clipping, Volcano labels, legend truncation)
# Fix Fig 6 (NA â†?Variable pattern name)
##############################################################


suppressMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(ggrepel)
  library(forcats)
})

out_dir    <- "MASLD_ALD/output/data"
tab_dir    <- "MASLD_ALD/output/tables"
submit_dir <- "MASLD_ALD/manuscript/submit_JHEP_Elsevier/figures"

pal <- list(
  up = "#CC3333", down = "#3366CC", grey = "grey80",
  brown = "#8C4A2F", teal = "#00CED1", purple = "#984EA3",
  orange = "#FF7F00", green = "#4DAF4A"
)

theme_jhep <- function(base_size = 14) {
  theme_classic(base_size = base_size) %+replace%
    theme(
      plot.title    = element_text(face = "bold", size = base_size + 2, hjust = 0),
      axis.title    = element_text(size = base_size),
      axis.text     = element_text(size = base_size - 1),
      legend.text   = element_text(size = base_size - 2),
      legend.title  = element_text(size = base_size - 1),
      legend.key.size = unit(0.35, "cm"),
      strip.text    = element_text(size = base_size - 1, face = "bold"),
      plot.margin   = margin(8, 8, 8, 8)
    )
}

deg_res <- readRDS(file.path(out_dir, "DEG_results.rds"))

##############################################################
# FIG 1: Complete redo
##############################################################
cat("--- Fixing Fig 1 ---\n")

# ============ 1A: Venn â€?use manual drawing instead of ggVennDiagram ============
n_masld_only <- length(setdiff(deg_res$masld$sig_genes, deg_res$ald$sig_genes))
n_ald_only   <- length(setdiff(deg_res$ald$sig_genes, deg_res$masld$sig_genes))
n_shared     <- length(intersect(deg_res$masld$sig_genes, deg_res$ald$sig_genes))
n_masld      <- length(deg_res$masld$sig_genes)
n_ald        <- length(deg_res$ald$sig_genes)

# Manual Venn with ggplot2 â€?no clipping issues
library(ggforce)

# Circle coordinates
cx1 <- -0.35; cy1 <- 0; r1 <- 1.0   # MASLD (left)
cx2 <-  0.35; cy2 <- 0; r2 <- 0.85  # ALD (right)

circle_df <- data.frame(
  x0 = c(cx1, cx2), y0 = c(cy1, cy2), r = c(r1, r2),
  grp = c("MASLD", "ALD"),
  fill_col = c(alpha(pal$down, 0.25), alpha(pal$up, 0.25)),
  border_col = c(pal$down, pal$up)
)

p1a <- ggplot() +
  geom_circle(data = circle_df, aes(x0 = x0, y0 = y0, r = r, fill = grp, color = grp),
              linewidth = 1.2, alpha = 0.25) +
  scale_fill_manual(values = c("MASLD" = pal$down, "ALD" = pal$up)) +
  scale_color_manual(values = c("MASLD" = pal$down, "ALD" = pal$up)) +
  # Numbers
  annotate("text", x = cx1 - 0.45, y = 0, size = 6, fontface = "bold",
           label = format(n_masld_only, big.mark = ","), color = pal$down) +
  annotate("text", x = cx1 - 0.45, y = -0.25, size = 3.5,
           label = paste0("(", round(100*n_masld_only/(n_masld_only+n_ald_only+n_shared)), "%)"),
           color = "grey30") +
  annotate("text", x = 0, y = 0, size = 6, fontface = "bold",
           label = format(n_shared, big.mark = ","), color = "grey20") +
  annotate("text", x = 0, y = -0.25, size = 3.5,
           label = paste0("(", round(100*n_shared/(n_masld_only+n_ald_only+n_shared)), "%)"),
           color = "grey30") +
  annotate("text", x = cx2 + 0.45, y = 0, size = 6, fontface = "bold",
           label = format(n_ald_only, big.mark = ","), color = pal$up) +
  annotate("text", x = cx2 + 0.45, y = -0.25, size = 3.5,
           label = paste0("(", round(100*n_ald_only/(n_masld_only+n_ald_only+n_shared)), "%)"),
           color = "grey30") +
  # Labels outside circles â€?spread apart to avoid overlap
  annotate("text", x = cx1 - 0.55, y = 1.25, size = 3.8, fontface = "bold",
           label = "MASLD-spectrum proxy\n(GSE135251)", color = pal$down,
           lineheight = 0.9) +
  annotate("text", x = cx2 + 0.55, y = 1.25, size = 3.8, fontface = "bold",
           label = "AH-dominant ALD\n(GSE28619)", color = pal$up,
           lineheight = 0.9) +
  coord_fixed(xlim = c(-1.55, 1.45), ylim = c(-1.2, 1.5), clip = "off") +
  labs(tag = "A") +
  theme_void() +
  theme(
    plot.tag = element_text(face = "bold", size = 18),
    plot.margin = margin(10, 10, 10, 10),
    legend.position = "none"
  )

# ============ 1B: Volcano â€?force-label hub genes ============
shared_genes <- deg_res$shared_fc$gene
hub_genes <- c("AQP1", "LTBP2", "EFEMP1", "TREM2", "AKR1B10",
               "C3AR1", "CDH6", "SGPP1")

masld_full <- deg_res$masld$full
if (is.null(masld_full)) masld_full <- deg_res$masld$deg_table

vdf <- masld_full
if (!"gene" %in% names(vdf) && "Gene" %in% names(vdf)) vdf$gene <- vdf$Gene
if (!"gene" %in% names(vdf) && !is.null(rownames(vdf))) vdf$gene <- rownames(vdf)

vdf <- vdf %>%
  mutate(
    sig = !is.na(adj.P.Val) & adj.P.Val < 0.05 & abs(logFC) >= log2(1.2),
    category = case_when(
      !sig ~ "NS",
      gene %in% shared_genes & logFC > 0 ~ "Shared Up",
      gene %in% shared_genes & logFC < 0 ~ "Shared Down",
      logFC > 0 ~ "MASLD Up",
      TRUE ~ "MASLD Down"
    ),
    neglog10p = -log10(pmax(adj.P.Val, 1e-300))
  )

# Force-label hub genes even if not significant
# They will appear as triangles regardless
hub_in_data <- vdf %>% filter(gene %in% hub_genes)
cat("  Hub genes found in data:", nrow(hub_in_data), "\n")
cat("  Hub genes:", paste(hub_in_data$gene, collapse=", "), "\n")
cat("  Significant hub genes:", sum(hub_in_data$sig), "\n")

# Label: all hub genes + top 3 by significance from shared
top_shared <- vdf %>%
  filter(category %in% c("Shared Up", "Shared Down")) %>%
  arrange(adj.P.Val) %>%
  slice(1:3)
label_df <- bind_rows(hub_in_data, top_shared) %>% distinct(gene, .keep_all = TRUE)

col_map <- c(
  "NS"         = "grey88",
  "Shared Up"  = pal$up,
  "Shared Down"= pal$down,
  "MASLD Up"   = "#FFBB88",
  "MASLD Down" = "#AACCEE"
)

p1b <- ggplot(vdf, aes(logFC, neglog10p, color = category)) +
  geom_point(size = 0.3, alpha = 0.3) +
  geom_point(data = filter(vdf, category %in% c("Shared Up","Shared Down")),
             size = 0.6, alpha = 0.6) +
  # Hub genes: always visible as triangles
  geom_point(data = hub_in_data, size = 2.2, alpha = 1, shape = 17,
             color = pal$brown) +
  geom_label_repel(
    data = label_df, aes(label = gene),
    size = 3, max.overlaps = 30, show.legend = FALSE,
    label.padding = unit(0.1, "lines"), segment.size = 0.3,
    fontface = "italic", fill = alpha("white", 0.85),
    min.segment.length = 0, force = 3
  ) +
  scale_color_manual(values = col_map, name = NULL) +
  geom_vline(xintercept = c(-log2(1.2), log2(1.2)),
             linetype = "dashed", color = "grey50", linewidth = 0.3) +
  geom_hline(yintercept = -log10(0.05),
             linetype = "dashed", color = "grey50", linewidth = 0.3) +
  labs(tag = "B",
       x = expression(log[2]~"Fold Change"),
       y = expression(-log[10]~"FDR")) +
  theme_jhep(13) +
  theme(
    plot.tag = element_text(face = "bold", size = 18),
    legend.position = "bottom",
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(-5, 0, 0, 0)
  ) +
  guides(color = guide_legend(nrow = 1, override.aes = list(size = 2.5, alpha = 1)))

# ============ 1C: Directionality bar â€?fix legend ============
shared_total <- nrow(deg_res$shared_fc)
both_up    <- sum(deg_res$shared_fc$direction == "Both_Up", na.rm = TRUE)
both_down  <- sum(deg_res$shared_fc$direction == "Both_Down", na.rm = TRUE)
discordant <- sum(deg_res$shared_fc$direction == "Discordant", na.rm = TRUE)
concordant_pct <- 100 * (both_up + both_down) / shared_total

dir_df <- data.frame(
  direction = factor(c("Up", "Down", "Discordant"),
                     levels = c("Up", "Down", "Discordant")),
  n = c(both_up, both_down, discordant)
)
dir_df$pct <- 100 * dir_df$n / sum(dir_df$n)
dir_df$label <- paste0(dir_df$n, "\n(", sprintf("%.1f%%", dir_df$pct), ")")

p1c <- ggplot(dir_df, aes(x = "Shared\nDEGs", y = n, fill = direction)) +
  geom_col(width = 0.55, color = "white", linewidth = 0.4) +
  geom_text(aes(label = label), position = position_stack(vjust = 0.5),
            size = 3.5, lineheight = 0.9) +
  scale_fill_manual(
    values = c("Up" = pal$up, "Down" = pal$down, "Discordant" = "grey65"),
    name = NULL
  ) +
  labs(tag = "C",
       subtitle = paste0("n=", format(shared_total, big.mark = ","),
                         "\nconcordant ", sprintf("%.1f%%", concordant_pct)),
       x = NULL, y = "Number of genes") +
  theme_jhep(13) +
  theme(
    plot.tag = element_text(face = "bold", size = 18),
    legend.position = "bottom"
  )

fig1 <- p1a + p1b + p1c + plot_layout(widths = c(1.1, 1.3, 0.5))
ggsave(file.path(submit_dir, "Fig1_DEG_Landscape.pdf"), fig1,
       width = 16, height = 6.5, dpi = 300)
cat("  Saved Fig1_DEG_Landscape.pdf\n")


##############################################################
# FIG 6: Fix "Variable" pattern name
##############################################################
cat("--- Fixing Fig 6 ---\n")

ald_pattern <- read.csv(file.path(tab_dir, "ALD_spectrum_pattern.csv"))

# Count patterns â€?use actual names from data
pattern_counts <- ald_pattern %>%
  count(pattern) %>%
  mutate(
    pct = 100 * n / sum(n),
    label = paste0(n, " (", sprintf("%.0f%%", pct), ")"),
    pattern_clean = case_when(
      pattern == "Progressive_up"   ~ "Progressive increase",
      pattern == "Progressive_down" ~ "Progressive decrease",
      pattern == "AH_peak"          ~ "AH peak",
      pattern == "Cirrhosis_peak"   ~ "Cirrhosis enriched",
      pattern == "Variable"         ~ "Non-monotonic",
      TRUE ~ pattern
    ),
    pattern_clean = factor(pattern_clean,
                           levels = c("Progressive decrease", "Non-monotonic",
                                      "Cirrhosis enriched", "AH peak",
                                      "Progressive increase"))
  )

pattern_colors <- c(
  "Progressive increase" = pal$up,
  "AH peak"              = pal$teal,
  "Cirrhosis enriched"   = pal$purple,
  "Non-monotonic"        = "grey65",
  "Progressive decrease"  = pal$down
)

p6a <- ggplot(pattern_counts, aes(x = pct, y = pattern_clean, fill = pattern_clean)) +
  geom_col(width = 0.6, color = "white", linewidth = 0.3) +
  geom_text(aes(label = label), hjust = -0.05, size = 3.8) +
  scale_fill_manual(values = pattern_colors) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(tag = "A", x = "% of ALD-specific DEGs", y = NULL,
       title = "ALD-specific DEG trajectory classes (GSE103580)") +
  theme_jhep(13) +
  theme(legend.position = "none",
        plot.tag = element_text(face = "bold", size = 18))

# 6B: Representative gene trajectories
rep_genes <- list(
  "Progressive_up"   = c("COL1A1", "COL3A1", "SPP1", "ANXA2P2"),
  "AH_peak"          = c("SAA1", "LCN2", "TXN", "S100A9"),
  "Cirrhosis_peak"   = c("FNTA", "MYH11", "ACTA2"),
  "Progressive_down" = c("IDO2", "HAAO", "AADAT", "SLC16A10")
)

traj_df <- data.frame()
for (pat in names(rep_genes)) {
  candidates <- rep_genes[[pat]]
  available <- ald_pattern %>% filter(gene %in% candidates & pattern == pat)
  if (nrow(available) == 0) {
    available <- ald_pattern %>%
      filter(pattern == pat) %>%
      mutate(var = (ALD_Steatosis - ALD_AH)^2 + (ALD_AH - ALD_Cirrhosis)^2) %>%
      arrange(desc(var)) %>%
      slice(1:2)
  } else {
    available <- available %>% slice(1:2)
  }
  if (nrow(available) > 0) traj_df <- bind_rows(traj_df, available)
}

traj_long <- traj_df %>%
  select(gene, pattern, ALD_Steatosis, ALD_AH, ALD_Cirrhosis) %>%
  pivot_longer(cols = starts_with("ALD_"), names_to = "stage", values_to = "expr") %>%
  mutate(
    stage = gsub("ALD_", "", stage),
    stage = factor(stage, levels = c("Steatosis", "AH", "Cirrhosis")),
    pattern_label = case_when(
      pattern == "Progressive_up"   ~ "Progressive increase",
      pattern == "AH_peak"          ~ "AH peak",
      pattern == "Cirrhosis_peak"   ~ "Cirrhosis enriched",
      pattern == "Progressive_down" ~ "Progressive decrease"
    ),
    pattern_label = factor(pattern_label,
                           levels = c("Progressive increase", "AH peak",
                                      "Cirrhosis enriched", "Progressive decrease"))
  )

p6b <- ggplot(traj_long, aes(x = stage, y = expr, group = gene, color = gene)) +
  facet_wrap(~pattern_label, scales = "free_y", nrow = 1) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.8) +
  geom_text_repel(
    data = traj_long %>% filter(stage == "Cirrhosis"),
    aes(label = gene), size = 3.5, fontface = "italic",
    nudge_x = 0.2, direction = "y", hjust = 0,
    segment.size = 0.2, show.legend = FALSE, max.overlaps = 10
  ) +
  labs(tag = "B", x = NULL, y = "Mean expression",
       title = "Representative gene trajectories") +
  theme_jhep(12) +
  theme(
    plot.tag = element_text(face = "bold", size = 18),
    legend.position = "none",
    axis.text.x = element_text(angle = 30, hjust = 1)
  )

fig6 <- p6a / p6b + plot_layout(heights = c(0.4, 0.6))
ggsave(file.path(submit_dir, "Fig6_ALD_Spectrum.pdf"), fig6,
       width = 14, height = 8.5, dpi = 300)
cat("  Saved Fig6_ALD_Spectrum.pdf\n")

cat("\n=== Fig 1 and Fig 6 fixed ===\n")
