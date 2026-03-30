##############################################################
# MASLD-ALD Study
# Script 08b: Upgraded main manuscript figures (v2.0)
# - Fig 1: 3-panel (Venn + Volcano + Bar)
# - Fig 2: Larger fonts for print readability
##############################################################


suppressMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  library(ggVennDiagram)
  library(ggrepel)
})

out_dir <- "MASLD_ALD/output/data"
fig_dir <- "MASLD_ALD/output/figures"
submit_dir <- "MASLD_ALD/manuscript/submit_JHEP_Elsevier/figures"

deg_res <- readRDS(file.path(out_dir, "DEG_results.rds"))
pres_df <- read.csv(file.path(out_dir, "module_preservation_summary.csv"))

##############################################################
# UPGRADED Figure 1: Venn + Volcano (MASLD) + Bar
# 3-panel layout: A (Venn), B (Volcano), C (Directionality)
##############################################################

# --- Panel A: Venn ---
venn_data <- list(
  MASLD = deg_res$masld$sig_genes,
  ALD   = deg_res$ald$sig_genes
)

p1a <- ggVennDiagram(
  venn_data,
  label_alpha = 0,
  category.names = c("MASLD-spectrum proxy\n(GSE135251)", "AH-dominant ALD\n(GSE28619)")
) +
  scale_fill_gradient(low = "#DDEEFF", high = "#3366CC") +
  scale_color_manual(values = c("#3366CC", "#CC3333")) +
  labs(title = "A") +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 14)
  )

# --- Panel B: Volcano plot (MASLD side, with shared genes highlighted) ---
shared_genes <- deg_res$shared_fc$gene

# Try to access the full DEG data
# The deg_res structure may vary; try common field names
masld_full <- NULL
if (!is.null(deg_res$masld$full)) {
  masld_full <- deg_res$masld$full
} else if (!is.null(deg_res$masld$deg_table)) {
  masld_full <- deg_res$masld$deg_table
} else if (!is.null(deg_res$masld_full)) {
  masld_full <- deg_res$masld_full
}

if (!is.null(masld_full)) {
  # Prepare volcano data
  vdf <- masld_full
  if (!"gene" %in% names(vdf) && "Gene" %in% names(vdf)) vdf$gene <- vdf$Gene
  if (!"gene" %in% names(vdf) && !is.null(rownames(vdf))) vdf$gene <- rownames(vdf)
  if (!"sig" %in% names(vdf)) {
    vdf$sig <- !is.na(vdf$adj.P.Val) & vdf$adj.P.Val < 0.05 &
               abs(vdf$logFC) >= log2(1.2)
  }

  vdf <- vdf %>%
    mutate(
      category = case_when(
        !sig ~ "NS",
        gene %in% shared_genes & logFC > 0 ~ "Shared Up",
        gene %in% shared_genes & logFC < 0 ~ "Shared Down",
        logFC > 0 ~ "MASLD-specific Up",
        TRUE ~ "MASLD-specific Down"
      ),
      neglog10p = -log10(pmax(adj.P.Val, 1e-300))
    )

  # Top genes to label
  top_shared <- vdf %>%
    filter(category %in% c("Shared Up", "Shared Down")) %>%
    arrange(adj.P.Val) %>%
    slice(1:8)
  top_specific <- vdf %>%
    filter(category %in% c("MASLD-specific Up", "MASLD-specific Down")) %>%
    arrange(adj.P.Val) %>%
    slice(1:4)
  label_genes <- bind_rows(top_shared, top_specific)

  col_map <- c(
    "NS"                  = "grey85",
    "Shared Up"           = "#CC3333",
    "Shared Down"         = "#3366CC",
    "MASLD-specific Up"   = "#FFBB88",
    "MASLD-specific Down" = "#AACCEE"
  )

  p1b <- ggplot(vdf, aes(x = logFC, y = neglog10p, color = category)) +
    geom_point(size = 0.4, alpha = 0.4) +
    geom_point(data = vdf %>% filter(category %in% c("Shared Up", "Shared Down")),
               size = 0.7, alpha = 0.7) +
    geom_label_repel(
      data = label_genes,
      aes(label = gene),
      size = 2.5,
      max.overlaps = 20,
      show.legend = FALSE,
      label.padding = unit(0.12, "lines"),
      segment.size = 0.3
    ) +
    scale_color_manual(values = col_map, name = NULL) +
    geom_vline(xintercept = c(-log2(1.2), log2(1.2)),
               linetype = "dashed", color = "grey50", linewidth = 0.35) +
    geom_hline(yintercept = -log10(0.05),
               linetype = "dashed", color = "grey50", linewidth = 0.35) +
    labs(
      title = "B",
      x = expression(log[2]~"Fold Change"),
      y = expression(-log[10]~"FDR")
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      legend.position = "bottom",
      legend.key.size = unit(0.3, "cm"),
      legend.text = element_text(size = 7)
    ) +
    guides(color = guide_legend(nrow = 2, override.aes = list(size = 2, alpha = 1)))

} else {
  # Fallback: if full DEG table not available, create placeholder
  p1b <- ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = "Volcano plot\n(requires deg_res$masld$full)",
             size = 4) +
    theme_void() +
    labs(title = "B") +
    theme(plot.title = element_text(face = "bold", size = 14))
  cat("WARNING: Full DEG table not found in deg_res. Using placeholder for volcano.\n")
  cat("Available fields in deg_res$masld:", paste(names(deg_res$masld), collapse = ", "), "\n")
}

# --- Panel C: Directionality bar ---
shared_total <- nrow(deg_res$shared_fc)
both_up   <- sum(deg_res$shared_fc$direction == "Both_Up", na.rm = TRUE)
both_down <- sum(deg_res$shared_fc$direction == "Both_Down", na.rm = TRUE)
discordant <- sum(deg_res$shared_fc$direction == "Discordant", na.rm = TRUE)
concordant <- both_up + both_down
concordant_pct <- 100 * concordant / shared_total

dir_df <- data.frame(
  direction = factor(c("Concordant Up", "Concordant Down", "Discordant"),
                     levels = c("Concordant Up", "Concordant Down", "Discordant")),
  n = c(both_up, both_down, discordant)
)
dir_df$pct <- 100 * dir_df$n / sum(dir_df$n)
dir_df$label <- paste0(dir_df$n, "\n(", sprintf("%.1f%%", dir_df$pct), ")")

p1c <- ggplot(dir_df, aes(x = "Shared\nDEGs", y = n, fill = direction)) +
  geom_col(width = 0.55, color = "white", linewidth = 0.4) +
  geom_text(aes(label = label), position = position_stack(vjust = 0.5),
            size = 3.2, lineheight = 0.9) +
  scale_fill_manual(
    values = c("Concordant Up" = "#CC3333", "Concordant Down" = "#3366CC",
               "Discordant" = "#999999"),
    name = NULL
  ) +
  labs(
    title = "C",
    subtitle = paste0("n=", format(shared_total, big.mark = ","),
                      "; concordant ", sprintf("%.1f%%", concordant_pct)),
    x = NULL, y = "Number of genes"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    legend.position = "bottom",
    legend.key.size = unit(0.3, "cm"),
    legend.text = element_text(size = 8)
  )

# --- Combine ---
fig1_new <- p1a + p1b + p1c + plot_layout(widths = c(1, 1.3, 0.7))

ggsave(file.path(fig_dir, "Fig1_DEG_Venn_Volcano_Bar.pdf"), fig1_new,
       width = 14, height = 5.5, dpi = 300)
file.copy(file.path(fig_dir, "Fig1_DEG_Venn_Volcano_Bar.pdf"),
          file.path(submit_dir, "Fig1_DEG_Venn_Bar.pdf"), overwrite = TRUE)
cat("Saved: Fig1_DEG_Venn_Volcano_Bar.pdf (also copied to submission figures)\n")


##############################################################
# UPGRADED Figure 2: Module preservation with larger fonts
##############################################################
pres_plot_df <- pres_df %>%
  arrange(Zsummary) %>%
  mutate(
    module = factor(module, levels = module),
    is_brown = module == "brown"
  )

x_max <- max(12, max(pres_plot_df$Zsummary, na.rm = TRUE) + 1.5)

p2_new <- ggplot(pres_plot_df, aes(x = Zsummary, y = module)) +
  geom_segment(aes(x = 0, xend = Zsummary, y = module, yend = module),
               linewidth = 1.0, color = "grey75") +
  geom_point(
    aes(fill = is_brown),
    shape = 21, size = 5, color = "black", stroke = 0.4
  ) +
  geom_vline(
    xintercept = 2, linetype = "dashed", color = "#CC9900", linewidth = 0.8
  ) +
  geom_vline(
    xintercept = 10, linetype = "dashed", color = "#009933", linewidth = 0.8
  ) +
  annotate("text", x = 2, y = 0.4, label = "Z = 2\n(borderline)",
           color = "#CC9900", size = 3.5, hjust = -0.1, fontface = "italic") +
  annotate("text", x = 10, y = 0.4, label = "Z = 10\n(strong)",
           color = "#009933", size = 3.5, hjust = -0.1, fontface = "italic") +
  geom_text(
    data = pres_plot_df %>% filter(module == "brown"),
    aes(label = paste0("brown (Z = ", sprintf("%.1f", Zsummary), ")")),
    nudge_x = 0.5, size = 4.5, fontface = "bold", color = "#6B3E2E", hjust = 0
  ) +
  scale_fill_manual(values = c("TRUE" = "#8C4A2F", "FALSE" = "grey55")) +
  scale_x_continuous(limits = c(0, x_max), expand = expansion(mult = c(0, 0.03))) +
  labs(
    title = "MASLD module preservation in AH-dominant ALD",
    x = "Z-summary preservation score",
    y = "MASLD-derived module"
  ) +
  theme_classic(base_size = 13) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 14),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 11)
  )

ggsave(file.path(fig_dir, "Fig2_Module_Preservation_v2.pdf"), p2_new,
       width = 8, height = 5, dpi = 300)
file.copy(file.path(fig_dir, "Fig2_Module_Preservation_v2.pdf"),
          file.path(submit_dir, "Fig2_Module_Preservation.pdf"), overwrite = TRUE)
cat("Saved: Fig2_Module_Preservation_v2.pdf (also copied to submission figures)\n")

cat("\n=== All upgraded figures saved ===\n")
