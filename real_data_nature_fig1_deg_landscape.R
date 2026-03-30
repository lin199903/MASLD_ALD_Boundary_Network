##############################################################
# real_data_nature_fig1_deg_landscape.R
#
# Nature-style redraw of Figure 1 using manuscript-grounded
# DEG results only.
##############################################################

source("MASLD_ALD/scripts/real_data_nature_theme.R")

cat("=== real_data_nature: Figure 1 ===\n")

deg_res <- readRDS(file.path(out_dir, "DEG_results.rds"))

masld_tbl <- normalize_deg_table(deg_res$masld$full)
ald_tbl <- normalize_deg_table(deg_res$ald$full)
shared_df <- deg_res$shared_fc

shared_genes <- shared_df$gene
hub_genes <- c("AQP1", "LTBP2", "EFEMP1", "TREM2", "AKR1B10")

masld_only_n <- length(setdiff(deg_res$masld$sig_genes, deg_res$ald$sig_genes))
ald_only_n <- length(setdiff(deg_res$ald$sig_genes, deg_res$masld$sig_genes))
shared_n <- length(intersect(deg_res$masld$sig_genes, deg_res$ald$sig_genes))

overview_df <- tibble::tibble(
  group = factor(
    c("MASLD\nSpecific", "Shared\nDEGs", "ALD\nSpecific"),
    levels = c("MASLD\nSpecific", "Shared\nDEGs", "ALD\nSpecific")
  ),
  n = c(masld_only_n, shared_n, ald_only_n),
  fill = c(pal_real_nature$masld, pal_real_nature$shared, pal_real_nature$ald)
)

pA <- ggplot(overview_df, aes(x = group, y = n)) +
  geom_col(aes(fill = fill), width = 0.6, color = "black", linewidth = 0.8, show.legend = FALSE) +
  geom_text(aes(label = scales::comma(n)), vjust = -0.28, size = 8.6 / .pt, fontface = "bold") +
  scale_fill_identity() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
  labs(
    title = "A. DEG Overlap Between MASLD and ALD",
    x = NULL,
    y = "Number of DEGs"
  ) +
  theme_real_data_nature(base_size = 13) +
  theme(
    axis.title.y = element_text(angle = 90, vjust = 0.5),
    axis.text.x = element_text(size = 14, face = "plain"),
    plot.margin = margin(6, 8, 6, 8)
  )

make_volcano_df <- function(tbl, cohort_label, cohort_color, other_color) {
  tbl %>%
    mutate(
      sig = !is.na(adj.P.Val) & adj.P.Val < 0.05 & abs(logFC) >= log2(1.2),
      neglog10p = -log10(pmax(adj.P.Val, 1e-300)),
      class = case_when(
        !sig ~ "NS",
        gene %in% shared_genes ~ "Shared",
        TRUE ~ cohort_label
      ),
      is_hub = gene %in% hub_genes
    ) %>%
    mutate(
      class = factor(class, levels = c("NS", "Shared", cohort_label)),
      class_fill = case_when(
        class == "NS" ~ pal_real_nature$ns,
        class == "Shared" ~ pal_real_nature$shared,
        TRUE ~ cohort_color
      ),
      label_fill = alpha("white", 0.90)
    )
}

masld_volcano <- make_volcano_df(masld_tbl, "MASLD specific", pal_real_nature$masld, pal_real_nature$shared)
ald_volcano <- make_volcano_df(ald_tbl, "ALD specific", pal_real_nature$ald, pal_real_nature$shared)

make_volcano_panel <- function(df, title_text, sig_label_color) {
  sig_up <- sum(df$sig & df$logFC > 0, na.rm = TRUE)
  sig_down <- sum(df$sig & df$logFC < 0, na.rm = TRUE)
  label_df <- df %>%
    filter(is_hub) %>%
    distinct(gene, .keep_all = TRUE)

  ggplot(df, aes(x = logFC, y = neglog10p)) +
    geom_point(data = subset(df, class == "NS"), color = pal_real_nature$ns, alpha = 0.35, size = 1.8) +
    geom_point(data = subset(df, class == "Shared"), color = pal_real_nature$shared, alpha = 0.72, size = 2.0) +
    geom_point(data = subset(df, class == levels(df$class)[3]), color = sig_label_color, alpha = 0.68, size = 2.1) +
    geom_point(data = subset(df, is_hub), color = pal_real_nature$shared_dark, fill = pal_real_nature$shared, shape = 21, stroke = 0.9, size = 3.4) +
    geom_vline(xintercept = c(-log2(1.2), log2(1.2)), linetype = "dashed", color = pal_real_nature$divider, linewidth = 0.8) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = pal_real_nature$divider, linewidth = 0.8) +
    geom_label_repel(
      data = label_df,
      aes(label = gene),
      size = 4.2 / .pt,
      fontface = "italic",
      fill = alpha("white", 0.92),
      label.size = 0.18,
      color = pal_real_nature$text,
      seed = 123,
      min.segment.length = 0,
      box.padding = 0.35,
      point.padding = 0.2,
      segment.size = 0.35,
      max.overlaps = 20
    ) +
    annotate(
      "label",
      x = Inf,
      y = Inf,
      label = paste0("Up: ", scales::comma(sig_up), "\nDown: ", scales::comma(sig_down)),
      hjust = 1.02,
      vjust = 1.10,
      fill = alpha("white", 0.96),
      size = 12 / .pt,
      linewidth = 0.3
    ) +
    labs(
      title = title_text,
      x = expression(log[2]~"Fold Change"),
      y = expression(-log[10]~"(adjusted P-value)")
    ) +
  theme_real_data_nature(base_size = 12) +
  theme(
    axis.title.y = element_text(angle = 90, vjust = 0.5),
    plot.margin = margin(6, 8, 6, 8)
  )
}

pB1 <- make_volcano_panel(masld_volcano, "B1. MASLD DEGs", pal_real_nature$masld)
pB2 <- make_volcano_panel(ald_volcano, "B2. ALD DEGs", pal_real_nature$ald)

dir_df <- tibble::tibble(
  direction = factor(
    c("Both Up", "Both Down", "Discordant"),
    levels = c("Both Up", "Both Down", "Discordant")
  ),
  n = c(
    sum(shared_df$direction == "Both_Up", na.rm = TRUE),
    sum(shared_df$direction == "Both_Down", na.rm = TRUE),
    sum(shared_df$direction == "Discordant", na.rm = TRUE)
  ),
  fill = c(pal_real_nature$up, pal_real_nature$down, "#7A8691")
) %>%
  mutate(pct = 100 * n / sum(n),
         label = paste0(scales::comma(n), "\n(", sprintf("%.1f%%", pct), ")"))

pC <- ggplot(dir_df, aes(x = direction, y = n)) +
  geom_col(aes(fill = fill), width = 0.58, color = "black", linewidth = 0.8, show.legend = FALSE) +
  geom_text(aes(label = label), vjust = -0.24, size = 8.0 / .pt, fontface = "bold") +
  scale_fill_identity() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
  labs(
    title = "C. Direction Consistency of Shared DEGs",
    x = NULL,
    y = "Number of Genes"
  ) +
  theme_real_data_nature(base_size = 13) +
  theme(
    axis.title.y = element_text(angle = 90, vjust = 0.5),
    plot.margin = margin(6, 8, 6, 8)
  )

fig1 <- (pA / (pB1 | pB2) / pC) +
  plot_layout(heights = c(0.82, 1.48, 0.98))

save_real_data_nature(
  file.path(real_data_nature_main_dir, "real_data_nature_Fig1_DEG_Landscape"),
  fig1,
  width = 11.8,
  height = 13.0
)

cat("Saved real_data_nature Figure 1 to ", real_data_nature_main_dir, "\n", sep = "")
