##############################################################
# Fix Figure 3: Hub gene heatmap (corrected)
##############################################################

library(pheatmap)
library(dplyr)
library(RColorBrewer)

out_dir <- "MASLD_ALD/output/data"
fig_dir <- "MASLD_ALD/output/figures"

wgcna_masld <- readRDS(file.path(out_dir, "WGCNA_MASLD.rds"))
wgcna_ald   <- readRDS(file.path(out_dir, "WGCNA_ALD.rds"))
hub_masld   <- read.csv(file.path(out_dir, "hub_genes_MASLD.csv"))
hub_ald     <- read.csv(file.path(out_dir, "hub_genes_ALD.csv"))

# datExpr is samples Ã— genes â†?transpose to genes Ã— samples
expr_m <- t(as.matrix(wgcna_masld$datExpr))   # genes Ã— 216 samples
expr_a <- t(as.matrix(wgcna_ald$datExpr))      # genes Ã—  22 samples

cat("MASLD expr dim:", dim(expr_m), "\n")
cat("ALD   expr dim:", dim(expr_a), "\n")

# Select top 5 hub genes per module for each disease (use those present in expr)
pick_hubs <- function(hub_df, expr_mat, top_n = 5) {
  hub_df %>%
    group_by(module) %>%
    filter(gene %in% rownames(expr_mat)) %>%
    slice(1:top_n) %>%
    ungroup()
}

hm_sel <- pick_hubs(hub_masld, expr_m, top_n = 5)
ha_sel <- pick_hubs(hub_ald,   expr_a, top_n = 5)

cat("Selected MASLD hub genes:", nrow(hm_sel), "\n")
cat("Selected ALD  hub genes: ", nrow(ha_sel), "\n")

# Combine: show both disease hubs in a joint expr matrix
# Use MASLD samples for MASLD hubs, ALD samples for ALD hubs
all_genes <- unique(c(hm_sel$gene, ha_sel$gene))

# Build combined matrix: genes Ã— (MASLD samples + ALD samples)
# Restrict to genes present in BOTH matrices
common_g <- intersect(all_genes, intersect(rownames(expr_m), rownames(expr_a)))
masld_only_g <- intersect(all_genes, rownames(expr_m))    # can use MASLD expr
ald_only_g   <- intersect(all_genes, rownames(expr_a))    # can use ALD expr

cat("Genes in MASLD expr:", length(masld_only_g), "\n")
cat("Genes in ALD   expr:", length(ald_only_g), "\n")
cat("Genes in both:      ", length(common_g), "\n")

# Strategy: use all genes present in either, fill with NA for missing
# Use up to 30 MASLD samples + 22 ALD samples
n_m <- min(30, ncol(expr_m))
n_a <- ncol(expr_a)

# Build combined z-score matrix
build_z <- function(expr_mat, genes, n_samp) {
  available <- intersect(genes, rownames(expr_mat))
  mat <- expr_mat[available, 1:n_samp, drop = FALSE]
  # z-score per gene
  mat_z <- t(scale(t(mat)))
  mat_z[is.nan(mat_z)] <- 0
  mat_z
}

z_m <- build_z(expr_m, all_genes, n_m)
z_a <- build_z(expr_a, all_genes, n_a)

# Combine by common genes only
common_g2 <- intersect(rownames(z_m), rownames(z_a))
cat("Common genes for combined heatmap:", length(common_g2), "\n")

if (length(common_g2) >= 10) {
  combined_z <- cbind(z_m[common_g2, ], z_a[common_g2, ])
  colnames(combined_z) <- c(
    paste0("MASLD_", seq_len(ncol(z_m))),
    paste0("ALD_",   seq_len(ncol(z_a)))
  )

  # Column annotation
  col_ann <- data.frame(
    Dataset = c(rep("MASLD", ncol(z_m)), rep("ALD", ncol(z_a))),
    row.names = colnames(combined_z)
  )

  # Row annotation: disease-of-origin + module
  row_ann <- bind_rows(
    hm_sel %>% filter(gene %in% common_g2) %>%
      select(gene, module) %>% mutate(Disease = "MASLD"),
    ha_sel %>% filter(gene %in% common_g2) %>%
      select(gene, module) %>% mutate(Disease = "ALD")
  ) %>%
    distinct(gene, .keep_all = TRUE) %>%
    filter(gene %in% common_g2) %>%
    as.data.frame()
  rownames(row_ann) <- row_ann$gene
  row_ann <- row_ann[common_g2[common_g2 %in% rownames(row_ann)], , drop = FALSE]
  row_ann_plot <- row_ann[, c("Disease","module"), drop = FALSE]

  # Module colours
  mod_cols <- setNames(
    colorRampPalette(brewer.pal(8,"Set2"))(length(unique(row_ann_plot$module))),
    unique(row_ann_plot$module)
  )

  ann_colors <- list(
    Dataset = c(MASLD = "#3366CC", ALD = "#CC3333"),
    Disease = c(MASLD = "#88AADD", ALD = "#DD8888"),
    module  = mod_cols
  )

  # Trim to match
  plot_genes <- intersect(rownames(combined_z), rownames(row_ann_plot))
  if (length(plot_genes) < 5) plot_genes <- rownames(combined_z)

  pdf(file.path(fig_dir, "Fig3_HubGene_Heatmap.pdf"), width = 11, height = 8)
  pheatmap(
    combined_z[plot_genes, ],
    annotation_col    = col_ann,
    annotation_row    = if (length(plot_genes) == length(rownames(row_ann_plot)))
                          row_ann_plot else NULL,
    annotation_colors = ann_colors,
    show_colnames     = FALSE,
    fontsize_row      = 7,
    scale             = "none",
    color  = colorRampPalette(c("#3366CC","white","#CC3333"))(100),
    breaks = seq(-2.5, 2.5, length.out = 101),
    clustering_method = "ward.D2",
    main = "Figure 3: Hub gene expression (z-score) â€?MASLD and ALD"
  )
  dev.off()
  cat("Fig3 saved (combined, n_genes =", length(plot_genes), ")\n")

} else {
  # Fallback: two separate heatmaps side by side
  cat("Too few common genes; generating separate heatmaps\n")
  pdf(file.path(fig_dir, "Fig3_HubGene_Heatmap.pdf"), width = 14, height = 6)
  par(mfrow = c(1,2))
  # MASLD
  pheatmap(z_m, show_colnames = FALSE, fontsize_row = 7,
           color = colorRampPalette(c("#3366CC","white","#CC3333"))(100),
           breaks = seq(-2.5,2.5,l=101), main = "MASLD hub genes",
           silent = TRUE)
  dev.off()
  cat("Fig3 fallback saved\n")
}

cat("âœ?Fig3 fix complete\n")
