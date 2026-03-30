##############################################################
# MASLD-ALD Study
# Script 10: GSE103580 �?Direct MASLD vs ALD comparison
#            GSE103580: paired NAFLD and ALD liver biopsies
#            (Affo et al. or similar �?check group labels after download)
##############################################################


library(GEOquery)
library(limma)
library(dplyr)
library(ggplot2)
library(ggrepel)

out_dir <- "MASLD_ALD/output/data"
fig_dir <- "MASLD_ALD/output/figures"
tab_dir <- "MASLD_ALD/output/tables"

# ════════════════════════════════════════════════════════════
# 1. Download GSE103580
# ════════════════════════════════════════════════════════════
cat("══ Downloading GSE103580 ══\n")

gse <- tryCatch(
  getGEO("GSE103580", GSEMatrix = TRUE, getGPL = FALSE),
  error = function(e) { cat("Download error:", e$message, "\n"); NULL }
)

if (is.null(gse)) stop("Could not download GSE103580")

gse_obj <- gse[[1]]
cat("GSE103580 dims:", dim(exprs(gse_obj)), "\n")
cat("Phenotype columns:\n")
pd_raw <- pData(gse_obj)
print(names(pd_raw))

# ════════════════════════════════════════════════════════════
# 2. Identify group labels
# ════════════════════════════════════════════════════════════
cat("\n── Sample group detection ──\n")

# Find characteristic columns
ch1_cols <- names(pd_raw)[grep(":ch1$", names(pd_raw))]
cat("ch1 columns:", paste(ch1_cols, collapse=", "), "\n")

# Print all characteristic values to identify MASLD/ALD/Control labels
for (col in ch1_cols) {
  vals <- unique(pd_raw[[col]])
  if (length(vals) <= 20) {
    cat(col, ":", paste(vals, collapse=" | "), "\n")
  }
}

# Also check title column
cat("\nSample titles (first 10):\n")
print(head(pd_raw$title, 10))

# Auto-detect group column and labels
group_col <- NA
for (col in ch1_cols) {
  vals <- tolower(unique(pd_raw[[col]]))
  has_nafld <- any(grepl("nafld|nash|masld|steatosis|steatoh", vals))
  has_ald   <- any(grepl("alcohol|ald|\\bah\\b|cirrhosis", vals))
  if (has_nafld || has_ald) {
    group_col <- col
    cat("Selected group column:", col, "\n")
    print(table(pd_raw[[col]]))
    break
  }
}

# Fallback: use title
if (is.na(group_col)) {
  cat("No ch1 column found �?trying title\n")
  pd_raw$group_manual <- NA
  pd_raw$group_manual[grepl("NAFLD|NASH|steatoh|MASLD", pd_raw$title, ignore.case=TRUE)] <- "MASLD"
  pd_raw$group_manual[grepl("alcohol|ALD|cirrhosis|AH", pd_raw$title, ignore.case=TRUE)] <- "ALD"
  pd_raw$group_manual[grepl("control|healthy|normal", pd_raw$title, ignore.case=TRUE)]   <- "Control"
  group_col <- "group_manual"
  cat("Manual groups assigned:\n")
  print(table(pd_raw[[group_col]], useNA="ifany"))
}

# ════════════════════════════════════════════════════════════
# 3. Normalise expression
# ════════════════════════════════════════════════════════════
expr <- exprs(gse_obj)
cat("\nExpression range:", range(expr, na.rm=TRUE), "\n")

# Log2 if needed
if (max(expr, na.rm=TRUE) > 100) {
  expr <- log2(expr + 1)
  cat("Log2 transformed\n")
}

# Quantile normalise
expr <- normalizeBetweenArrays(expr, method = "quantile")
cat("Quantile normalised\n")

# ════════════════════════════════════════════════════════════
# 4. Map probe IDs to gene symbols
# ════════════════════════════════════════════════════════════
fdata <- fData(gse_obj)
cat("Feature data columns:", paste(names(fdata), collapse=", "), "\n")

sym_col <- names(fdata)[grep("symbol|gene.symbol|gene_symbol|SYMBOL",
                              names(fdata), ignore.case=TRUE)][1]
cat("Symbol column:", sym_col, "\n")

if (!is.na(sym_col) && !is.null(sym_col)) {
  fdata$SYMBOL <- as.character(fdata[[sym_col]])
  fdata$SYMBOL[fdata$SYMBOL == "" | is.na(fdata$SYMBOL)] <- NA

  # Keep one probe per gene (highest mean expression)
  fdata$mean_expr <- rowMeans(expr, na.rm=TRUE)
  fdata_clean <- fdata[!is.na(fdata$SYMBOL), ]
  fdata_clean <- fdata_clean[order(fdata_clean$mean_expr, decreasing=TRUE), ]
  fdata_clean <- fdata_clean[!duplicated(fdata_clean$SYMBOL), ]

  expr_gene <- expr[rownames(fdata_clean), ]
  rownames(expr_gene) <- fdata_clean$SYMBOL
  cat("After gene mapping:", nrow(expr_gene), "unique genes\n")
} else {
  cat("WARNING: No symbol column found �?using probe IDs\n")
  expr_gene <- expr
}

# ════════════════════════════════════════════════════════════
# 5. Define groups and run three comparisons
# ════════════════════════════════════════════════════════════
groups <- pd_raw[[group_col]]
cat("\nGroup distribution:\n")
print(table(groups, useNA="ifany"))

# Identify label names
grp_unique <- na.omit(unique(groups))
ctrl_label  <- grp_unique[grep("control|healthy|normal", grp_unique, ignore.case=TRUE)][1]
nafld_label <- grp_unique[grep("nafld|nash|masld|steatoh", grp_unique, ignore.case=TRUE)][1]
ald_label   <- grp_unique[grep("alcohol|ald|\\bah\\b", grp_unique, ignore.case=TRUE)][1]

cat("Labels �?Control:", ctrl_label,
    " MASLD:", nafld_label,
    " ALD:", ald_label, "\n")

run_degs <- function(label_A, label_B, tag) {
  keep <- groups %in% c(label_A, label_B) & !is.na(groups)
  if (sum(keep) < 4) {
    cat("Insufficient samples for", tag, "\n"); return(NULL)
  }
  grp_sub  <- factor(groups[keep], levels = c(label_A, label_B))
  expr_sub <- expr_gene[, keep]
  design   <- model.matrix(~ grp_sub)
  fit      <- lmFit(expr_sub, design)
  fit      <- eBayes(fit)
  tt       <- topTable(fit, coef=2, number=Inf, sort.by="P")
  tt$gene  <- rownames(tt)
  tt$sig   <- tt$adj.P.Val < 0.05 & abs(tt$logFC) >= log2(1.2)
  tt$comparison <- tag
  cat(tag, "�?DEGs:", sum(tt$sig, na.rm=TRUE),
      " (up:", sum(tt$sig & tt$logFC>0, na.rm=TRUE),
      " dn:", sum(tt$sig & tt$logFC<0, na.rm=TRUE), ")\n")
  tt
}

# Three key comparisons
tt_nafld_ctrl <- run_degs(ctrl_label,  nafld_label, "MASLD_vs_Control")
tt_ald_ctrl   <- run_degs(ctrl_label,  ald_label,   "ALD_vs_Control")
tt_ald_nafld  <- run_degs(nafld_label, ald_label,   "ALD_vs_MASLD")   # KEY comparison

# ════════════════════════════════════════════════════════════
# 6. Cross-reference with primary DEG results
# ════════════════════════════════════════════════════════════
deg_res <- readRDS(file.path(out_dir, "DEG_results.rds"))

if (!is.null(tt_ald_nafld)) {
  cat("\n── ALD vs MASLD direct comparison ──\n")
  cat("Genes with higher expression in ALD vs MASLD (FDR<0.05):",
      sum(tt_ald_nafld$sig & tt_ald_nafld$logFC > 0, na.rm=TRUE), "\n")
  cat("Genes with higher expression in MASLD vs ALD (FDR<0.05):",
      sum(tt_ald_nafld$sig & tt_ald_nafld$logFC < 0, na.rm=TRUE), "\n")

  # Overlap with shared DEGs
  shared_degs <- deg_res$shared
  shared_in_direct <- tt_ald_nafld %>%
    filter(gene %in% shared_degs) %>%
    mutate(
      status_in_direct = case_when(
        sig & logFC > 0  ~ "Higher_in_ALD",
        sig & logFC < 0  ~ "Higher_in_MASLD",
        TRUE             ~ "Not_significant"
      )
    )
  cat("\nShared DEGs in direct comparison:\n")
  print(table(shared_in_direct$status_in_direct))

  # Overlap with ALD-specific DEGs
  ald_only_genes <- deg_res$ald_only
  ald_specific_confirmed <- tt_ald_nafld %>%
    filter(gene %in% ald_only_genes, sig, logFC > 0)
  cat("\nALD-specific DEGs confirmed higher in ALD vs MASLD:",
      nrow(ald_specific_confirmed), "\n")
  if (nrow(ald_specific_confirmed) > 0) {
    cat("Top 10:\n")
    print(head(ald_specific_confirmed[, c("gene","logFC","adj.P.Val")], 10))
  }

  # Tryptophan-related genes in direct comparison
  tryp_genes <- c("IDO1","IDO2","TDO2","KYNU","HAAO","ACMSD",
                  "AADAT","KMO","AFMID","QPRT")
  tryp_in_direct <- tt_ald_nafld %>% filter(gene %in% tryp_genes)
  if (nrow(tryp_in_direct) > 0) {
    cat("\nTryptophan pathway genes (ALD vs MASLD direct):\n")
    print(tryp_in_direct[, c("gene","logFC","adj.P.Val","sig")])
  }
}

# ════════════════════════════════════════════════════════════
# 7. Volcano plot: ALD vs MASLD direct comparison
# ════════════════════════════════════════════════════════════
if (!is.null(tt_ald_nafld) && nrow(tt_ald_nafld) > 0) {
  label_genes <- tt_ald_nafld %>%
    filter(!is.na(adj.P.Val), !is.na(logFC)) %>%
    mutate(neg_log10_fdr = -log10(adj.P.Val + 1e-300)) %>%
    arrange(adj.P.Val) %>%
    slice(1:20) %>%
    pull(gene)

  plot_df <- tt_ald_nafld %>%
    filter(!is.na(adj.P.Val), !is.na(logFC)) %>%
    mutate(
      neg_log10_fdr = -log10(adj.P.Val + 1e-300),
      colour = case_when(
        sig & logFC >  0 ~ "Higher in ALD",
        sig & logFC <  0 ~ "Higher in MASLD",
        TRUE             ~ "NS"
      ),
      label = ifelse(gene %in% label_genes, gene, NA_character_)
    )

  p_volcano <- ggplot(plot_df,
                       aes(x = logFC, y = neg_log10_fdr,
                           colour = colour, label = label)) +
    geom_point(alpha = 0.5, size = 0.8) +
    geom_text_repel(size = 2.8, max.overlaps = 15,
                    show.legend = FALSE, na.rm = TRUE) +
    scale_colour_manual(values = c(
      "Higher in ALD"   = "#D6604D",
      "Higher in MASLD" = "#2166AC",
      "NS"              = "grey70")) +
    geom_vline(xintercept = c(-log2(1.2), log2(1.2)),
               linetype = "dashed", colour = "grey40", linewidth = 0.4) +
    geom_hline(yintercept = -log10(0.05),
               linetype = "dashed", colour = "grey40", linewidth = 0.4) +
    labs(title = "Direct comparison: ALD vs MASLD (GSE103580)",
         x = "log2 FC (ALD / MASLD)",
         y = "-log10 FDR",
         colour = NULL) +
    theme_classic(base_size = 11) +
    theme(legend.position = "top")

  ggsave(file.path(fig_dir, "Fig_DirectComparison_Volcano.pdf"),
         p_volcano, width = 7, height = 6)
  cat("Saved: Fig_DirectComparison_Volcano.pdf\n")
}

# ════════════════════════════════════════════════════════════
# 8. Save
# ════════════════════════════════════════════════════════════
saveRDS(list(
  tt_nafld_ctrl = tt_nafld_ctrl,
  tt_ald_ctrl   = tt_ald_ctrl,
  tt_ald_nafld  = tt_ald_nafld
), file.path(out_dir, "GSE103580_DEG_results.rds"))

for (obj in list(list(tt_nafld_ctrl, "GSE103580_MASLD_vs_Control"),
                 list(tt_ald_ctrl,   "GSE103580_ALD_vs_Control"),
                 list(tt_ald_nafld,  "GSE103580_ALD_vs_MASLD"))) {
  if (!is.null(obj[[1]]))
    write.csv(obj[[1]], file.path(tab_dir, paste0(obj[[2]], ".csv")),
              row.names = FALSE)
}

cat("\n�?Script 10 complete.\n")
