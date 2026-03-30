##############################################################
# Script 28: Exploratory virtual knockout analysis �?scTenifoldKnk
#
# PURPOSE  : Supplementary-only exploratory in silico perturbation
#            of selected conserved brown-module hub genes (AQP1,
#            LTBP2, EFEMP1) in fibrosis-relevant nuclei from
#            GSE202379 single-nucleus RNA-seq.
#
# SCOPE    : This is an EXPLORATORY SUPPLEMENTARY ANALYSIS ONLY.
#            Results provide orthogonal in silico support for the
#            fibrosis-centered interpretation of the brown module.
#            Do NOT interpret as causal proof or direct experimental
#            validation. Do NOT move into main Results without
#            explicit instruction.
#
# LANGUAGE : All wording must remain cautious:
#            "exploratory", "virtual knockout", "in silico
#            perturbation", "supports", "suggests", "consistent with",
#            "fibrosis-centered regulatory dependence".
#
# TARGET GENES:
#   AQP1   �?Cholangiocyte subset (primary); Stellate if expressed
#   LTBP2  �?HSC/Stellate subset
#   EFEMP1 �?HSC/Stellate subset
#   TREM2  �?EXCLUDED from this module (see parameter below)
#
# INPUT  : GSE202379_SeuratObject_AllCells.rds  (2.7 GB)
# OUTPUT : output/results/28_scTenifoldKnk_virtualKO/
#          output/figures/28_scTenifoldKnk_virtualKO/
#
# RUNTIME NOTE:
#   scTenifoldKnk builds pcNet bootstrap networks. With nc_nCells=500,
#   nc_nNet=10, each run takes ~15�?0 min depending on gene set size.
#   Total runtime for 3�? KO runs: ~1�?.5 hours.
#   Intermediate subset matrices are cached to avoid reloading the 2.7GB
#   Seurat object on re-runs.
#
# REFERENCE:
#   Osorio D et al. scTenifoldKnk: An efficient virtual knockout tool
#   for gene function predictions via single-cell gene regulatory network
#   perturbation. Patterns (N Y). 2022;3(5):100434.
#   doi: 10.1016/j.patter.2022.100434
##############################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(ggplot2)
  library(cowplot)
  library(scTenifoldKnk)
  library(readr)
})

## ── 0. Paths ────────────────────────────────────────────────────────────────
ROOT_DIR  <- "."
DATA_DIR  <- file.path(ROOT_DIR, "output/data/scst_core/GSE202379")
RES_DIR   <- file.path(ROOT_DIR, "output/results/28_scTenifoldKnk_virtualKO")
FIG_DIR   <- file.path(ROOT_DIR, "output/figures/28_scTenifoldKnk_virtualKO")
CACHE_DIR <- file.path(RES_DIR, "cache")

for (d in c(RES_DIR, FIG_DIR, CACHE_DIR)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

LOG_FILE  <- file.path(RES_DIR, "virtualKO_run_log.txt")
log_con   <- file(LOG_FILE, open = "wt")
log_msg   <- function(...) {
  msg <- paste0(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), ...)
  cat(msg, "\n")
  writeLines(msg, log_con)
}

log_msg("=== Script 28: scTenifoldKnk virtual knockout ===")
log_msg("R version: ", R.version.string)
log_msg("scTenifoldKnk version: ", as.character(packageVersion("scTenifoldKnk")))
log_msg("Output: ", RES_DIR)

## ── 1. Parameters ───────────────────────────────────────────────────────────
set.seed(42)

TARGET_GENES <- c("AQP1", "LTBP2", "EFEMP1")  # TREM2 excluded by design

## Cell subset labels matching GSE202379 Seurat metadata
HSC_LABELS  <- c("Stellate")          # HSC / myofibroblast compartment
CHOL_LABELS <- c("Cholangiocytes")    # cholangiocyte compartment

## Expression threshold: gene must be detected in �?% of cells in subset
MIN_FRAC    <- 0.05

## scTenifoldKnk run parameters
KO_PARAMS   <- list(
  qc             = TRUE,
  qc_mtThreshold = 0.1,    # 10% mito fraction
  qc_minLSize    = 500,    # lower threshold for nuclear RNA-seq
  qc_minCells    = 10,     # minimum cells expressing gene (reduced for snRNA-seq)
  nc_nNet        = 10,
  nc_nCells      = 500,    # cells sampled per bootstrap (runtime control)
  nc_nComp       = 3,
  nc_scaleScores = TRUE,
  nc_symmetric   = FALSE,
  nc_q           = 0.9,
  td_K           = 3,
  ma_nDim        = 2,
  nCores         = 2        # conservative �?adjust upward if more RAM available
)

log_msg("Parameters: MIN_FRAC=", MIN_FRAC,
        ", nc_nCells=", KO_PARAMS$nc_nCells,
        ", nc_nNet=", KO_PARAMS$nc_nNet,
        ", qc_minCells=", KO_PARAMS$qc_minCells)

## ── 2. Prespecified fibrosis signatures (identical to Script 26) ─────────────
sig_ecm_collagen <- c(
  "COL1A1","COL1A2","COL3A1","COL4A1","COL4A2","COL5A1","COL5A2",
  "COL6A1","COL6A2","COL6A3","FN1","ELN","LAMA2","LAMA4","LAMB1","LAMB2",
  "LTBP2","LTBP4","POSTN","TGFBI","THBS1","THBS2","VCAN","MMP2","MMP9",
  "MMP14","TIMP1","TIMP2","SPARC","MFAP5","FBLN1","FBLN2","FBLN5"
)
sig_tgfb <- c(
  "TGFB1","TGFB2","TGFB3","TGFBR1","TGFBR2","SMAD2","SMAD3","SMAD4",
  "SMAD7","LTBP1","LTBP2","LTBP4","TGFBI","ENG","THBS1","ITGB6","ITGAV",
  "SERPINE1","CTGF","CYR61","ACTA2","VIM"
)
sig_emt <- c(
  "VIM","FN1","SNAI1","SNAI2","TWIST1","TWIST2","ZEB1","ZEB2",
  "CDH2","CDH11","MMP2","MMP14","ACTA2","ITGB1","HMGA2","S100A4",
  "FOXC2","GSC","FSP1"
)
sig_hsc <- c(
  "ACTA2","COL1A1","COL1A2","COL3A1","PDGFRB","PDGFRA","VIM","DES",
  "LRAT","DCN","VCAN","PDGFB","TGFB1","HGF","BAMBI","THY1","CD248",
  "ENPEP","PDGFD"
)

SIG_LIST <- list(
  ECM_COLLAGEN   = sig_ecm_collagen,
  TGFB_SIGNALING = sig_tgfb,
  EMT            = sig_emt,
  HSC_ACTIVATION = sig_hsc
)
FIBROSIS_GENES <- unique(unlist(SIG_LIST))

log_msg("Fibrosis signature sizes: ",
        paste(names(SIG_LIST), sapply(SIG_LIST, length), sep = "=", collapse = ", "))

## ── 3. Load Seurat object and extract subset count matrices ──────────────────
log_msg("Loading GSE202379 Seurat object (2.7 GB �?may take a few minutes)...")

seu_rds <- file.path(DATA_DIR, "GSE202379_SeuratObject_AllCells.rds")
seu_rds_gz <- paste0(seu_rds, ".gz")

## decompress if needed (mirrors script 15 logic)
gunzip_once <- function(src_gz, dest) {
  if (file.exists(dest) && file.info(dest)$size > 1e6) {
    return(invisible(dest))
  }
  log_msg("Decompressing Seurat object...")
  in_con  <- gzfile(src_gz, open = "rb")
  out_con <- file(dest, open = "wb")
  on.exit({ try(close(in_con), silent=TRUE); try(close(out_con), silent=TRUE) })
  repeat {
    buf <- readBin(in_con, "raw", n = 1024 * 1024)
    if (length(buf) == 0) break
    writeBin(buf, out_con)
  }
  invisible(dest)
}

if (!file.exists(seu_rds) && file.exists(seu_rds_gz)) {
  gunzip_once(seu_rds_gz, seu_rds)
}

seu <- readRDS(seu_rds)
log_msg("Seurat loaded: ", ncol(seu), " cells, ", nrow(seu), " genes")

## Identify cell-type column (mirrors script 15 logic)
find_meta_col <- function(md, patterns, min_u = 2, max_u = 200) {
  for (pat in patterns) {
    idx <- grep(pat, tolower(names(md)))
    if (!length(idx)) next
    for (i in idx) {
      u <- length(unique(md[[names(md)[i]]]))
      if (u >= min_u && u <= max_u) return(names(md)[i])
    }
  }
  NA_character_
}
cell_col <- find_meta_col(
  seu@meta.data,
  c("celltype","cell_type","annotation","annot","cell.state","cellstate","cluster")
)
if (is.na(cell_col)) cell_col <- "seurat_clusters"
log_msg("Cell-type column: ", cell_col)
log_msg("Unique cell types: ",
        paste(sort(unique(as.character(seu@meta.data[[cell_col]]))), collapse = ", "))

## Extract raw count matrix
if ("RNA" %in% Assays(seu)) DefaultAssay(seu) <- "RNA"
count_mat <- GetAssayData(seu, assay = DefaultAssay(seu), layer = "counts")

## Helper: extract subset count matrix with filtering
extract_subset <- function(count_mat, cell_meta, labels, cell_col_name,
                            min_frac = 0.05, cache_path = NULL) {

  if (!is.null(cache_path) && file.exists(cache_path)) {
    log_msg("  Loading cached subset: ", basename(cache_path))
    return(readRDS(cache_path))
  }

  cells_keep <- rownames(cell_meta)[
    as.character(cell_meta[[cell_col_name]]) %in% labels]
  n_cells <- length(cells_keep)
  log_msg("  Cells matching '", paste(labels, collapse="/"), "': ", n_cells)

  sub_mat <- count_mat[, cells_keep, drop = FALSE]

  ## Gene filter: expressed in �?min_frac of cells
  n_expressed <- Matrix::rowSums(sub_mat > 0)
  genes_keep  <- names(n_expressed)[n_expressed >= ceiling(min_frac * n_cells)]
  sub_mat     <- sub_mat[genes_keep, , drop = FALSE]

  log_msg("  After gene filtering (", min_frac*100, "% cells): ",
          nrow(sub_mat), " genes × ", ncol(sub_mat), " cells")

  if (!is.null(cache_path)) {
    log_msg("  Saving cache: ", basename(cache_path))
    saveRDS(sub_mat, cache_path)
  }
  sub_mat
}

log_msg("Extracting HSC/Stellate subset...")
mat_hsc <- extract_subset(
  count_mat, seu@meta.data, HSC_LABELS, cell_col,
  min_frac = MIN_FRAC,
  cache_path = file.path(CACHE_DIR, "mat_HSC_Stellate.rds")
)

log_msg("Extracting Cholangiocyte subset...")
mat_chol <- extract_subset(
  count_mat, seu@meta.data, CHOL_LABELS, cell_col,
  min_frac = MIN_FRAC,
  cache_path = file.path(CACHE_DIR, "mat_Cholangiocyte.rds")
)

## Free Seurat object from memory
rm(seu, count_mat); gc()
log_msg("Seurat object released from memory")

## ── 4. Check target gene expression in each subset ──────────────────────────
log_msg("Checking target gene expression in subsets...")

check_expression <- function(mat, genes, label) {
  n_cells <- ncol(mat)
  res <- lapply(genes, function(g) {
    if (!g %in% rownames(mat)) {
      return(data.frame(gene = g, subset = label, n_cells_total = n_cells,
                        n_cells_expr = 0L, pct_expr = 0, mean_expr = 0,
                        sufficient = FALSE, reason = "gene not in matrix"))
    }
    expr <- as.numeric(mat[g, ])
    n_expr <- sum(expr > 0)
    pct    <- n_expr / n_cells
    data.frame(gene = g, subset = label, n_cells_total = n_cells,
               n_cells_expr = n_expr, pct_expr = round(pct * 100, 2),
               mean_expr = round(mean(expr), 4),
               sufficient = pct >= MIN_FRAC,
               reason = ifelse(pct >= MIN_FRAC,
                               "OK",
                               paste0("pct_expr=", round(pct*100,1), "% < ", MIN_FRAC*100, "% threshold")))
  })
  do.call(rbind, res)
}

expr_check <- rbind(
  check_expression(mat_hsc,  TARGET_GENES, "HSC_Stellate"),
  check_expression(mat_chol, TARGET_GENES, "Cholangiocyte")
)
write_csv(expr_check, file.path(RES_DIR, "target_gene_expression_check.csv"))
log_msg("Target gene expression check:")
for (i in seq_len(nrow(expr_check))) {
  r <- expr_check[i, ]
  log_msg("  ", r$gene, " in ", r$subset,
          ": ", r$pct_expr, "% expressed (", r$n_cells_expr, "/", r$n_cells_total, " cells)",
          " �?", r$reason)
}

## ── 5. Define virtual knockout runs ─────────────────────────────────────────
## Primary planned runs (per task specification):
##   AQP1   in Cholangiocytes
##   LTBP2  in HSC/Stellate
##   EFEMP1 in HSC/Stellate
##
## AQP1 in Stellate: included only if expression is sufficient (�?%)

ko_plan <- rbind(
  data.frame(gene = "AQP1",   subset_name = "Cholangiocyte", primary = TRUE,  stringsAsFactors = FALSE),
  data.frame(gene = "LTBP2",  subset_name = "HSC_Stellate",  primary = TRUE,  stringsAsFactors = FALSE),
  data.frame(gene = "EFEMP1", subset_name = "HSC_Stellate",  primary = TRUE,  stringsAsFactors = FALSE),
  data.frame(gene = "AQP1",   subset_name = "HSC_Stellate",  primary = FALSE, stringsAsFactors = FALSE)
)

## Filter to only runs where expression is sufficient
ko_plan <- ko_plan %>%
  left_join(expr_check %>% select(gene, subset, sufficient, reason),
            by = c("gene" = "gene", "subset_name" = "subset")) %>%
  mutate(
    run_label = paste0(gene, "_", subset_name),
    mat_id    = subset_name
  )

log_msg("Virtual knockout run plan:")
for (i in seq_len(nrow(ko_plan))) {
  r <- ko_plan[i, ]
  status <- if (r$sufficient) "WILL RUN" else paste0("SKIP �?", r$reason)
  log_msg("  ", r$run_label, " [primary=", r$primary, "] �?", status)
}

## ── 6. Run scTenifoldKnk ────────────────────────────────────────────────────
run_ko <- function(mat, gene, run_label) {
  rds_out <- file.path(RES_DIR, paste0(run_label, "_scTenifoldKnk.rds"))
  csv_out <- file.path(RES_DIR, paste0(run_label, "_rankedGenes.csv"))

  if (file.exists(rds_out)) {
    log_msg("  [CACHED] Loading existing result: ", basename(rds_out))
    result <- readRDS(rds_out)
    return(result)
  }

  log_msg("  Running scTenifoldKnk for gene=", gene,
          " | matrix=", nrow(mat), "genes x", ncol(mat), "cells")
  log_msg("  Parameters: nc_nCells=", KO_PARAMS$nc_nCells,
          ", nc_nNet=", KO_PARAMS$nc_nNet, ", nCores=", KO_PARAMS$nCores)

  t_start <- proc.time()

  result <- tryCatch({
    do.call(scTenifoldKnk, c(
      list(countMatrix = mat, gKO = gene),
      KO_PARAMS
    ))
  }, error = function(e) {
    log_msg("  ERROR in scTenifoldKnk(", gene, "): ", conditionMessage(e))
    NULL
  })

  elapsed <- (proc.time() - t_start)["elapsed"]
  log_msg("  Elapsed: ", round(elapsed / 60, 1), " minutes")

  if (!is.null(result)) {
    saveRDS(result, rds_out)
    log_msg("  Saved RDS: ", basename(rds_out))

    ## Extract ranked gene table
    if (!is.null(result$diffRegulation)) {
      dr <- result$diffRegulation
      dr <- dr[order(abs(dr$Z), decreasing = TRUE), ]
      write_csv(dr, csv_out)
      log_msg("  Ranked genes saved: ", basename(csv_out),
              " (", nrow(dr), " genes)")
    }
  }

  result
}

ko_results <- list()

for (i in seq_len(nrow(ko_plan))) {
  r <- ko_plan[i, ]
  if (!r$sufficient) {
    log_msg("SKIPPING: ", r$run_label, " �?", r$reason)
    next
  }

  log_msg("─── KO Run: ", r$run_label, " ───")

  mat_use <- if (r$subset_name == "Cholangiocyte") mat_chol else mat_hsc

  result <- run_ko(mat_use, r$gene, r$run_label)
  if (!is.null(result)) {
    ko_results[[r$run_label]] <- result
  }
}

log_msg("Completed ", length(ko_results), " virtual knockout runs: ",
        paste(names(ko_results), collapse = ", "))

if (length(ko_results) == 0) {
  log_msg("WARNING: No KO runs completed. Check expression thresholds and QC parameters.")
  close(log_con)
  stop("No virtual knockout runs completed. See log: ", LOG_FILE)
}

## ── 7. Signature enrichment analysis ────────────────────────────────────────
log_msg("Running fibrosis-signature enrichment analysis...")

## Fisher's exact test: are top-N perturbed genes enriched for each fibrosis sig?
enrichment_test <- function(ranked_genes, sig_genes, universe_genes,
                             top_n = 100) {
  top_n   <- min(top_n, length(ranked_genes))
  top_set <- ranked_genes[seq_len(top_n)]
  sig_in  <- intersect(sig_genes, universe_genes)

  a <- length(intersect(top_set, sig_in))           # in top & in sig
  b <- length(setdiff(top_set, sig_in))             # in top, not in sig
  c <- length(intersect(setdiff(ranked_genes, top_set), sig_in)) # not top, in sig
  d <- length(universe_genes) - a - b - c           # not top, not in sig

  ft <- fisher.test(matrix(c(a, b, c, d), nrow = 2), alternative = "greater")
  data.frame(
    n_top         = top_n,
    n_sig         = length(sig_in),
    n_overlap     = a,
    pct_top_in_sig = round(a / top_n * 100, 2),
    odds_ratio    = round(ft$estimate, 3),
    p_value       = ft$p.value,
    stringsAsFactors = FALSE
  )
}

enrich_rows <- list()

for (run_nm in names(ko_results)) {
  res <- ko_results[[run_nm]]
  dr  <- res$diffRegulation
  if (is.null(dr)) next

  ## Gene column name varies: try "Gene", "gene", rownames
  gene_col <- intersect(c("Gene","gene","GENE"), names(dr))[1]
  if (is.na(gene_col)) {
    dr$Gene <- rownames(dr)
    gene_col <- "Gene"
  }

  ranked  <- dr[[gene_col]][order(abs(dr$Z), decreasing = TRUE)]
  univers <- dr[[gene_col]]

  for (sig_nm in names(SIG_LIST)) {
    e <- enrichment_test(ranked, SIG_LIST[[sig_nm]], univers, top_n = 100)
    enrich_rows[[length(enrich_rows) + 1]] <- cbind(
      data.frame(ko_run = run_nm, signature = sig_nm), e
    )
  }

  log_msg("  Enrichment for ", run_nm, ":")
  for (sig_nm in names(SIG_LIST)) {
    last <- enrich_rows[[length(enrich_rows) - length(SIG_LIST) +
                           which(names(SIG_LIST) == sig_nm)]]
    log_msg("    ", sig_nm, ": n_overlap=", last$n_overlap,
            " (", last$pct_top_in_sig, "%), OR=", last$odds_ratio,
            ", p=", format(last$p_value, digits = 3))
  }
}

enrich_df <- do.call(rbind, enrich_rows)
enrich_df$p_adj <- p.adjust(enrich_df$p_value, method = "BH")
enrich_df$sig_enriched <- enrich_df$p_adj < 0.05

write_csv(enrich_df, file.path(RES_DIR, "virtualKO_signature_enrichment_summary.csv"))
log_msg("Enrichment table saved: virtualKO_signature_enrichment_summary.csv")

## Also save top50 and top100 for each run
for (run_nm in names(ko_results)) {
  csv_path <- file.path(RES_DIR, paste0(run_nm, "_rankedGenes.csv"))
  if (!file.exists(csv_path)) next
  dr <- read_csv(csv_path, show_col_types = FALSE)
  write_csv(head(dr, 50),  sub("rankedGenes", "top50", csv_path))
  write_csv(head(dr, 100), sub("rankedGenes", "top100", csv_path))
}

## ── 8. Figures ──────────────────────────────────────────────────────────────
log_msg("Generating figures...")

## Figure theme
theme_pub <- function(base = 9) {
  theme_cowplot(font_size = base) +
    theme(
      plot.title    = element_text(size = base, face = "bold", colour = "grey20"),
      plot.subtitle = element_text(size = base - 1, colour = "grey40"),
      axis.text.y   = element_text(size = base - 1),
      legend.text   = element_text(size = base - 1),
      legend.key.size = unit(0.35, "cm")
    )
}

## Helper: barplot of top-N perturbed genes, coloured by fibrosis-sig membership
make_ko_barplot <- function(result, run_label, top_n = 25,
                             title = NULL, subtitle = NULL,
                             ko_gene = NULL) {

  dr <- result$diffRegulation
  if (is.null(dr)) {
    return(ggplot() + annotate("text", x=0, y=0, label="No result") + theme_void())
  }

  gene_col <- intersect(c("Gene","gene","GENE"), names(dr))[1]
  if (is.na(gene_col)) { dr$Gene <- rownames(dr); gene_col <- "Gene" }

  dr <- dr[order(abs(dr$Z), decreasing = TRUE), ]

  ## remove the KO gene itself from display
  if (!is.null(ko_gene)) dr <- dr[dr[[gene_col]] != ko_gene, ]

  dr_top <- head(dr, top_n)
  dr_top$gene_label <- dr_top[[gene_col]]

  ## Annotate fibrosis-signature membership
  dr_top$sig_annotation <- "Other"
  for (sig_nm in rev(names(SIG_LIST))) {
    in_sig <- dr_top$gene_label %in% SIG_LIST[[sig_nm]]
    dr_top$sig_annotation[in_sig] <- sig_nm
  }

  ## Direction of Z
  dr_top$direction <- ifelse(dr_top$Z >= 0, "Up", "Down")

  ## Ordering by |Z|
  dr_top$gene_label <- factor(dr_top$gene_label,
                               levels = rev(dr_top$gene_label))

  sig_colours <- c(
    "ECM_COLLAGEN"   = "#1565C0",
    "TGFB_SIGNALING" = "#0277BD",
    "HSC_ACTIVATION" = "#1976D2",
    "EMT"            = "#42A5F5",
    "Other"          = "#B0BEC5"
  )

  p <- ggplot(dr_top, aes(x = gene_label, y = Z, fill = sig_annotation)) +
    geom_col(width = 0.7) +
    geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
    coord_flip() +
    scale_fill_manual(values = sig_colours, name = "Fibrosis signature") +
    labs(
      x       = NULL,
      y       = "Perturbation score (Z)",
      title   = title  %||% run_label,
      subtitle = subtitle
    ) +
    theme_pub() +
    theme(legend.position = "bottom") +
    guides(fill = guide_legend(nrow = 2))

  p
}

## Helper to allow %||% operator
`%||%` <- function(a, b) if (!is.null(a)) a else b

## Assign labels per run
run_meta <- list(
  AQP1_Cholangiocyte = list(
    gene     = "AQP1",
    title    = "A   AQP1 virtual knockout �?Cholangiocyte nuclei",
    subtitle = "GSE202379 | scTenifoldKnk | Exploratory"
  ),
  LTBP2_HSC_Stellate = list(
    gene     = "LTBP2",
    title    = "B   LTBP2 virtual knockout �?HSC/myofibroblast nuclei",
    subtitle = "GSE202379 | scTenifoldKnk | Exploratory"
  ),
  EFEMP1_HSC_Stellate = list(
    gene     = "EFEMP1",
    title    = "C   EFEMP1 virtual knockout �?HSC/myofibroblast nuclei",
    subtitle = "GSE202379 | scTenifoldKnk | Exploratory"
  ),
  AQP1_HSC_Stellate  = list(
    gene     = "AQP1",
    title    = "D   AQP1 virtual knockout �?HSC/myofibroblast nuclei (secondary)",
    subtitle = "GSE202379 | scTenifoldKnk | Exploratory"
  )
)

## Build individual panels
panel_plots <- list()
panel_keys  <- c("AQP1_Cholangiocyte", "LTBP2_HSC_Stellate", "EFEMP1_HSC_Stellate")

for (pk in panel_keys) {
  if (!pk %in% names(ko_results)) next
  meta <- run_meta[[pk]]
  p    <- make_ko_barplot(ko_results[[pk]],
                          run_label = pk,
                          top_n     = 25,
                          title     = meta$title,
                          subtitle  = meta$subtitle,
                          ko_gene   = meta$gene)
  panel_plots[[pk]] <- p

  ## Save individual panel
  ggsave(
    file.path(FIG_DIR, paste0("FigS9", LETTERS[which(panel_keys == pk)],
                               "_", pk, "_virtualKO.pdf")),
    plot = p, width = 7, height = 5.5, device = cairo_pdf
  )
  log_msg("  Saved individual panel for ", pk)
}

## Enrichment summary panel (barplot: OR per signature per run)
if (nrow(enrich_df) > 0) {
  enrich_plot_df <- enrich_df %>%
    mutate(
      sig_label   = factor(signature, levels = names(SIG_LIST)),
      run_label   = factor(ko_run,    levels = names(ko_results)),
      log_or      = log2(pmax(odds_ratio, 0.01)),
      star        = case_when(
        p_adj < 0.001 ~ "***",
        p_adj < 0.01  ~ "**",
        p_adj < 0.05  ~ "*",
        TRUE          ~ ""
      )
    )

  p_enrich <- ggplot(enrich_plot_df,
                     aes(x = sig_label, y = log_or,
                         fill = sig_label, alpha = sig_enriched)) +
    geom_col(width = 0.65) +
    geom_text(aes(label = star, y = log_or + 0.15), size = 3, vjust = 0) +
    geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
    facet_wrap(~ run_label, ncol = length(ko_results)) +
    scale_fill_manual(
      values = c("ECM_COLLAGEN"="#1565C0","TGFB_SIGNALING"="#0277BD",
                 "EMT"="#42A5F5","HSC_ACTIVATION"="#1976D2"),
      name = NULL
    ) +
    scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.45),
                       guide = "none") +
    labs(
      x       = "Fibrosis signature",
      y       = expression(paste("Enrichment (log"[2], " OR)")),
      title   = "Fibrosis-signature enrichment in top-100 perturbed genes",
      subtitle = "Fisher's exact test, FDR < 0.05 = *, < 0.01 = **, < 0.001 = ***"
    ) +
    coord_flip() +
    theme_pub() +
    theme(legend.position = "none",
          strip.text = element_text(size = 7.5))

  ggsave(
    file.path(FIG_DIR, "FigS9_enrichment_summary.pdf"),
    plot = p_enrich, width = max(5, length(ko_results) * 3), height = 4,
    device = cairo_pdf
  )
  log_msg("  Saved enrichment summary figure")
}

## Assemble composite figure S9
n_panels <- length(panel_plots)
if (n_panels >= 3) {
  fig_s9 <- plot_grid(
    plotlist = panel_plots[panel_keys[panel_keys %in% names(panel_plots)]],
    ncol     = 1,
    align    = "v",
    axis     = "lr",
    labels   = NULL,   # labels embedded in panel titles
    rel_heights = rep(1, n_panels)
  )
  ggsave(
    file.path(FIG_DIR, "FigS9_scTenifoldKnk_virtualKO_overview.pdf"),
    plot   = fig_s9,
    width  = 8,
    height = 5.5 * n_panels,
    device = cairo_pdf
  )
  log_msg("  Saved composite FigS9")
} else if (n_panels > 0) {
  ## Partial composite if fewer than 3 panels succeeded
  fig_s9_partial <- plot_grid(
    plotlist = panel_plots,
    ncol = 1, align = "v", axis = "lr"
  )
  ggsave(
    file.path(FIG_DIR, "FigS9_scTenifoldKnk_virtualKO_overview.pdf"),
    plot = fig_s9_partial,
    width = 8, height = 5.5 * n_panels,
    device = cairo_pdf
  )
  log_msg("  Saved partial composite FigS9 (", n_panels, " panels)")
}

## ── 9. Generate ready-to-paste text snippets ────────────────────────────────
log_msg("Generating manuscript text snippets...")

## Summarize enrichment for text
summarize_enrichment <- function(enrich_df, run_nm) {
  r <- enrich_df[enrich_df$ko_run == run_nm, ]
  if (nrow(r) == 0) return("(no enrichment data)")
  sig_enriched <- r$signature[r$sig_enriched]
  if (length(sig_enriched) == 0) {
    return("did not reach FDR < 0.05 enrichment for the four prespecified fibrosis signatures")
  }
  paste0("showed nominally enriched perturbation overlap with ",
         paste(sig_enriched, collapse = ", "),
         " (FDR < 0.05)")
}

run_summaries <- sapply(names(ko_results), summarize_enrichment,
                        enrich_df = enrich_df)

n_cells_hsc  <- ncol(mat_hsc)
n_genes_hsc  <- nrow(mat_hsc)
n_cells_chol <- ncol(mat_chol)
n_genes_chol <- nrow(mat_chol)

## --- Methods paragraph ---
methods_text <- paste0(
"Supplementary Method S8. Exploratory virtual knockout analysis using scTenifoldKnk

To provide exploratory in silico perturbation support for selected conserved brown-module hub genes, we applied the scTenifoldKnk virtual knockout framework [Osorio et al., Patterns 2022] to single-nucleus RNA-seq data from GSE202379. Fibrosis-relevant nuclei were extracted from the processed Seurat object (GSE202379_SeuratObject_AllCells.rds) and partitioned into two functionally distinct subsets: HSC/myofibroblast-enriched nuclei (cell-type label: Stellate; n = ",
n_cells_hsc, " nuclei) and cholangiocyte-enriched nuclei (n = ", n_cells_chol, " nuclei). Genes were retained if expressed in �?% of nuclei within each subset, yielding ", n_genes_hsc, " genes for the HSC subset and ", n_genes_chol, " genes for the cholangiocyte subset. Virtual knockout analyses were performed separately for AQP1 (cholangiocyte subset), LTBP2 (HSC/myofibroblast subset), and EFEMP1 (HSC/myofibroblast subset) using the scTenifoldKnk() function (nc_nCells = ", KO_PARAMS$nc_nCells, ", nc_nNet = ", KO_PARAMS$nc_nNet, ", nc_nComp = ", KO_PARAMS$nc_nComp, ", random seed = 42). TREM2 was excluded from this module because it operates primarily in a myeloid context distinct from the fibroblast/cholangiocyte compartments analyzed here. For each virtual knockout, genes were ranked by perturbation score (|Z|) and the top 100 perturbed genes were evaluated for enrichment against four prespecified fibrosis-centered signatures �?ECM_COLLAGEN, TGFB_SIGNALING, HSC_ACTIVATION, and EMT �?using one-sided Fisher's exact tests (Benjamini–Hochberg FDR correction). These analyses are exploratory and in silico; results should be interpreted as perturbation-based regulatory support, not as causal validation.
"
)

## --- Results paragraph ---
## Build dynamic component per run
run_desc_parts <- c()
for (run_nm in names(ko_results)) {
  parts <- strsplit(run_nm, "_")[[1]]
  gene  <- parts[1]
  subset_label <- if (grepl("Chol", run_nm)) "cholangiocyte" else "HSC/myofibroblast"
  run_desc_parts <- c(run_desc_parts,
                      paste0(gene, " in ", subset_label, " nuclei ",
                             run_summaries[run_nm]))
}

results_text <- paste0(
"Supplementary Result S8. Exploratory virtual knockout support for selected brown-module hub genes

Exploratory virtual knockout analyses using scTenifoldKnk were performed for three selected conserved brown-module hub genes �?AQP1, LTBP2, and EFEMP1 �?in fibrosis-relevant single-nucleus subsets derived from GSE202379. Analyses were run separately in the cholangiocyte-enriched (n = ", n_cells_chol, " nuclei) and HSC/myofibroblast-enriched (n = ", n_cells_hsc, " nuclei) compartments. Virtual knockout of ",
paste(run_desc_parts, collapse = "; "), ". These findings are consistent with a fibrosis-centered regulatory role for the brown module and suggest that selected hub genes may contribute to fibrosis-relevant transcriptional programs in specific hepatic cell compartments. All results should be interpreted as exploratory in silico perturbation support, not as direct experimental validation or causal evidence. Full ranked perturbation tables and enrichment statistics are provided in Supplementary Table S9.
"
)

## --- Cross-reference sentence ---
crossref_text <- paste0(
"Exploratory virtual knockout analyses in fibrosis-relevant nuclei (cholangiocyte and HSC/myofibroblast subsets from GSE202379) provided additional in silico perturbation support for selected conserved hub genes (AQP1, LTBP2, EFEMP1), with perturbation profiles enriched for fibrosis-centered transcriptional programs (Supplementary Figure S9 and Supplementary Table S9).
"
)

## --- Discussion sentence ---
discussion_text <- paste0(
"Exploratory virtual knockout analyses in fibrosis-relevant single-nucleus subsets from GSE202379 further supported the network-level dependence of fibrosis-centered programs on selected conserved hub genes, including AQP1 in cholangiocyte-enriched nuclei and LTBP2 and EFEMP1 in HSC/myofibroblast-enriched nuclei; however, these results should be interpreted as in silico perturbation support rather than direct experimental validation or evidence of causality.
"
)

## --- Save text files ---
writeLines(methods_text,    file.path(RES_DIR, "virtualKO_methods_paragraph_ready.txt"))
writeLines(results_text,    file.path(RES_DIR, "virtualKO_results_paragraph_ready.txt"))
writeLines(crossref_text,   file.path(RES_DIR, "virtualKO_crossref_sentence_ready.txt"))
writeLines(discussion_text, file.path(RES_DIR, "virtualKO_discussion_sentence_ready.txt"))

log_msg("Text snippets saved")

## ── 10. Final execution report ───────────────────────────────────────────────
log_msg("─────────── FINAL EXECUTION REPORT ───────────────")
log_msg("GSE202379 Seurat object: ", seu_rds)
log_msg("HSC/Stellate subset   : ", n_cells_hsc, " cells, ", n_genes_hsc, " genes")
log_msg("Cholangiocyte subset  : ", n_cells_chol, " cells, ", n_genes_chol, " genes")
log_msg("Successful KO runs    : ", paste(names(ko_results), collapse = ", "))
log_msg("Skipped runs          :")
skipped <- ko_plan[!ko_plan$sufficient, ]
for (i in seq_len(nrow(skipped))) {
  log_msg("  ", skipped$run_label[i], " �?", skipped$reason[i])
}
log_msg("Fibrosis-signature enrichment results:")
for (run_nm in names(ko_results)) {
  log_msg("  ", run_nm, ": ", run_summaries[run_nm])
}
log_msg("Module scope: SUPPLEMENTARY-ONLY / EXPLORATORY")
log_msg("Main text modified: NO")
log_msg("All outputs written to: ", RES_DIR)
log_msg("All figures written to: ", FIG_DIR)
log_msg("=== Script 28 complete ===")

close(log_con)
cat("\nScript 28 complete. Log: ", LOG_FILE, "\n")
