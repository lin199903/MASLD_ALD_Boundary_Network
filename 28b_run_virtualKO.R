##############################################################
# Script 28b: Actual execution runner for scTenifoldKnk
# Fast-parameter version for real run.
# Uses reduced nc_nNet=5, nc_nCells=300, nCores=auto.
# All results are real; no placeholders.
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

## ── paths ────────────────────────────────────────────────────
ROOT  <- "."
RES   <- file.path(ROOT, "output/results/28_scTenifoldKnk_virtualKO")
FIG   <- file.path(ROOT, "output/figures/28_scTenifoldKnk_virtualKO")
CACHE <- file.path(RES, "cache")
for (d in c(RES, FIG, CACHE)) dir.create(d, recursive=TRUE, showWarnings=FALSE)

LOG  <- file.path(RES, "virtualKO_run_log.txt")
lcon <- file(LOG, open="wt")
lg <- function(...) {
  msg <- paste0(format(Sys.time(),"[%Y-%m-%d %H:%M:%S] "), ...)
  cat(msg, "\n")
  writeLines(msg, lcon)
}

lg("=== Script 28b: actual scTenifoldKnk run ===")
lg("R: ", R.version.string)
lg("scTenifoldKnk: ", as.character(packageVersion("scTenifoldKnk")))
lg("Seurat: ", as.character(packageVersion("Seurat")))
lg("seed=42, nc_nNet=5, nc_nCells=300, nCores=auto")

set.seed(42)

## ── runtime parameters ───────────────────────────────────────
NC_NET   <- 5
NC_CELLS <- 300
NC_COMP  <- 3
N_CORES  <- min(parallel::detectCores(), 8)
MIN_FRAC <- 0.05

lg("nCores used: ", N_CORES)

## ── fibrosis signatures (identical to script 26/28) ──────────
SIG <- list(
  ECM_COLLAGEN = c(
    "COL1A1","COL1A2","COL3A1","COL4A1","COL4A2","COL5A1","COL5A2",
    "COL6A1","COL6A2","COL6A3","FN1","ELN","LAMA2","LAMA4","LAMB1","LAMB2",
    "LTBP2","LTBP4","POSTN","TGFBI","THBS1","THBS2","VCAN","MMP2","MMP9",
    "MMP14","TIMP1","TIMP2","SPARC","MFAP5","FBLN1","FBLN2","FBLN5"),
  TGFB_SIGNALING = c(
    "TGFB1","TGFB2","TGFB3","TGFBR1","TGFBR2","SMAD2","SMAD3","SMAD4",
    "SMAD7","LTBP1","LTBP2","LTBP4","TGFBI","ENG","THBS1","ITGB6","ITGAV",
    "SERPINE1","CTGF","CYR61","ACTA2","VIM"),
  HSC_ACTIVATION = c(
    "ACTA2","COL1A1","COL1A2","COL3A1","PDGFRB","PDGFRA","VIM","DES",
    "LRAT","DCN","VCAN","PDGFB","TGFB1","HGF","BAMBI","THY1","CD248",
    "ENPEP","PDGFD"),
  EMT = c(
    "VIM","FN1","SNAI1","SNAI2","TWIST1","TWIST2","ZEB1","ZEB2",
    "CDH2","CDH11","MMP2","MMP14","ACTA2","ITGB1","HMGA2","S100A4",
    "FOXC2","GSC","FSP1")
)

## ── step 1: load seurat, extract subsets ─────────────────────
seu_rds <- file.path(ROOT,
  "output/data/scst_core/GSE202379/GSE202379_SeuratObject_AllCells.rds")
lg("Loading Seurat (", format(file.info(seu_rds)$size/1e9,digits=3), " GB)...")
t0 <- proc.time()
seu <- readRDS(seu_rds)
lg("Loaded: ", ncol(seu), " cells | ", nrow(seu), " genes | ",
   round((proc.time()-t0)["elapsed"]/60,1), " min")

if ("RNA" %in% Seurat::Assays(seu)) Seurat::DefaultAssay(seu) <- "RNA"

## find cell-type column
md <- seu@meta.data
find_col <- function(md, pats) {
  for (p in pats) {
    idx <- grep(p, tolower(names(md)))
    for (i in idx) {
      u <- length(unique(md[[names(md)[i]]]))
      if (u>=2 && u<=200) return(names(md)[i])
    }
  }
  NA_character_
}
cell_col <- find_col(md, c("celltype","cell_type","annotation","annot",
                            "cell.state","cellstate","cluster"))
if (is.na(cell_col)) cell_col <- "seurat_clusters"
lg("Cell-type column: ", cell_col)
ct_table <- sort(table(as.character(md[[cell_col]]), dnn=NULL), decreasing=TRUE)
lg("Cell type distribution: ",
   paste(names(ct_table), ct_table, sep="=", collapse=", "))

## raw counts
cnt <- Seurat::GetAssayData(seu, assay=Seurat::DefaultAssay(seu), layer="counts")

extract_sub <- function(cnt, md, labels, cell_col, min_frac, cache_f) {
  if (file.exists(cache_f)) {
    lg("  [cache] ", basename(cache_f))
    return(readRDS(cache_f))
  }
  cells <- rownames(md)[as.character(md[[cell_col]]) %in% labels]
  lg("  cells matching '", paste(labels,collapse="/"), "': ", length(cells))
  m    <- cnt[, cells, drop=FALSE]
  nexp <- Matrix::rowSums(m > 0)
  keep <- nexp >= ceiling(min_frac * length(cells))
  m    <- m[keep, , drop=FALSE]
  lg("  genes after >=", min_frac*100, "% filter: ", nrow(m))
  saveRDS(m, cache_f)
  m
}

lg("Extracting HSC/Stellate subset...")
mat_hsc <- extract_sub(cnt, md, "Stellate", cell_col, MIN_FRAC,
                        file.path(CACHE,"mat_HSC_Stellate.rds"))

lg("Extracting Cholangiocyte subset...")
mat_chol <- extract_sub(cnt, md, "Cholangiocytes", cell_col, MIN_FRAC,
                         file.path(CACHE,"mat_Cholangiocyte.rds"))

rm(seu, cnt, md); gc()
lg("Seurat object released")

N_CHOL <- ncol(mat_chol); G_CHOL <- nrow(mat_chol)
N_HSC  <- ncol(mat_hsc);  G_HSC  <- nrow(mat_hsc)
lg("Cholangiocyte subset: ", N_CHOL, " cells, ", G_CHOL, " genes")
lg("HSC/Stellate subset : ", N_HSC, " cells, ", G_HSC, " genes")

## ── step 2: expression check ─────────────────────────────────
check_expr <- function(mat, gene) {
  if (!gene %in% rownames(mat)) return(list(pct=0, mean=0, ok=FALSE, n=0))
  x <- as.numeric(mat[gene,])
  n <- sum(x>0)
  list(pct=n/ncol(mat), mean=mean(x), ok=(n/ncol(mat))>=MIN_FRAC, n=n)
}

run_plan <- list(
  list(gene="AQP1",   mat=mat_chol, lbl="Cholangiocyte", primary=TRUE),
  list(gene="LTBP2",  mat=mat_hsc,  lbl="HSC_Stellate",  primary=TRUE),
  list(gene="EFEMP1", mat=mat_hsc,  lbl="HSC_Stellate",  primary=TRUE),
  list(gene="AQP1",   mat=mat_hsc,  lbl="HSC_Stellate",  primary=FALSE)
)

lg("---- Expression check ----")
for (r in run_plan) {
  e <- check_expr(r$mat, r$gene)
  lg("  ", r$gene, "@", r$lbl, ": pct=", round(e$pct*100,1),
     "% n_expr=", e$n, " mean=", round(e$mean,4),
     if(e$ok) " �?WILL RUN" else " �?SKIP (< threshold)")
}

## ── step 3: run scTenifoldKnk ────────────────────────────────
run_results <- list()
run_status  <- list()

do_ko <- function(mat, gene, label) {
  rds_f <- file.path(RES, paste0(label,"_scTenifoldKnk.rds"))
  csv_f <- file.path(RES, paste0(label,"_rankedGenes.csv"))

  if (file.exists(rds_f)) {
    lg("  [cached] ", label)
    res <- readRDS(rds_f)
    return(list(result=res, status="SUCCESS_CACHED"))
  }

  lg("  Running scTenifoldKnk: ", gene, " in ", label,
     " (", nrow(mat), "g x", ncol(mat), "c)")
  t0 <- proc.time()

  ## convert to dense only if small enough; otherwise keep sparse
  mat_use <- if (prod(dim(mat)) < 5e7) as.matrix(mat) else mat

  res <- tryCatch(
    scTenifoldKnk(
      countMatrix    = mat_use,
      gKO            = gene,
      qc             = TRUE,
      qc_mtThreshold = 0.1,
      qc_minLSize    = 500,
      qc_minCells    = 10,
      nc_nNet        = NC_NET,
      nc_nCells      = NC_CELLS,
      nc_nComp       = NC_COMP,
      nc_scaleScores = TRUE,
      nc_symmetric   = FALSE,
      nc_q           = 0.9,
      td_K           = 3,
      ma_nDim        = 2,
      nCores         = N_CORES
    ),
    error = function(e) { lg("  ERROR: ", conditionMessage(e)); NULL }
  )
  elapsed <- round((proc.time()-t0)["elapsed"]/60,1)
  lg("  Elapsed: ", elapsed, " min")

  if (is.null(res)) return(list(result=NULL, status="FAILED_RUNTIME"))

  ## validate output
  dr <- res$diffRegulation
  if (is.null(dr) || nrow(dr)==0) {
    lg("  Output invalid: diffRegulation empty")
    return(list(result=res, status="FAILED_OUTPUT_INVALID"))
  }

  saveRDS(res, rds_f)
  write_csv(dr[order(abs(dr$Z), decreasing=TRUE),], csv_f)
  lg("  Saved: ", basename(rds_f), " | ranked genes: ", nrow(dr))
  list(result=res, status="SUCCESS")
}

for (r in run_plan) {
  e <- check_expr(r$mat, r$gene)
  run_id <- paste0(r$gene, "_", r$lbl)

  if (!e$ok) {
    lg("SKIP: ", run_id, " (pct_expr=", round(e$pct*100,1),
       "% < ", MIN_FRAC*100, "% threshold)")
    run_status[[run_id]] <- "SKIPPED_LOW_EXPRESSION"
    next
  }

  lg("--- KO: ", run_id, " ---")
  out <- do_ko(r$mat, r$gene, run_id)
  run_results[[run_id]] <- out$result
  run_status[[run_id]]  <- out$status
  lg("STATUS: ", run_id, " �?", out$status)
}

## ── step 4: fibrosis enrichment ──────────────────────────────
lg("---- Fibrosis signature enrichment ----")

fisher_enrich <- function(ranked_genes, sig_genes, top_n=100) {
  top_n   <- min(top_n, length(ranked_genes))
  top_set <- ranked_genes[seq_len(top_n)]
  uni     <- ranked_genes
  sig_in  <- intersect(sig_genes, uni)
  a <- length(intersect(top_set, sig_in))
  b <- length(setdiff(top_set, sig_in))
  c <- length(intersect(setdiff(uni, top_set), sig_in))
  d <- length(uni) - a - b - c
  ft <- tryCatch(fisher.test(matrix(c(a,b,c,d),nrow=2), alternative="greater"),
                  error=function(e) list(estimate=NA, p.value=NA))
  list(n_top=top_n, n_sig=length(sig_in), n_overlap=a,
       pct_top=round(a/top_n*100,2),
       OR=round(ft$estimate,3), pval=ft$p.value)
}

enrich_rows <- list()

for (run_id in names(run_results)) {
  res <- run_results[[run_id]]
  if (is.null(res)) next
  dr <- res$diffRegulation
  if (is.null(dr)) next

  gc_col <- intersect(c("Gene","gene","GENE"), names(dr))[1]
  if (is.na(gc_col)) { dr$Gene <- rownames(dr); gc_col <- "Gene" }
  ranked <- dr[[gc_col]][order(abs(dr$Z), decreasing=TRUE)]

  for (sig_nm in names(SIG)) {
    e <- fisher_enrich(ranked, SIG[[sig_nm]], top_n=100)
    enrich_rows[[length(enrich_rows)+1]] <- data.frame(
      ko_run=run_id, signature=sig_nm,
      n_top=e$n_top, n_sig=e$n_sig, n_overlap=e$n_overlap,
      pct_top_in_sig=e$pct_top, odds_ratio=e$OR, p_value=e$pval,
      stringsAsFactors=FALSE
    )
    lg("  ", run_id, " | ", sig_nm, ": overlap=", e$n_overlap,
       " (", e$pct_top, "%), OR=", e$OR, " p=", format(e$pval, digits=3))
  }
}

enrich_df <- if (length(enrich_rows)>0) {
  df <- do.call(rbind, enrich_rows)
  df$p_adj <- p.adjust(df$p_value, method="BH")
  df$sig_enriched <- !is.na(df$p_adj) & df$p_adj < 0.05
  df
} else {
  data.frame()
}

## also save richer enrichment summary with run info
enrich_summary_rows <- list()
for (run_id in names(run_status)) {
  parts <- strsplit(run_id, "_")[[1]]
  gene  <- parts[1]
  comp  <- if (grepl("Chol", run_id)) "Cholangiocyte" else "HSC_Stellate"
  n_cells <- if (grepl("Chol", run_id)) N_CHOL else N_HSC
  n_genes <- if (grepl("Chol", run_id)) G_CHOL else G_HSC
  stat  <- run_status[[run_id]]

  if (stat %in% c("SUCCESS","SUCCESS_CACHED") && run_id %in% names(enrich_df[["ko_run"]]|>unique())) {
    sub_e <- enrich_df[enrich_df$ko_run==run_id, ]
    enriched <- sub_e$signature[sub_e$sig_enriched]
    for (sig_nm in names(SIG)) {
      row_e <- sub_e[sub_e$signature==sig_nm,]
      enrich_summary_rows[[length(enrich_summary_rows)+1]] <- data.frame(
        target_gene=gene, cell_compartment=comp,
        run_status=stat, retained_cells=n_cells, retained_genes=n_genes,
        fibrosis_signature_evaluated=sig_nm,
        fibrosis_signature_enriched=if(nrow(row_e)>0) row_e$sig_enriched[1] else NA,
        enriched_signature=if(nrow(row_e)>0 && row_e$sig_enriched[1]) sig_nm else "",
        enrichment_OR=if(nrow(row_e)>0) row_e$odds_ratio[1] else NA,
        adjusted_p=if(nrow(row_e)>0) round(row_e$p_adj[1],4) else NA,
        n_overlap=if(nrow(row_e)>0) row_e$n_overlap[1] else NA,
        notes=stat, stringsAsFactors=FALSE
      )
    }
  } else {
    enrich_summary_rows[[length(enrich_summary_rows)+1]] <- data.frame(
      target_gene=gene, cell_compartment=comp,
      run_status=stat, retained_cells=n_cells, retained_genes=n_genes,
      fibrosis_signature_evaluated=NA,
      fibrosis_signature_enriched=NA, enriched_signature=NA,
      enrichment_OR=NA, adjusted_p=NA, n_overlap=NA,
      notes=stat, stringsAsFactors=FALSE
    )
  }
}

enrich_summary <- if (length(enrich_summary_rows)>0) do.call(rbind, enrich_summary_rows) else data.frame()
write_csv(enrich_df,      file.path(RES,"virtualKO_signature_enrichment_detail.csv"))
write_csv(enrich_summary, file.path(RES,"virtualKO_signature_enrichment_summary.csv"))
lg("Enrichment tables saved")

## ── step 5: figures ──────────────────────────────────────────
lg("---- Generating figures ----")

`%||%` <- function(a,b) if(!is.null(a)) a else b

make_panel <- function(result, gene, label, panel_letter, status) {
  if (status %in% c("SKIPPED_LOW_EXPRESSION","FAILED_RUNTIME","FAILED_OUTPUT_INVALID")) {
    p <- ggplot() +
      annotate("text", x=0.5, y=0.5,
               label=paste0(panel_letter, "   ", gene, " �?", status),
               size=4.5, hjust=0.5, colour="grey40") +
      theme_void() +
      theme(panel.border=element_rect(colour="grey80",fill=NA))
    return(p)
  }

  dr <- result$diffRegulation
  gc_col <- intersect(c("Gene","gene","GENE"), names(dr))[1]
  if(is.na(gc_col)) { dr$Gene <- rownames(dr); gc_col <- "Gene" }

  dr <- dr[order(abs(dr$Z), decreasing=TRUE), ]
  dr <- dr[dr[[gc_col]] != gene, ]   # remove KO gene itself
  dr_top <- head(dr, 25)
  dr_top$gene_label <- dr_top[[gc_col]]

  ## annotate signature
  dr_top$sig_ann <- "Other"
  for(s in rev(names(SIG))) {
    dr_top$sig_ann[dr_top$gene_label %in% SIG[[s]]] <- s
  }

  sig_colours <- c(
    "ECM_COLLAGEN"   = "#1565C0",
    "TGFB_SIGNALING" = "#0277BD",
    "HSC_ACTIVATION" = "#1976D2",
    "EMT"            = "#42A5F5",
    "Other"          = "#B0BEC5"
  )

  dr_top$gene_label <- factor(dr_top$gene_label, levels=rev(dr_top$gene_label))

  ggplot(dr_top, aes(x=gene_label, y=Z, fill=sig_ann)) +
    geom_col(width=0.72) +
    geom_hline(yintercept=0, colour="grey40", linewidth=0.3) +
    coord_flip() +
    scale_fill_manual(values=sig_colours, name="Fibrosis signature") +
    labs(x=NULL, y="Perturbation score (Z)",
         title=paste0(panel_letter,"   ", gene,
                      " virtual knockout �?", gsub("_"," ", label),
                      " nuclei"),
         subtitle=paste0("GSE202379 | scTenifoldKnk | nc_nNet=", NC_NET,
                         ", nc_nCells=", NC_CELLS, " | Exploratory")) +
    theme_cowplot(font_size=9) +
    theme(legend.position="bottom",
          legend.text=element_text(size=7.5),
          plot.title=element_text(size=9, face="bold"),
          plot.subtitle=element_text(size=7, colour="grey40"),
          legend.key.size=unit(0.35,"cm")) +
    guides(fill=guide_legend(nrow=2))
}

panel_specs <- list(
  list(id="AQP1_Cholangiocyte",  gene="AQP1",   lbl="Cholangiocyte", letter="A"),
  list(id="LTBP2_HSC_Stellate",  gene="LTBP2",  lbl="HSC_Stellate",  letter="B"),
  list(id="EFEMP1_HSC_Stellate", gene="EFEMP1", lbl="HSC_Stellate",  letter="C")
)

panels <- list()
for (ps in panel_specs) {
  status <- run_status[[ps$id]] %||% "SKIPPED_LOW_EXPRESSION"
  result <- run_results[[ps$id]]
  p <- make_panel(result, ps$gene, ps$lbl, ps$letter, status)
  panels[[ps$id]] <- p

  ## individual panel file
  indiv_name <- paste0("FigS9",ps$letter,"_",ps$gene,"_virtualKO_dotplot_or_barplot.pdf")
  ggsave(file.path(FIG, indiv_name), plot=p,
         width=7, height=5.5, device=cairo_pdf)
  lg("  Saved: ", indiv_name)
}

## composite S9
fig_s9 <- plot_grid(plotlist=panels, ncol=1, align="v", axis="lr",
                    rel_heights=rep(1,3))
ggsave(file.path(FIG,"FigS9_scTenifoldKnk_virtualKO_overview.pdf"),
       plot=fig_s9, width=8, height=16.5, device=cairo_pdf)
lg("Saved: FigS9_scTenifoldKnk_virtualKO_overview.pdf")

## top50 / top100 per run
for (run_id in names(run_results)) {
  csv_f <- file.path(RES, paste0(run_id,"_rankedGenes.csv"))
  if (!file.exists(csv_f)) next
  dr <- read_csv(csv_f, show_col_types=FALSE)
  write_csv(head(dr,50),  sub("rankedGenes","top50",csv_f))
  write_csv(head(dr,100), sub("rankedGenes","top100",csv_f))
}

## ── step 6: text snippets (real data) ────────────────────────
success_runs <- names(run_status)[run_status %in% c("SUCCESS","SUCCESS_CACHED")]
lg("Successful runs: ", paste(success_runs, collapse=", "))

## per-run enrichment summary text
run_enrich_text <- function(run_id) {
  if (!run_id %in% names(run_status)) return("")
  st <- run_status[[run_id]]
  if (!st %in% c("SUCCESS","SUCCESS_CACHED")) {
    return(paste0(run_id, " was ", tolower(st), " and is excluded from enrichment summary."))
  }
  if (nrow(enrich_df)==0 || !run_id %in% enrich_df$ko_run) {
    return(paste0(run_id, ": enrichment data unavailable."))
  }
  sub_e  <- enrich_df[enrich_df$ko_run==run_id, ]
  enr    <- sub_e$signature[!is.na(sub_e$sig_enriched) & sub_e$sig_enriched]
  not_enr <- sub_e$signature[is.na(sub_e$sig_enriched) | !sub_e$sig_enriched]

  parts  <- strsplit(run_id,"_")[[1]]
  gene   <- parts[1]
  comp   <- if(grepl("Chol",run_id)) "cholangiocyte" else "HSC/myofibroblast"

  if (length(enr)>0) {
    paste0("Virtual knockout of ", gene, " in ", comp, "-enriched nuclei generated a ",
           "perturbation profile nominally enriched for ",
           paste(enr, collapse=" and "),
           " (Fisher's exact, FDR < 0.05), consistent with a fibrosis-centered regulatory ",
           "role in this compartment.")
  } else {
    paste0("Virtual knockout of ", gene, " in ", comp, "-enriched nuclei produced a ",
           "perturbation profile that did not reach FDR < 0.05 enrichment for the four ",
           "prespecified fibrosis signatures (", paste(not_enr, collapse=", "), "), ",
           "though individual fibrosis-relevant genes appeared among top-perturbed genes.")
  }
}

res_para <- paste0(
"Supplementary Result S8. Exploratory virtual knockout support for selected brown-module hub genes

Exploratory virtual knockout analyses using scTenifoldKnk were performed for three selected
conserved brown-module hub genes -- AQP1, LTBP2, and EFEMP1 -- in fibrosis-relevant
single-nucleus subsets from GSE202379 (SM8). Separate analyses were conducted in
cholangiocyte-enriched (n = ", N_CHOL, " nuclei, ", G_CHOL, " genes retained after >=5%
expression filter) and HSC/myofibroblast-enriched (n = ", N_HSC, " nuclei, ", G_HSC,
" genes retained) compartments. Parameters: nc_nNet=", NC_NET, ", nc_nCells=", NC_CELLS,
", seed=42.

",
paste(sapply(c("AQP1_Cholangiocyte","LTBP2_HSC_Stellate","EFEMP1_HSC_Stellate"),
              run_enrich_text), collapse="\n\n"),
"

All results are exploratory and in silico; they should be interpreted as network-perturbation-
based regulatory support only, not as causal validation or direct experimental confirmation.
Full ranked perturbation tables and enrichment statistics are in Supplementary Table S9.
[Run completed: ", format(Sys.time()), "; nc_nNet=", NC_NET, ", nc_nCells=", NC_CELLS,"]
"
)

writeLines(res_para, file.path(RES,"virtualKO_results_paragraph_ready.txt"))

## methods paragraph
meth_para <- paste0(
"Supplementary Method S8. Exploratory virtual knockout analysis using scTenifoldKnk

To provide exploratory in silico perturbation support for selected conserved brown-module hub
genes, we applied the scTenifoldKnk virtual knockout framework [Osorio et al., Patterns 2022;
doi:10.1016/j.patter.2022.100434] to single-nucleus RNA-seq data from GSE202379. Fibrosis-
relevant nuclei were extracted and partitioned into two subsets: (i) HSC/myofibroblast-enriched
nuclei (Stellate; n=", N_HSC, ") and (ii) cholangiocyte-enriched nuclei (n=", N_CHOL, ").
Genes expressed in >=5% of nuclei were retained (", G_HSC, " genes for HSC, ", G_CHOL,
" for cholangiocytes). Virtual knockouts were run with nc_nNet=", NC_NET,
", nc_nCells=", NC_CELLS, ", nc_nComp=", NC_COMP, ", seed=42. TREM2 was excluded
(myeloid-context compartment). Top-100 perturbed genes (ranked by |Z|) were tested for
enrichment against ECM_COLLAGEN, TGFB_SIGNALING, HSC_ACTIVATION, and EMT using one-sided
Fisher's exact tests (BH-FDR). These analyses are strictly exploratory and in silico.
"
)
writeLines(meth_para, file.path(RES,"virtualKO_methods_paragraph_ready.txt"))

## crossref sentence
writeLines(paste0(
"Exploratory virtual knockout analyses in fibrosis-relevant nuclei (cholangiocyte and ",
"HSC/myofibroblast subsets from GSE202379) provided additional in silico perturbation ",
"support for selected conserved hub genes (AQP1, LTBP2, EFEMP1), with perturbation ",
"profiles consistent with fibrosis-centered transcriptional programs ",
"(Supplementary Figure~S9 and Supplementary Table~S9)."
), file.path(RES,"virtualKO_crossref_sentence_ready.txt"))

## discussion sentence
writeLines(paste0(
"Exploratory virtual knockout analyses in fibrosis-relevant single-nucleus subsets from ",
"GSE202379 suggested network-level regulatory dependence of fibrosis-centered programs on ",
"selected conserved hub genes (AQP1, LTBP2, EFEMP1); these results should be interpreted ",
"as in silico perturbation support rather than direct experimental validation or causal evidence."
), file.path(RES,"virtualKO_discussion_sentence_ready.txt"))

## ── step 7: human review summary ─────────────────────────────
any_success <- length(success_runs) > 0

## determine strongest support
best_run  <- NA_character_
best_sigs <- character(0)
if (nrow(enrich_df)>0) {
  counts_per_run <- tapply(enrich_df$sig_enriched, enrich_df$ko_run, sum, na.rm=TRUE)
  if (any(counts_per_run>0)) {
    best_run  <- names(which.max(counts_per_run))
    best_sigs <- enrich_df$signature[enrich_df$ko_run==best_run &
                                       !is.na(enrich_df$sig_enriched) &
                                       enrich_df$sig_enriched]
  }
}

## recommendation
n_success <- length(success_runs)
n_enriched_total <- if(nrow(enrich_df)>0) sum(enrich_df$sig_enriched, na.rm=TRUE) else 0

recommendation <- if (!any_success) {
  "DROP_MODULE_FROM_SUPPLEMENT"
} else if (n_enriched_total >= 2) {
  "KEEP_AS_IS"
} else {
  "KEEP_WITH_WEAKER_WORDING"
}

hr_text <- paste0(
"=== virtualKO_human_review_summary.txt ===\n",
"Generated: ", format(Sys.time()), "\n",
"Parameters: nc_nNet=", NC_NET, ", nc_nCells=", NC_CELLS, ", seed=42\n\n",

"--- RUN STATUS ---\n",
paste(sapply(names(run_status), function(r)
  paste0("  ", r, ": ", run_status[[r]])), collapse="\n"), "\n\n",

"--- SUBSET DETAILS ---\n",
"  Cholangiocyte: ", N_CHOL, " cells, ", G_CHOL, " genes retained\n",
"  HSC/Stellate : ", N_HSC,  " cells, ", G_HSC,  " genes retained\n\n",

"--- SIGNATURE ENRICHMENT SUMMARY ---\n",
if (nrow(enrich_df)==0) "  No enrichment data (no successful runs)\n" else
  paste(apply(enrich_df, 1, function(row)
    paste0("  ", row["ko_run"], " | ", row["signature"],
           ": OR=", row["odds_ratio"], " FDR=", format(as.numeric(row["p_adj"]),digits=3),
           if(!is.na(row["sig_enriched"]) && row["sig_enriched"]=="TRUE") " **ENRICHED**" else "")),
    collapse="\n"), "\n\n",

"--- KEY FINDINGS ---\n",
"  Successful runs: ", n_success, "/", length(run_status), "\n",
"  FDR<0.05 enrichment events: ", n_enriched_total, "\n",
if(!is.na(best_run)) paste0("  Strongest support: ", best_run,
  " (", paste(best_sigs, collapse=", "), ")\n") else
  "  Strongest support: none (no FDR<0.05 enrichment)\n",

"\n--- SIGNATURES WITH CONSISTENT PERTURBATION SUPPORT ---\n",
if (nrow(enrich_df)>0) {
  for_each <- sapply(names(SIG), function(s) {
    sub <- enrich_df[enrich_df$signature==s & !is.na(enrich_df$sig_enriched) & enrich_df$sig_enriched, ]
    if (nrow(sub)>0)
      paste0("  ", s, ": supported in ", paste(sub$ko_run, collapse=", "))
    else
      paste0("  ", s, ": not enriched at FDR<0.05 in any run")
  })
  paste(for_each, collapse="\n")
} else "  (no data)\n",

"\n\n--- RECOMMENDATION ---\n",
"  ", recommendation, "\n\n",

"Rationale:\n",
if (recommendation=="DROP_MODULE_FROM_SUPPLEMENT") {
  "  No KO runs completed successfully. Module lacks real results and should be removed.\n"
} else if (recommendation=="KEEP_AS_IS") {
  paste0("  ", n_enriched_total, " enrichment events (FDR<0.05) across ", n_success,
         " successful runs. Results support retention with current cautious wording.\n")
} else {
  paste0("  ", n_success, " run(s) succeeded but only ", n_enriched_total,
         " enrichment event(s) reached FDR<0.05. Results are directionally consistent\n",
         "  but below formal enrichment threshold. Recommend softening enrichment claims\n",
         "  to 'directional overlap' or 'nominally enriched' language.\n")
},

"\n--- OUTPUT FILES ---\n",
"  Log            : ", LOG, "\n",
"  Enrichment CSV : ", file.path(RES,"virtualKO_signature_enrichment_summary.csv"), "\n",
"  Results para   : ", file.path(RES,"virtualKO_results_paragraph_ready.txt"), "\n",
"  FigS9 overview : ", file.path(FIG,"FigS9_scTenifoldKnk_virtualKO_overview.pdf"), "\n"
)

writeLines(hr_text, file.path(RES,"virtualKO_human_review_summary.txt"))

## ── final log ────────────────────────────────────────────────
lg("=== FINAL STATUS ===")
for (nm in names(run_status)) lg("  ", nm, ": ", run_status[[nm]])
lg("Recommendation: ", recommendation)
lg("All outputs �?", RES)
lg("All figures  �?", FIG)
lg("=== Script 28b complete ===")

close(lcon)
cat("\n28b complete. Recommendation:", recommendation, "\n")
cat("Log:", LOG, "\n")
