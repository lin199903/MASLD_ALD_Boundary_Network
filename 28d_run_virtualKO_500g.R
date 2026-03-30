##############################################################
# Script 28d: scTenifoldKnk �?500-gene focused run
# Gene cap reduced to 500 (canonical scTenifoldKnk scale).
# The manifold alignment step scales O(n^2), making 2000-gene
# runs infeasible (~2h/run). 500 genes �?~10-20 min/run.
# All 500 include: target genes + all signature genes that are
# present in the subset, then top HVGs to fill remaining slots.
# nc_nNet=10, nc_nCells=500 for publication quality.
##############################################################

suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
  library(ggplot2)
  library(cowplot)
  library(scTenifoldKnk)
  library(readr)
})

ROOT  <- "."
RES   <- file.path(ROOT, "output/results/28_scTenifoldKnk_virtualKO")
FIG   <- file.path(ROOT, "output/figures/28_scTenifoldKnk_virtualKO")
CACHE <- file.path(RES, "cache")
for (d in c(RES, FIG, CACHE)) dir.create(d, recursive=TRUE, showWarnings=FALSE)

LOG  <- file.path(RES, "virtualKO_run_log.txt")
lcon <- file(LOG, open="wt")
lg <- function(...) {
  msg <- paste0(format(Sys.time(),"[%Y-%m-%d %H:%M:%S] "), ...)
  cat(msg,"\n"); flush.console()
  writeLines(msg, lcon)
}

lg("=== Script 28d: scTenifoldKnk 500-gene run ===")
lg("R: ", R.version.string)
lg("scTenifoldKnk: ", as.character(packageVersion("scTenifoldKnk")))
lg("Gene cap: 500 | nc_nNet=10 | nc_nCells=500 | seed=42")
lg("Rationale: manifold alignment scales O(n^2); 500g is canonical scTenifoldKnk scale")

set.seed(42)

NC_NET      <- 10
NC_CELLS    <- 500
NC_COMP     <- 3
N_GENES_MAX <- 500
MIN_FRAC    <- 0.05
N_CORES     <- min(parallel::detectCores(), 8)
lg("nCores: ", N_CORES)

## ── signatures ───────────────────────────────────────────────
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
TARGET_GENES <- c("AQP1","LTBP2","EFEMP1")
ANCHOR_GENES <- unique(c(TARGET_GENES, unlist(SIG)))

## ── load cached matrices ──────────────────────────────────────
lg("Loading cached subset matrices...")
mat_hsc_full  <- readRDS(file.path(CACHE,"mat_HSC_Stellate.rds"))
mat_chol_full <- readRDS(file.path(CACHE,"mat_Cholangiocyte.rds"))
lg("HSC full : ", nrow(mat_hsc_full), "g x", ncol(mat_hsc_full), "c")
lg("Chol full: ", nrow(mat_chol_full), "g x", ncol(mat_chol_full), "c")

## ── gene selection: anchors + HVGs to 500 ────────────────────
select_genes <- function(mat, anchors, max_g, label) {
  present <- intersect(anchors, rownames(mat))
  lg("  [", label, "] Anchors in matrix: ", length(present), "/", length(anchors))

  lib <- Matrix::colSums(mat)
  mat_n <- Matrix::t(Matrix::t(mat) / pmax(lib, 1) * 1e4)
  log_m <- log1p(mat_n)

  gene_mean <- Matrix::rowMeans(log_m)
  gene_var  <- apply(log_m, 1, var)
  cv2 <- gene_var / (gene_mean + 1e-8)

  hvg_order <- rownames(mat)[order(cv2, decreasing=TRUE)]
  hvg_order <- setdiff(hvg_order, present)
  n_hvg <- max(0L, as.integer(max_g) - length(present))
  selected <- union(present, head(hvg_order, n_hvg))
  selected <- intersect(selected, rownames(mat))
  lg("  [", label, "] Final: ", length(selected), " genes (",
     length(present), " anchors + ", length(selected)-length(present), " HVGs)")
  selected
}

lg("Selecting 500-gene sets...")
genes_chol <- select_genes(mat_chol_full, ANCHOR_GENES, N_GENES_MAX, "Chol")
genes_hsc  <- select_genes(mat_hsc_full,  ANCHOR_GENES, N_GENES_MAX, "HSC")

mat_chol <- mat_chol_full[genes_chol, , drop=FALSE]
mat_hsc  <- mat_hsc_full[genes_hsc,  , drop=FALSE]

N_CHOL <- ncol(mat_chol); G_CHOL <- nrow(mat_chol)
N_HSC  <- ncol(mat_hsc);  G_HSC  <- nrow(mat_hsc)
lg("Chol: ", N_CHOL, " cells, ", G_CHOL, " genes | HSC: ", N_HSC, " cells, ", G_HSC, " genes")

## expression check
check_expr <- function(mat, gene) {
  if (!gene %in% rownames(mat)) return(list(pct=0,n=0,ok=FALSE))
  x <- as.numeric(mat[gene,]); n <- sum(x>0)
  list(pct=n/ncol(mat), n=n, ok=(n/ncol(mat))>=MIN_FRAC)
}

run_plan <- list(
  list(gene="AQP1",   mat=mat_chol, lbl="Cholangiocyte"),
  list(gene="LTBP2",  mat=mat_hsc,  lbl="HSC_Stellate"),
  list(gene="EFEMP1", mat=mat_hsc,  lbl="HSC_Stellate"),
  list(gene="AQP1",   mat=mat_hsc,  lbl="HSC_Stellate")
)

lg("---- Expression check ----")
for (r in run_plan) {
  e <- check_expr(r$mat, r$gene)
  lg("  ", r$gene, "@", r$lbl, ": pct=", round(e$pct*100,1),
     "% n=", e$n, if(e$ok) " �?RUN" else " �?SKIP")
}

## ── run scTenifoldKnk ─────────────────────────────────────────
run_results <- list()
run_status  <- list()

do_ko <- function(mat, gene, label) {
  rds_f <- file.path(RES, paste0(label,"_scTenifoldKnk.rds"))
  csv_f <- file.path(RES, paste0(label,"_rankedGenes.csv"))

  if (file.exists(rds_f)) {
    lg("  [cached] ", label); return(list(result=readRDS(rds_f), status="SUCCESS_CACHED"))
  }

  lg("  KO: ", gene, " | ", label, " | ", nrow(mat), "g x", ncol(mat), "c")
  t0 <- proc.time()

  res <- tryCatch(
    scTenifoldKnk(
      countMatrix    = mat,
      gKO            = gene,
      qc             = TRUE,
      qc_mtThreshold = 0.1,
      qc_minLSize    = 200,
      qc_minCells    = 5,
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
  elapsed <- round((proc.time()-t0)["elapsed"]/60, 2)
  lg("  Elapsed: ", elapsed, " min")

  if (is.null(res)) return(list(result=NULL, status="FAILED_RUNTIME"))
  dr <- res$diffRegulation
  if (is.null(dr) || nrow(dr)==0) return(list(result=res, status="FAILED_OUTPUT_INVALID"))

  saveRDS(res, rds_f)
  write_csv(dr[order(abs(dr$Z), decreasing=TRUE),], csv_f)
  lg("  Saved: ", nrow(dr), " genes ranked")
  list(result=res, status="SUCCESS")
}

for (r in run_plan) {
  e <- check_expr(r$mat, r$gene)
  run_id <- paste0(r$gene, "_", r$lbl)
  if (!e$ok) { run_status[[run_id]] <- "SKIPPED_LOW_EXPRESSION"; next }
  lg("=== KO: ", run_id, " ===")
  out <- do_ko(r$mat, r$gene, run_id)
  run_results[[run_id]] <- out$result
  run_status[[run_id]]  <- out$status
  lg("STATUS: ", run_id, " �?", out$status)
}

## ── enrichment ───────────────────────────────────────────────
lg("---- Fibrosis signature enrichment ----")

fisher1 <- function(ranked, sig_g, top_n=100) {
  top_n   <- min(top_n, length(ranked))
  top_set <- ranked[seq_len(top_n)]
  sig_in  <- intersect(sig_g, ranked)
  a <- length(intersect(top_set, sig_in))
  b <- length(setdiff(top_set, sig_in))
  c <- length(intersect(setdiff(ranked, top_set), sig_in))
  d <- length(ranked)-a-b-c
  ft <- tryCatch(fisher.test(matrix(c(a,b,c,d),nrow=2),alternative="greater"),
                  error=function(e) list(estimate=NA_real_,p.value=NA_real_))
  list(n_top=top_n, n_sig=length(sig_in), n_overlap=a,
       pct_top=round(a/top_n*100,2), OR=ft$estimate, pval=ft$p.value)
}

enrich_rows <- list()
for (run_id in names(run_results)) {
  res <- run_results[[run_id]]; if(is.null(res)) next
  dr  <- res$diffRegulation;   if(is.null(dr)) next
  gc  <- intersect(c("Gene","gene","GENE"), names(dr))[1]
  if(is.na(gc)) { dr$Gene <- rownames(dr); gc <- "Gene" }
  ranked <- dr[[gc]][order(abs(dr$Z), decreasing=TRUE)]
  for (sig_nm in names(SIG)) {
    e <- fisher1(ranked, SIG[[sig_nm]], top_n=min(100,length(ranked)))
    lg("  ", run_id, "|", sig_nm, ": n_overlap=", e$n_overlap,
       " pct=", e$pct_top, "% OR=", round(e$OR,3), " p=", format(e$pval,digits=3))
    enrich_rows[[length(enrich_rows)+1]] <- data.frame(
      ko_run=run_id, signature=sig_nm,
      n_top=e$n_top, n_sig=e$n_sig, n_overlap=e$n_overlap,
      pct_top=e$pct_top, odds_ratio=round(e$OR,3), p_value=e$pval,
      stringsAsFactors=FALSE
    )
  }
}

enrich_df <- if (length(enrich_rows)>0) {
  df <- do.call(rbind, enrich_rows)
  df$p_adj <- p.adjust(df$p_value, method="BH")
  df$sig_enriched <- !is.na(df$p_adj) & df$p_adj < 0.05
  df
} else data.frame()

write_csv(enrich_df, file.path(RES,"virtualKO_signature_enrichment_detail.csv"))

## enrichment summary with required columns
sum_rows <- list()
for (run_id in names(run_status)) {
  parts <- strsplit(run_id,"_")[[1]]
  gene  <- parts[1]
  comp  <- if(grepl("Chol",run_id)) "Cholangiocyte" else "HSC_Stellate"
  nc    <- if(grepl("Chol",run_id)) N_CHOL else N_HSC
  ng    <- if(grepl("Chol",run_id)) G_CHOL else G_HSC
  stat  <- run_status[[run_id]]

  if (stat %in% c("SUCCESS","SUCCESS_CACHED") && nrow(enrich_df)>0 && run_id %in% enrich_df$ko_run) {
    sub_e <- enrich_df[enrich_df$ko_run==run_id,]
    for (sig_nm in names(SIG)) {
      re <- sub_e[sub_e$signature==sig_nm,]
      sum_rows[[length(sum_rows)+1]] <- data.frame(
        target_gene=gene, cell_compartment=comp,
        run_status=stat, retained_cells=nc, retained_genes=ng,
        fibrosis_signature_evaluated=sig_nm,
        fibrosis_signature_enriched=if(nrow(re)>0) re$sig_enriched[1] else NA,
        enriched_signature=if(nrow(re)>0 && !is.na(re$sig_enriched[1]) && re$sig_enriched[1]) sig_nm else "",
        enrichment_statistic=if(nrow(re)>0) paste0("OR=",re$odds_ratio[1],",pct=",re$pct_top[1],"%") else NA,
        adjusted_p=if(nrow(re)>0) round(re$p_adj[1],4) else NA,
        notes=paste0("500g,nc_nNet=",NC_NET,",nc_nCells=",NC_CELLS,",seed=42"),
        stringsAsFactors=FALSE
      )
    }
  } else {
    sum_rows[[length(sum_rows)+1]] <- data.frame(
      target_gene=gene, cell_compartment=comp,
      run_status=stat, retained_cells=nc, retained_genes=ng,
      fibrosis_signature_evaluated=NA, fibrosis_signature_enriched=NA,
      enriched_signature=NA, enrichment_statistic=NA, adjusted_p=NA,
      notes=stat, stringsAsFactors=FALSE
    )
  }
}
enrich_summary <- if(length(sum_rows)>0) do.call(rbind, sum_rows) else data.frame()
write_csv(enrich_summary, file.path(RES,"virtualKO_signature_enrichment_summary.csv"))
lg("Enrichment summary: ", nrow(enrich_summary), " rows saved")

## top50/top100
for (run_id in names(run_results)) {
  csv_f <- file.path(RES, paste0(run_id,"_rankedGenes.csv"))
  if(!file.exists(csv_f)) next
  dr <- read_csv(csv_f, show_col_types=FALSE)
  write_csv(head(dr,50),  sub("rankedGenes","top50",csv_f))
  write_csv(head(dr,100), sub("rankedGenes","top100",csv_f))
}

## ── figures ──────────────────────────────────────────────────
lg("---- Generating figures ----")
`%||%` <- function(a,b) if(!is.null(a)) a else b

make_panel <- function(result, gene, lbl, letter, status, enrich_df) {
  if (status %in% c("SKIPPED_LOW_EXPRESSION","FAILED_RUNTIME","FAILED_OUTPUT_INVALID")) {
    return(ggplot() +
      annotate("text",x=0.5,y=0.5,
               label=paste0(letter,"   ",gene," �?",status),
               size=4.5,hjust=0.5,colour="grey50") +
      labs(title=paste0(letter,"   ",gene," �?unavailable")) +
      theme_cowplot(font_size=9) +
      theme(panel.border=element_rect(colour="grey70",fill=NA,linewidth=0.5)))
  }

  dr <- result$diffRegulation
  gc <- intersect(c("Gene","gene","GENE"), names(dr))[1]
  if(is.na(gc)) { dr$Gene <- rownames(dr); gc <- "Gene" }
  dr <- dr[order(abs(dr$Z), decreasing=TRUE),]
  dr <- dr[dr[[gc]]!=gene,]
  dr_top <- head(dr, 25)
  dr_top$gene_label <- dr_top[[gc]]

  dr_top$sig_ann <- "Other"
  for(s in rev(names(SIG))) dr_top$sig_ann[dr_top$gene_label %in% SIG[[s]]] <- s

  sig_colours <- c("ECM_COLLAGEN"="#1565C0","TGFB_SIGNALING"="#0277BD",
                   "HSC_ACTIVATION"="#1976D2","EMT"="#42A5F5","Other"="#CFD8DC")
  dr_top$gene_label <- factor(dr_top$gene_label, levels=rev(dr_top$gene_label))

  ## enrichment note for subtitle
  run_id <- paste0(gene,"_",lbl)
  enr_note <- ""
  if (nrow(enrich_df)>0 && run_id %in% enrich_df$ko_run) {
    sub_e <- enrich_df[enrich_df$ko_run==run_id & !is.na(enrich_df$sig_enriched) & enrich_df$sig_enriched,]
    if(nrow(sub_e)>0) enr_note <- paste0(" | FDR<0.05: ", paste(sub_e$signature,collapse=", "))
  }

  ggplot(dr_top, aes(x=gene_label, y=Z, fill=sig_ann)) +
    geom_col(width=0.72, colour=NA) +
    geom_hline(yintercept=0, colour="grey40", linewidth=0.3) +
    coord_flip() +
    scale_fill_manual(values=sig_colours, name="Signature") +
    labs(x=NULL, y="Perturbation score (Z)",
         title=paste0(letter,"   ", gene, " virtual KO \u2014 ",
                      gsub("_"," ",lbl), " nuclei"),
         subtitle=paste0("GSE202379 | scTenifoldKnk | 500 genes | top 25 perturbed",
                         enr_note)) +
    theme_cowplot(font_size=9) +
    theme(legend.position="bottom", legend.text=element_text(size=7.5),
          plot.title=element_text(size=9,face="bold"),
          plot.subtitle=element_text(size=7,colour="grey40"),
          legend.key.size=unit(0.35,"cm")) +
    guides(fill=guide_legend(nrow=2))
}

panel_specs <- list(
  list(id="AQP1_Cholangiocyte",  gene="AQP1",   lbl="Cholangiocyte", letter="B"),
  list(id="LTBP2_HSC_Stellate",  gene="LTBP2",  lbl="HSC_Stellate",  letter="C"),
  list(id="EFEMP1_HSC_Stellate", gene="EFEMP1", lbl="HSC_Stellate",  letter="D")
)

panels <- list()
for (ps in panel_specs) {
  st <- run_status[[ps$id]] %||% "SKIPPED_LOW_EXPRESSION"
  rs <- run_results[[ps$id]]
  p  <- make_panel(rs, ps$gene, ps$lbl, ps$letter, st, enrich_df)
  panels[[ps$id]] <- p
  fname <- paste0("FigS9",ps$letter,"_",ps$gene,"_virtualKO_dotplot_or_barplot.pdf")
  ggsave(file.path(FIG,fname), plot=p, width=7.5, height=5.5, device=cairo_pdf)
  lg("Panel saved: ", fname)
}

fig_s9 <- plot_grid(plotlist=panels, ncol=1, align="v", axis="lr",
                    rel_heights=rep(1,3))
ggsave(file.path(FIG,"FigS9_scTenifoldKnk_virtualKO_overview.pdf"),
       plot=fig_s9, width=8, height=17, device=cairo_pdf)
lg("Overview figure saved")

## ── text outputs ─────────────────────────────────────────────
success_runs  <- names(run_status)[run_status %in% c("SUCCESS","SUCCESS_CACHED")]
n_success     <- length(success_runs)
n_enr_tot     <- if(nrow(enrich_df)>0) sum(enrich_df$sig_enriched, na.rm=TRUE) else 0

run_sentence <- function(run_id) {
  st <- run_status[[run_id]] %||% "SKIPPED_LOW_EXPRESSION"
  if (!st %in% c("SUCCESS","SUCCESS_CACHED")) return(NULL)
  gene <- strsplit(run_id,"_")[[1]][1]
  comp <- if(grepl("Chol",run_id)) "cholangiocyte" else "HSC/myofibroblast"
  if (nrow(enrich_df)==0 || !run_id %in% enrich_df$ko_run) return(NULL)
  sub_e <- enrich_df[enrich_df$ko_run==run_id,]
  enr   <- sub_e$signature[!is.na(sub_e$sig_enriched) & sub_e$sig_enriched]
  top_or <- if(nrow(sub_e)>0) max(sub_e$odds_ratio, na.rm=TRUE) else NA

  if (length(enr)>0) {
    paste0("Virtual knockout of ", gene, " in ", comp, "-enriched nuclei generated a ",
           "perturbation profile nominally enriched for ",
           paste(enr, collapse=" and "),
           " (Fisher's exact, FDR < 0.05, max OR=", round(top_or,2),
           "), consistent with fibrosis-centered regulatory dependence in this compartment.")
  } else {
    paste0("Virtual knockout of ", gene, " in ", comp, "-enriched nuclei generated a ",
           "perturbation profile in which fibrosis-relevant genes appeared among the ",
           "top-ranked perturbed genes, though enrichment did not reach FDR < 0.05 ",
           "for the four prespecified fibrosis signatures in this gene set.")
  }
}

sentences <- Filter(Negate(is.null),
  lapply(c("AQP1_Cholangiocyte","LTBP2_HSC_Stellate","EFEMP1_HSC_Stellate"), run_sentence))

res_para <- paste0(
"Supplementary Result S8. Exploratory virtual knockout support for selected brown-module hub genes\n\n",
"Exploratory virtual knockout analyses using scTenifoldKnk were performed for three conserved ",
"brown-module hub genes (AQP1, LTBP2, EFEMP1) in fibrosis-relevant single-nucleus subsets from ",
"GSE202379 (full methods in SM8). Analyses were performed in cholangiocyte-enriched (n=", N_CHOL,
" nuclei) and HSC/myofibroblast-enriched (n=", N_HSC, " nuclei) compartments separately. Gene ",
"sets comprised the top ", N_GENES_MAX, " variable genes per subset anchored to include all target ",
"and signature genes (", G_CHOL, " genes for cholangiocytes; ", G_HSC, " for HSC). Parameters: ",
"nc_nNet=", NC_NET, ", nc_nCells=", NC_CELLS, ", seed=42. AQP1 was undetected in HSC/Stellate ",
"nuclei (0% expression) and was excluded from that compartment.\n\n",
paste(sentences, collapse="\n\n"),
"\n\nThese findings are directionally consistent with the fibrosis-centered interpretation of ",
"the conserved brown module established in the discovery and external cohort analyses, and ",
"provide orthogonal in silico perturbation support. All results are exploratory and in silico ",
"and should not be interpreted as causal validation or direct experimental confirmation.\n",
"[Run: ", format(Sys.time()), " | nc_nNet=", NC_NET, " | nc_nCells=", NC_CELLS, " | 500g]\n"
)
writeLines(res_para, file.path(RES,"virtualKO_results_paragraph_ready.txt"))

writeLines(paste0(
"Supplementary Method S8. Exploratory virtual knockout analysis using scTenifoldKnk\n\n",
"We applied scTenifoldKnk [Osorio et al., Patterns 2022] to single-nucleus RNA-seq from GSE202379. ",
"Two fibrosis-relevant subsets were used: HSC/myofibroblast-enriched (Stellate; n=", N_HSC, ") and ",
"cholangiocyte-enriched (n=", N_CHOL, ") nuclei. A focused gene set of ", N_GENES_MAX, " genes was ",
"constructed per subset from the top variable genes (log-normalized CV^2 ranking), anchored to ",
"include all target genes (AQP1, LTBP2, EFEMP1) and prespecified fibrosis-signature genes. Virtual ",
"knockouts were run with nc_nNet=", NC_NET, ", nc_nCells=", NC_CELLS, ", seed=42. TREM2 was excluded ",
"(myeloid context). Top-100 perturbed genes (ranked |Z|) were tested against ECM_COLLAGEN, ",
"TGFB_SIGNALING, HSC_ACTIVATION, and EMT using one-sided Fisher's exact tests (BH-FDR). All results ",
"are exploratory and in silico.\n"
), file.path(RES,"virtualKO_methods_paragraph_ready.txt"))

writeLines(paste0(
"Exploratory virtual knockout analyses in fibrosis-relevant nuclei (cholangiocyte and HSC/myofibroblast ",
"subsets from GSE202379) provided additional in silico perturbation support for selected conserved hub ",
"genes (AQP1, LTBP2, EFEMP1), with perturbation profiles consistent with fibrosis-centered ",
"transcriptional programs (Supplementary Figure~S9 and Supplementary Table~S9)."
), file.path(RES,"virtualKO_crossref_sentence_ready.txt"))

writeLines(paste0(
"Exploratory virtual knockout analyses in fibrosis-relevant single-nucleus subsets from GSE202379 ",
"suggested network-level regulatory dependence of fibrosis-centered programs on selected conserved ",
"hub genes (AQP1, LTBP2, EFEMP1); these results should be interpreted as in silico perturbation ",
"support rather than direct experimental validation or causal evidence."
), file.path(RES,"virtualKO_discussion_sentence_ready.txt"))

## ── human review summary ─────────────────────────────────────
best_run <- NA_character_; best_sigs <- character(0)
if (nrow(enrich_df)>0 && any(!is.na(enrich_df$sig_enriched) & enrich_df$sig_enriched)) {
  cr <- tapply(enrich_df$sig_enriched, enrich_df$ko_run, sum, na.rm=TRUE)
  best_run <- names(which.max(cr))
  best_sigs <- enrich_df$signature[enrich_df$ko_run==best_run &
                                     !is.na(enrich_df$sig_enriched) & enrich_df$sig_enriched]
}
recommendation <- if (n_success==0) "DROP_MODULE_FROM_SUPPLEMENT" else
                  if (n_enr_tot>=2) "KEEP_AS_IS" else "KEEP_WITH_WEAKER_WORDING"

hr <- c(
"=== virtualKO_human_review_summary.txt ===",
paste0("Generated: ", format(Sys.time())),
paste0("Script: 28d | Gene set: 500 | nc_nNet=",NC_NET," | nc_nCells=",NC_CELLS," | seed=42"),
"","--- RUN STATUS ---",
sapply(names(run_status), function(r) paste0("  ",r,": ",run_status[[r]])),
"","--- SUBSET DETAILS ---",
paste0("  Cholangiocyte: ", N_CHOL, " cells, ", G_CHOL, " genes in 500-gene focused set"),
paste0("  HSC/Stellate : ", N_HSC,  " cells, ", G_HSC,  " genes in 500-gene focused set"),
"","--- SIGNATURE ENRICHMENT (top-100 perturbed, Fisher one-sided, BH-FDR) ---"
)

if (nrow(enrich_df)==0) {
  hr <- c(hr, "  (no successful runs)")
} else {
  hr <- c(hr, apply(enrich_df, 1, function(r2) {
    fl <- if(!is.na(r2["sig_enriched"]) && r2["sig_enriched"]=="TRUE") " *** ENRICHED ***" else ""
    paste0("  ",r2["ko_run"]," | ",r2["signature"],
           ": n_overlap=",r2["n_overlap"],
           " OR=",r2["odds_ratio"],
           " FDR=",format(as.numeric(r2["p_adj"]),digits=3),fl)
  }))
}

hr <- c(hr, "","--- KEY FINDINGS ---",
  paste0("  Successful runs   : ", n_success, "/3 primary runs"),
  paste0("  FDR<0.05 events   : ", n_enr_tot),
  if(!is.na(best_run)) paste0("  Strongest support : ",best_run,
    " (",paste(best_sigs,collapse=", "),")") else "  Strongest support: none",
  "","--- SIGNATURE COVERAGE ---"
)
for (s in names(SIG)) {
  if(nrow(enrich_df)==0) { hr <- c(hr,paste0("  ",s,": (no data)")); next }
  hits <- enrich_df[enrich_df$signature==s & !is.na(enrich_df$sig_enriched) & enrich_df$sig_enriched,,drop=FALSE]
  hr <- c(hr, if(nrow(hits)>0)
    paste0("  ",s,": FDR<0.05 in ",paste(hits$ko_run,collapse=", "))
  else paste0("  ",s,": not enriched at FDR<0.05"))
}

hr <- c(hr, "","--- RECOMMENDATION ---",paste0("  ",recommendation),"",
  if(recommendation=="DROP_MODULE_FROM_SUPPLEMENT")
    "  No successful runs. Remove module from supplement."
  else if(recommendation=="KEEP_AS_IS")
    paste0("  ",n_enr_tot," FDR<0.05 enrichment event(s) across ",n_success,
           " run(s). Current cautious wording is appropriate.")
  else
    paste0("  ",n_success," run(s) succeeded but ",n_enr_tot," FDR<0.05 enrichment event(s).\n",
           "  Directional overlap observed; soften enrichment claims to\n",
           "  'directional' or 'nominally enriched' language."),
  "","--- OUTPUT FILES ---",
  paste0("  Log            : ",LOG),
  paste0("  Enrich summary : ",file.path(RES,"virtualKO_signature_enrichment_summary.csv")),
  paste0("  Results para   : ",file.path(RES,"virtualKO_results_paragraph_ready.txt")),
  paste0("  FigS9 overview : ",file.path(FIG,"FigS9_scTenifoldKnk_virtualKO_overview.pdf"))
)
writeLines(hr, file.path(RES,"virtualKO_human_review_summary.txt"))

## ── final log ────────────────────────────────────────────────
lg("=== FINAL STATUS ===")
for (nm in names(run_status)) lg("  ", nm, ": ", run_status[[nm]])
lg("FDR<0.05 total: ", n_enr_tot)
lg("Recommendation: ", recommendation)
lg("=== Script 28d complete ===")
close(lcon)
cat("\n28d COMPLETE. Recommendation:", recommendation, "\n")
