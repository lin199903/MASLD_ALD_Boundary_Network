## 28f_regen_AQP1_panel.R
## Regenerate FigS9B_AQP1 bar plot from valid rankedGenes.csv (14:06 run)
## Does NOT re-run scTenifoldKnk; reads existing CSV output only.

library(ggplot2)
library(cowplot)
library(readr)
library(dplyr)

ROOT    <- "."
RES_DIR <- file.path(ROOT, "output/results/28_scTenifoldKnk_virtualKO")
FIG_DIR <- file.path(ROOT, "output/figures/28_scTenifoldKnk_virtualKO")

## ── signatures (copied from 28d) ─────────────────────────────────────────────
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

## ── load ranked genes ─────────────────────────────────────────────────────────
ranked_csv <- file.path(RES_DIR, "AQP1_Cholangiocyte_rankedGenes.csv")
cat("[28f] Reading ranked genes from:", ranked_csv, "\n")
dr <- read_csv(ranked_csv, show_col_types = FALSE)
cat("[28f] Rows:", nrow(dr), "\n")

## identify gene column (handles gene/Gene/GENE)
gc <- intersect(c("Gene","gene","GENE"), names(dr))[1]
if (is.na(gc)) { dr$Gene <- rownames(dr); gc <- "Gene" }

## sort by |Z| descending, exclude the KO gene itself
dr <- dr[order(abs(dr$Z), decreasing = TRUE), ]
dr <- dr[dr[[gc]] != "AQP1", ]
dr_top <- head(dr, 25)
dr_top$gene_label <- dr_top[[gc]]

## annotate signature membership
dr_top$sig_ann <- "Other"
for (s in rev(names(SIG))) {
  dr_top$sig_ann[dr_top$gene_label %in% SIG[[s]]] <- s
}

## check enrichment in top 100
dr_top100 <- head(dr, 100)
top100_genes <- dr_top100[[gc]]
n_total <- nrow(dr)
enr_note <- ""
for (sig_nm in names(SIG)) {
  n_sig   <- length(SIG[[sig_nm]])
  n_ov    <- sum(top100_genes %in% SIG[[sig_nm]])
  # Fisher's exact
  mat <- matrix(c(n_ov, 100 - n_ov,
                  n_sig - n_ov, n_total - 100 - (n_sig - n_ov)),
                nrow = 2)
  ft <- fisher.test(mat, alternative = "greater")
  cat(sprintf("[28f] AQP1 / %-15s : n_overlap=%d OR=%.3f p=%.4f\n",
              sig_nm, n_ov, ft$estimate, ft$p.value))
}

sig_colours <- c("ECM_COLLAGEN"="#1565C0","TGFB_SIGNALING"="#0277BD",
                 "HSC_ACTIVATION"="#1976D2","EMT"="#42A5F5","Other"="#CFD8DC")
dr_top$gene_label <- factor(dr_top$gene_label, levels = rev(dr_top$gene_label))

p <- ggplot(dr_top, aes(x = gene_label, y = Z, fill = sig_ann)) +
  geom_col(width = 0.72, colour = NA) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  coord_flip() +
  scale_fill_manual(values = sig_colours, name = "Signature") +
  labs(x = NULL, y = "Perturbation score (Z)",
       title = "B   AQP1 virtual KO \u2014 Cholangiocyte nuclei",
       subtitle = "GSE202379 | scTenifoldKnk | 500 genes | top 25 perturbed") +
  theme_cowplot(font_size = 9) +
  theme(legend.position = "bottom", legend.text = element_text(size = 7.5),
        plot.title = element_text(size = 9, face = "bold"),
        plot.subtitle = element_text(size = 7, colour = "grey40"),
        legend.key.size = unit(0.35, "cm")) +
  guides(fill = guide_legend(nrow = 2))

out_pdf <- file.path(FIG_DIR, "FigS9A_AQP1_virtualKO_dotplot_or_barplot.pdf")
ggsave(out_pdf, plot = p, width = 7.5, height = 5.5, device = cairo_pdf)
cat("[28f] Saved:", out_pdf, "\n")
cat("[28f] Done.\n")
