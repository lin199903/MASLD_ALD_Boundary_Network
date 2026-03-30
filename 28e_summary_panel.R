library(dplyr)
library(ggplot2)

ROOT    <- "."
RES_DIR <- file.path(ROOT, "output/results/28_scTenifoldKnk_virtualKO")
FIG_DIR <- file.path(ROOT, "output/figures/28_scTenifoldKnk_virtualKO")

detail_csv <- file.path(RES_DIR, "virtualKO_signature_enrichment_detail.csv")
out_summ   <- file.path(FIG_DIR, "FigS9A_summary_enrichment_dotplot.pdf")

df <- read.csv(detail_csv, stringsAsFactors = FALSE)

df <- df %>%
  mutate(
    ko_label = case_when(
      ko_run == "AQP1_Cholangiocyte"  ~ "AQP1\n(Cholangiocyte)",
      ko_run == "LTBP2_HSC_Stellate"  ~ "LTBP2\n(HSC/Stellate)",
      ko_run == "EFEMP1_HSC_Stellate" ~ "EFEMP1\n(HSC/Stellate)"
    ),
    ko_label = factor(ko_label,
      levels = rev(c("AQP1\n(Cholangiocyte)","LTBP2\n(HSC/Stellate)","EFEMP1\n(HSC/Stellate)"))),
    sig_label = factor(signature,
      levels = c("ECM_COLLAGEN","TGFB_SIGNALING","HSC_ACTIVATION","EMT")),
    log2OR = log2(pmax(odds_ratio, 0.001)),
    log2OR_display = pmax(pmin(log2OR, 2.5), -2.5)
  )

p <- ggplot(df, aes(x = sig_label, y = ko_label)) +
  geom_tile(fill = "grey97", colour = "grey75", linewidth = 0.35) +
  geom_point(data = filter(df, n_overlap == 0),
             shape = 4, size = 5, stroke = 1.2, color = "grey60") +
  geom_point(data = filter(df, n_overlap > 0),
             aes(size = n_overlap, fill = log2OR_display),
             shape = 21, stroke = 0.5, color = "grey30") +
  geom_text(data = filter(df, n_overlap > 0),
            aes(label = n_overlap),
            color = "white", fontface = "bold", size = 3.6) +
  geom_text(data = filter(df, p_value < 0.05),
            aes(label = "\u2020"), color = "#c0392b",
            size = 5.5, nudge_x = 0.43, nudge_y = 0.30, fontface = "bold") +
  geom_text(data = filter(df, p_value < 0.05),
            aes(label = sprintf("FDR=%.2f", p_adj)),
            color = "#c0392b", size = 2.7, nudge_y = -0.42, fontface = "italic") +
  scale_fill_gradient2(
    name = expression(log[2](OR)),
    low = "#2166ac", mid = "grey92", high = "#d73027",
    midpoint = 0, limits = c(-2.5, 2.5), na.value = "grey70"
  ) +
  scale_size_continuous(name = "n overlap\n(genes)", range = c(4, 14),
                        breaks = c(1, 3, 6, 11)) +
  scale_x_discrete(labels = c("ECM_COLLAGEN","TGFB_SIGNALING","HSC_ACTIVATION","EMT")) +
  labs(
    title    = "Fibrosis-signature enrichment: exploratory virtual knockout summary",
    subtitle = "Top-100 perturbed genes vs. 4 prespecified fibrosis signatures (Fisher's exact, BH-FDR)",
    x = NULL, y = NULL,
    caption = paste0(
      "\u2020 raw P < 0.05 (not multiple-testing corrected).",
      " No test survived BH-FDR < 0.05.\n",
      "Dot size = n overlap genes; colour = log\u2082(OR); X = zero overlap.",
      " Universe: 500-gene focused set per compartment."
    )
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title      = element_text(face = "bold", size = 11),
    plot.subtitle   = element_text(size = 8.5, color = "grey45"),
    plot.caption    = element_text(size = 8.0, color = "grey45", hjust = 0),
    axis.text.x     = element_text(size = 10),
    axis.text.y     = element_text(size = 10),
    panel.grid      = element_blank(),
    legend.position = "right",
    plot.margin     = margin(8, 10, 8, 8)
  ) +
  annotate("text", x = 4.48, y = 3.52,
           label = "No test survived BH-FDR < 0.05",
           hjust = 1, vjust = 0, size = 2.9,
           color = "#c0392b", fontface = "italic")

ggsave(out_summ, plot = p, width = 8, height = 4, device = "pdf")
cat("[28e] Saved:", out_summ, "\n")
cat("[28e] Done.\n")
