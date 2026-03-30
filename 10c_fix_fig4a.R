source("MASLD_ALD/scripts/config_jhep_v2.R")
suppressMessages({library(ggplot2); library(dplyr)})

ct_raw <- read.csv("MASLD_ALD/output/data/celltype_ME_correlation.csv")
ct_names <- ct_raw[[1]]
ct_mat   <- ct_raw[, -1, drop = FALSE]

ct_corr <- data.frame()
for (j in seq_len(ncol(ct_mat))) {
  ct_corr <- rbind(ct_corr, data.frame(
    cell_type = ct_names,
    module    = gsub("^ME", "", names(ct_mat)[j]),
    r         = ct_mat[[j]],
    stringsAsFactors = FALSE
  ))
}

ct_corr$sig <- ifelse(!is.na(ct_corr$r) & abs(ct_corr$r) >= 0.35,
                      sprintf("%.2f", ct_corr$r), "")
ct_corr$cell_type <- gsub("_", " ", ct_corr$cell_type)

p4a <- ggplot(ct_corr, aes(x = module, y = cell_type)) +
  geom_point(aes(size = abs(r), fill = r), shape = 21,
             color = "grey40", stroke = 0.4) +
  geom_text(aes(label = sig), size = 3, color = "grey20") +
  scale_fill_gradient2(low = pal$blue, mid = "white", high = pal$red,
                       midpoint = 0, limits = c(-1, 1), name = "Pearson r") +
  scale_size_continuous(range = c(1.5, 11), name = "|r|") +
  labs(tag = "A", x = "MASLD module", y = NULL,
       title = "Module\u2013cell type correlation") +
  theme_pub(12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1),
        legend.position = "right",
        panel.grid.major = element_blank())

save_plot("MASLD_ALD/manuscript/submit_JHEP_Elsevier/figures/Fig_CellDeconv_ME_Corr",
          p4a, width = 8.4, height = 5.5)
cat("Done\n")
