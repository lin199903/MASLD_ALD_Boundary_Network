##############################################################
# MASLD-ALD Study
# Script 25: External robustness extension (MegaMASLD adapter)
# - Record public resource metadata (preprint + GitHub)
# - Provide import schema for optional exported score table
# - Run trend checks if local export is available
##############################################################

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
})

ROOT_DIR <- ".."
PROJ_DIR <- file.path(ROOT_DIR, "MASLD_ALD")
OUT_DATA <- file.path(PROJ_DIR, "output", "data")
OUT_TAB <- file.path(PROJ_DIR, "output", "tables")
OUT_FIG <- file.path(PROJ_DIR, "output", "figures")
EXT_DIR <- file.path(OUT_DATA, "external", "MegaMASLD")

dir.create(EXT_DIR, recursive = TRUE, showWarnings = FALSE)

message("=== Script 25: MegaMASLD adapter ===")

resource_tbl <- data.frame(
  item = c("preprint", "shiny_tool", "github_repo"),
  url = c(
    "https://www.biorxiv.org/content/10.1101/2024.07.21.603199v1",
    "https://bioanalytics-hs.shinyapps.io/MegaMASLD/",
    "https://github.com/chenghongsheng/MegaMASLD"
  ),
  role = c(
    "large integrated MASLD transcriptomic resource context",
    "interactive exploration interface",
    "analysis script repository"
  ),
  stringsAsFactors = FALSE
)
write_csv(resource_tbl, file.path(EXT_DIR, "MegaMASLD_resource_registry.csv"))

schema_tbl <- data.frame(
  required_column = c(
    "sample_or_group_id",
    "masld_stratum",
    "brown_score",
    "shared_score",
    "masld_metabolic_score",
    "ah_weighted_immune_score"
  ),
  description = c(
    "sample- or group-level identifier",
    "ordered MASLD category/stage/cluster label",
    "score for BROWN_MODULE_FULL",
    "score for SHARED_DEG_COMPONENT",
    "score for MASLD_ENRICHED_COMPONENT",
    "score for AH_DOMINANT_IMMUNE_COMPONENT"
  ),
  stringsAsFactors = FALSE
)
write_csv(schema_tbl, file.path(EXT_DIR, "MegaMASLD_expected_import_schema.csv"))

input_file <- file.path(EXT_DIR, "MegaMASLD_signature_export.csv")
if (!file.exists(input_file)) {
  writeLines(
    c(
      "MegaMASLD adapter status: no local score export detected.",
      "Place a file at output/data/external/MegaMASLD/MegaMASLD_signature_export.csv",
      "with the columns specified in MegaMASLD_expected_import_schema.csv.",
      "Interpretation boundary: this resource is treated as large integrated MASLD contextualization,",
      "not as a matched independent biopsy validation cohort."
    ),
    con = file.path(OUT_TAB, "MegaMASLD_adapter_audit.txt")
  )
  message("No MegaMASLD_signature_export.csv found; wrote adapter audit and schema.")
  message("=== Script 25 complete (schema-only mode) ===")
  quit(save = "no")
}

df <- read_csv(input_file, show_col_types = FALSE)
req <- schema_tbl$required_column
missing_cols <- setdiff(req, colnames(df))
if (length(missing_cols) > 0) {
  stop("MegaMASLD_signature_export.csv missing required columns: ", paste(missing_cols, collapse = ", "))
}

df$masld_stratum <- factor(df$masld_stratum, levels = unique(df$masld_stratum))
score_cols <- c("brown_score", "shared_score", "masld_metabolic_score", "ah_weighted_immune_score")

trend <- df %>%
  group_by(masld_stratum) %>%
  summarize(across(all_of(score_cols), ~ median(.x, na.rm = TRUE)), .groups = "drop") %>%
  tidyr::pivot_longer(cols = all_of(score_cols), names_to = "signature", values_to = "median_score")

trend$signature <- factor(
  trend$signature,
  levels = score_cols,
  labels = c("Brown module", "Shared DEG set", "MASLD-enriched metabolic", "AH-weighted immune")
)

p <- ggplot(trend, aes(x = masld_stratum, y = median_score, color = signature, group = signature)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  scale_color_manual(values = c("#7f5d2a", "#4d4d4d", "#1f77b4", "#d95f02")) +
  labs(
    title = "MegaMASLD contextual signature trends",
    subtitle = "Large integrated MASLD resource (descriptive contextualization)",
    x = "MASLD stratum",
    y = "Median score",
    color = NULL
  ) +
  theme_classic(base_size = 10.5) +
  theme(legend.position = "bottom")

ggsave(file.path(OUT_FIG, "Fig12_MegaMASLD_Contextualization.pdf"), p, width = 9, height = 5.2)
write_csv(trend, file.path(OUT_TAB, "MegaMASLD_signature_trend_summary.csv"))

writeLines(
  c(
    "MegaMASLD adapter status: local export processed.",
    paste0("- Imported rows: ", nrow(df)),
    "- Output: Fig12_MegaMASLD_Contextualization.pdf",
    "- Interpretation boundary: large integrated MASLD contextualization; not matched biopsy-level independent validation."
  ),
  con = file.path(OUT_TAB, "MegaMASLD_adapter_audit.txt")
)

message("Saved: Fig12_MegaMASLD_Contextualization.pdf and trend summary.")
message("=== Script 25 complete ===")
