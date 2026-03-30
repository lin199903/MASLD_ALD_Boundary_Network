##############################################################
# MASLD-ALD Study
# Script 24: External robustness extension (GSE270043 readiness audit)
# - Curate longitudinal AH liver biopsy metadata (d0/d28 pairs)
# - Establish pairing/treatment structure
# - Record expression-level availability boundary from GEO
##############################################################

suppressPackageStartupMessages({
  library(GEOquery)
  library(dplyr)
  library(readr)
  library(stringr)
})

ROOT_DIR <- ".."
PROJ_DIR <- file.path(ROOT_DIR, "MASLD_ALD")
OUT_DATA <- file.path(PROJ_DIR, "output", "data")
OUT_TAB <- file.path(PROJ_DIR, "output", "tables")
EXT_DIR <- file.path(OUT_DATA, "external", "GSE270043")

dir.create(EXT_DIR, recursive = TRUE, showWarnings = FALSE)
options(timeout = 1200)

message("=== Script 24: GSE270043 readiness audit ===")

g <- getGEO("GSE270043", GSEMatrix = TRUE, getGPL = FALSE)
if (length(g) < 1) stop("Failed to load GSE270043.")
obj <- g[[1]]
pd <- pData(obj)

title_col <- "title"
src_col <- grep("^source_name_ch1$", colnames(pd), ignore.case = TRUE, value = TRUE)[1]
supp_col <- grep("^supplementary_file_1$", colnames(pd), ignore.case = TRUE, value = TRUE)[1]

if (is.na(src_col) || is.na(supp_col)) stop("Required metadata columns missing in GSE270043.")

md <- data.frame(
  sample = as.character(pd$geo_accession),
  title = as.character(pd[[title_col]]),
  source = as.character(pd[[src_col]]),
  supplementary_file_1 = as.character(pd[[supp_col]]),
  relation = as.character(pd[["relation"]]),
  stringsAsFactors = FALSE
)

is_liver <- grepl("liver", md$source, ignore.case = TRUE) | grepl("Liver,", md$title, fixed = TRUE)
md_liver <- md[is_liver, , drop = FALSE]

md_liver$timepoint <- ifelse(
  grepl("d28", md_liver$title, ignore.case = TRUE), "d28",
  ifelse(grepl("d0", md_liver$title, ignore.case = TRUE), "d0", NA_character_)
)
md_liver$treatment <- ifelse(
  grepl("Canakinumab", md_liver$title, ignore.case = TRUE), "Canakinumab",
  ifelse(grepl("Placebo", md_liver$title, ignore.case = TRUE), "Placebo", NA_character_)
)
md_liver$patient_id <- str_match(md_liver$title, "patient\\s+([0-9]+)")[, 2]

pair_tbl <- md_liver %>%
  filter(!is.na(patient_id), !is.na(timepoint)) %>%
  distinct(patient_id, timepoint, .keep_all = TRUE) %>%
  count(patient_id, name = "n_timepoints")

paired_ids <- pair_tbl$patient_id[pair_tbl$n_timepoints >= 2]
md_liver$paired_status <- ifelse(md_liver$patient_id %in% paired_ids, "paired_d0_d28", "unpaired_or_incomplete")

summary_tbl <- data.frame(
  metric = c(
    "total_samples_in_series",
    "liver_samples_identified",
    "liver_d0_samples",
    "liver_d28_samples",
    "paired_patients_d0_d28",
    "samples_with_nonNONE_supplementary_file_1"
  ),
  value = c(
    nrow(md),
    nrow(md_liver),
    sum(md_liver$timepoint == "d0", na.rm = TRUE),
    sum(md_liver$timepoint == "d28", na.rm = TRUE),
    length(unique(paired_ids)),
    sum(md_liver$supplementary_file_1 != "NONE", na.rm = TRUE)
  ),
  stringsAsFactors = FALSE
)

design_tbl <- md_liver %>%
  filter(!is.na(patient_id), !is.na(timepoint)) %>%
  select(sample, patient_id, timepoint, treatment, paired_status, relation, supplementary_file_1) %>%
  arrange(patient_id, timepoint)

write_csv(md_liver, file.path(EXT_DIR, "GSE270043_liver_metadata_curated.csv"))
write_csv(design_tbl, file.path(EXT_DIR, "GSE270043_longitudinal_design_table.csv"))
write_csv(summary_tbl, file.path(OUT_TAB, "GSE270043_readiness_summary.csv"))

has_processed_expression <- any(md_liver$supplementary_file_1 != "NONE", na.rm = TRUE)
status <- ifelse(has_processed_expression, "processed_expression_detected", "no_processed_expression_in_GEO_matrix")

writeLines(
  c(
    "GSE270043 longitudinal AH readiness audit:",
    paste0("- Total GEO samples: ", nrow(md)),
    paste0("- Liver samples curated: ", nrow(md_liver)),
    paste0("- d0 samples: ", sum(md_liver$timepoint == "d0", na.rm = TRUE)),
    paste0("- d28 samples: ", sum(md_liver$timepoint == "d28", na.rm = TRUE)),
    paste0("- Paired d0/d28 patients: ", length(unique(paired_ids))),
    paste0("- GEO supplementary_file_1 != NONE among liver samples: ", sum(md_liver$supplementary_file_1 != "NONE", na.rm = TRUE)),
    paste0("- Status: ", status),
    "- Interpretation boundary: longitudinal design structure is curated and ready; expression-level signature scoring requires processed counts or quantification pipeline from raw SRA."
  ),
  con = file.path(OUT_TAB, "GSE270043_readiness_audit.txt")
)

message("Saved: GSE270043 readiness tables and audit.")
message("=== Script 24 complete ===")
