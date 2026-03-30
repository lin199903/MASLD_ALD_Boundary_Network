##############################################################
# real_data_nature_run_supplementary.R
#
# Initializes a truthful supplementary-figure migration branch for
# Nature-style redraws. This script does NOT fabricate any panels.
# It collects the currently cited truthful supplementary assets,
# writes a migration registry, and prepares the output structure
# for subsequent real-data redraw scripts.
##############################################################

source("MASLD_ALD/scripts/real_data_nature_theme.R")

cat("=== real_data_nature: supplementary migration scaffold ===\n")

legacy_fig_dir <- file.path(supp_submit_dir, "figures")

registry <- supplementary_figure_registry %>%
  mutate(
    legacy_path = file.path(legacy_fig_dir, current_asset),
    copied_reference = file.path(real_data_nature_ref_dir, current_asset),
    exists = file.exists(legacy_path)
  )

for (i in seq_len(nrow(registry))) {
  if (isTRUE(registry$exists[i])) {
    file.copy(registry$legacy_path[i], registry$copied_reference[i], overwrite = TRUE)
  }
}

dir.create(file.path(real_data_nature_supp_dir, "draft_outputs"), recursive = TRUE, showWarnings = FALSE)

write.csv(
  registry,
  file.path(real_data_nature_supp_dir, "real_data_nature_supplementary_registry.csv"),
  row.names = FALSE
)

readme_lines <- c(
  "# real_data_nature supplementary branch",
  "",
  "This directory is reserved for truthful Nature-style supplementary redraws.",
  "No mock/simulated generator is used here.",
  "",
  "Subdirectories:",
  "- `reference_truthful_assets/`: copied baseline assets currently cited by the supplementary manuscript",
  "- `draft_outputs/`: new real-data Nature-style supplementary figures as they are rebuilt",
  "",
  "Registry:",
  "- `real_data_nature_supplementary_registry.csv` tracks each supplementary figure, its current truthful asset, and the target redraw script."
)

writeLines(readme_lines, file.path(real_data_nature_supp_dir, "README.md"))

cat("Copied ", sum(registry$exists), " truthful supplementary reference assets.\n", sep = "")
cat("Registry written to:\n")
cat("  ", file.path(real_data_nature_supp_dir, "real_data_nature_supplementary_registry.csv"), "\n", sep = "")
