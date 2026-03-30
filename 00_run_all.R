##############################################################
# MASLD-ALD Study
# Script 00: Master run file
#
# Usage:
#   - Full pipeline (default): source("MASLD_ALD/scripts/00_run_all.R")
#   - Core only (skip heavier cross-dataset/validation blocks):
#       Sys.setenv(MASLD_ALD_RUN_OPTIONAL = "0")
#       source("MASLD_ALD/scripts/00_run_all.R")
##############################################################


run_optional <- Sys.getenv("MASLD_ALD_RUN_OPTIONAL", unset = "1") == "1"
run_scst_scaffold <- Sys.getenv("MASLD_ALD_RUN_SCST", unset = "0") == "1"
run_scst_core <- Sys.getenv("MASLD_ALD_RUN_SCST_CORE", unset = "0") == "1"
run_scst_extended <- Sys.getenv("MASLD_ALD_RUN_SCST_EXT", unset = "0") == "1"
run_ext_robust <- Sys.getenv("MASLD_ALD_RUN_EXT_ROBUST", unset = "0") == "1"

cat("=== MASLD-ALD pipeline start ===\n")
cat("Optional blocks:", ifelse(run_optional, "ON", "OFF"), "\n\n")
cat("scRNA/ST scaffold:", ifelse(run_scst_scaffold, "ON", "OFF"), "\n\n")
cat("scRNA/ST core:", ifelse(run_scst_core, "ON", "OFF"), "\n\n")
cat("scRNA/ST extended:", ifelse(run_scst_extended, "ON", "OFF"), "\n\n")
cat("External robustness:", ifelse(run_ext_robust, "ON", "OFF"), "\n\n")

# Core analysis
source("MASLD_ALD/scripts/01_download_ALD_data.R")
source("MASLD_ALD/scripts/02_reparse_GSE135251.R")
source("MASLD_ALD/scripts/03_process_ALD_datasets.R")
source("MASLD_ALD/scripts/04_DEG_both_diseases.R")
source("MASLD_ALD/scripts/05_WGCNA_and_intersection.R")
source("MASLD_ALD/scripts/05b_preservation_and_hubs.R")
source("MASLD_ALD/scripts/06_MR_GWAS.R")
source("MASLD_ALD/scripts/07_validation_enrichment.R")
source("MASLD_ALD/scripts/08_main_figures.R")

if (run_optional) {
  source("MASLD_ALD/scripts/09_cell_deconvolution.R")
  source("MASLD_ALD/scripts/10_GSE103580_ALD_spectrum.R")
  source("MASLD_ALD/scripts/11_direct_contrast.R")
  source("MASLD_ALD/scripts/22_build_fig10_degset_only.R")
  source("MASLD_ALD/scripts/12_GSE126848_brown_validation.R")
}

if (run_scst_scaffold) {
  source("MASLD_ALD/scripts/13_scst_upgrade_scaffold.R")
}

if (run_scst_core) {
  source("MASLD_ALD/scripts/14_download_scst_core_data.R")
  source("MASLD_ALD/scripts/15_GSE202379_sc_anchor_pseudobulk.R")
}

if (run_scst_extended) {
  source("MASLD_ALD/scripts/16_cell_communication_contextualization.R")
  source("MASLD_ALD/scripts/17_GSE278662_spatial_contextualization.R")
  source("MASLD_ALD/scripts/18_build_fig6_panel_set.R")
  source("MASLD_ALD/scripts/19_GSE236382_annotation_and_comm.R")
  source("MASLD_ALD/scripts/20_build_fig7cd_dual_topology.R")
  source("MASLD_ALD/scripts/21_build_fig7_abcd_unified.R")
}

if (run_ext_robust) {
  source("MASLD_ALD/scripts/23_external_robustness_gse240729.R")
  source("MASLD_ALD/scripts/24_external_robustness_gse270043_audit.R")
  source("MASLD_ALD/scripts/25_external_robustness_megamasld_adapter.R")
}

cat("\n=== MASLD-ALD pipeline complete ===\n")
cat("Outputs: MASLD_ALD/output/\n")
