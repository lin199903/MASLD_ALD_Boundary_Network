##############################################################
# real_data_nature_run_main.R
#
# Entry point for manuscript-grounded Nature-style main figures.
# Current scope in this truthful pass:
#   - Fig1
#   - Fig2
#   - Fig3
#   - Fig4
#   - Fig5
##############################################################


cat("======================================================\n")
cat(" real_data_nature main figures\n")
cat(" Truthful, manuscript-grounded Nature-style rebuild\n")
cat("======================================================\n\n")

source("MASLD_ALD/scripts/real_data_nature_fig1_deg_landscape.R", echo = FALSE)
source("MASLD_ALD/scripts/real_data_nature_fig2_module_preservation.R", echo = FALSE)
source("MASLD_ALD/scripts/real_data_nature_fig3_ald_spectrum.R", echo = FALSE)
source("MASLD_ALD/scripts/real_data_nature_fig4_celltype_anchoring.R", echo = FALSE)
source("MASLD_ALD/scripts/real_data_nature_fig5_fibrosis_robustness.R", echo = FALSE)

cat("\nGenerated main figure drafts:\n")
cat("  - real_data_nature_Fig1_DEG_Landscape\n")
cat("  - real_data_nature_Fig2_Module_Preservation\n")
cat("  - real_data_nature_Fig3_ALD_Spectrum\n")
cat("  - real_data_nature_Fig4_CellType_Anchoring\n")
cat("  - real_data_nature_Fig5_Fibrosis_Robustness\n")
cat("\nOutput directory:\n")
cat("  - MASLD_ALD/manuscript/submit_JHEP_Elsevier/JHEP_NEW/figures/real_data_nature/main\n")
