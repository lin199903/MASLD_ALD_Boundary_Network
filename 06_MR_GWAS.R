##############################################################
# MASLD–ALD Study
# Script 06: Mendelian Randomization �?MASLD �?ALD
#            Using OpenGWAS: finn-b-NAFLD + FinnGen ALD endpoints
##############################################################


JWT_TOKEN <- "eyJhbGciOiJSUzI1NiIsImtpZCI6ImFwaS1qd3QiLCJ0eXAiOiJKV1QifQ.eyJpc3MiOiJhcGkub3Blbmd3YXMuaW8iLCJhdWQiOiJhcGkub3Blbmd3YXMuaW8iLCJzdWIiOiJsaW5qdW55aWNuQGdtYWlsLmNvbSIsImlhdCI6MTc3MzEwNzkzMiwiZXhwIjoxNzc0MzE3NTMyfQ.qJ3ltuXrs5nf-GeLxjRMqJf7E1Pz1dO4PTfMXEcDqJtxVey3W_yS2h9WFQeNnxThLJencUi_2XkYSc5aNgQb5A9psuX1duW4u313-q-GPQrm6fuzDRr_v3yc454tr5cTdkDvf47dgeeg-CVQiuD5DwiDgn8Ygt7FhBLSoBMBSs1Ly33hw8F5hwzL2xIgbsb1qORnwKPzRFoY-_6J0jsS1A8QLjii-6AfqOdZNmce-MLaH4UbpL3299ZiqUv1WeFz922H6DEQT9m3nVtM9hlMjMAG5UPxaTe3lLOSlH4we5J4x2JNVnoGWW1nq9qCgb5ZixnjXswbP56oIO0a1r0gJw"

# ieugwasr::get_opengwas_jwt() reads OPENGWAS_JWT (not OPENGWAS_TOKEN)
Sys.setenv(OPENGWAS_JWT = JWT_TOKEN)

library(ieugwasr)
# Verify token is in place
cat("Token present:", nchar(Sys.getenv("OPENGWAS_JWT")) > 10, "\n")
cat("JWT check:", tryCatch({
  j <- ieugwasr::get_opengwas_jwt(); substr(j, 1, 20)
}, error = function(e) e$message), "\n")

library(TwoSampleMR)
library(dplyr)
library(ggplot2)

out_dir <- "MASLD_ALD/output/data"
fig_dir <- "MASLD_ALD/output/figures"

# ════════════════════════════════════════════════════════════
# GWAS IDs (OpenGWAS)
#   MASLD/NAFLD:   finn-b-NAFLD (FinnGen NAFLD GWAS)
#   ALD/Cirrhosis: finn-b-K11_ALCOLIV  (alcoholic liver disease)
#                  finn-b-K11_FIBROCHIRLIV (fibrosis/cirrhosis)
#   Alcohol use:   ieu-b-73  (drinks per week)
# ════════════════════════════════════════════════════════════
gwas_ids <- list(
  NAFLD     = "finn-b-NAFLD",
  ALD       = "finn-b-K11_ALCOLIV",
  Cirrhosis = "finn-b-K11_FIBROCHIRLIV",
  Alcohol   = "ieu-b-73"
)

# ════════════════════════════════════════════════════════════
# 1. Extract instruments (IVs) for each exposure
# ════════════════════════════════════════════════════════════
get_ivs <- function(gwas_id, label, p_thr = 5e-8) {
  cat("Extracting IVs for", label, "(", gwas_id, ")\n")
  ivs <- tryCatch(
    extract_instruments(gwas_id, p1 = p_thr, clump = TRUE),
    error = function(e) { cat("ERROR:", e$message, "\n"); NULL }
  )
  if (!is.null(ivs)) {
    cat("  IVs found:", nrow(ivs), "\n")
    ivs$label <- label
  }
  ivs
}

iv_nafld   <- get_ivs(gwas_ids$NAFLD,     "NAFLD")
iv_ald     <- get_ivs(gwas_ids$ALD,       "ALD")
iv_alcohol <- get_ivs(gwas_ids$Alcohol,   "Alcohol")

# ════════════════════════════════════════════════════════════
# 2. Bidirectional MR: NAFLD �?ALD
# ════════════════════════════════════════════════════════════
run_mr_pair <- function(ivs_exp, outcome_id, outcome_label, exp_label) {
  if (is.null(ivs_exp)) { cat("No IVs for", exp_label, "\n"); return(NULL) }
  cat("\nMR:", exp_label, "�?, outcome_label, "\n")

  out_data <- tryCatch(
    extract_outcome_data(snps = ivs_exp$SNP, outcomes = outcome_id),
    error = function(e) { cat("ERROR extracting outcome:", e$message, "\n"); NULL }
  )
  if (is.null(out_data)) return(NULL)

  dat <- harmonise_data(ivs_exp, out_data)
  dat_use <- dat[dat$mr_keep, ]
  if (nrow(dat_use) == 0) { cat("  No SNPs pass harmonisation �?skipping\n"); return(NULL) }

  res <- mr(dat, method_list = c("mr_ivw", "mr_egger_regression",
                                  "mr_weighted_median", "mr_weighted_mode"))
  if (is.null(res) || nrow(res) == 0) { cat("  MR returned no results\n"); return(NULL) }
  res$exposure_label <- exp_label
  res$outcome_label  <- outcome_label

  # Sensitivity
  het <- mr_heterogeneity(dat)
  plt <- mr_pleiotropy_test(dat)

  cat("  IVW OR =", round(exp(res$b[res$method=="Inverse variance weighted"]), 3),
      " p =", signif(res$pval[res$method=="Inverse variance weighted"], 3), "\n")
  cat("  Egger intercept p =", signif(plt$pval, 3), "\n")

  list(res = res, het = het, plt = plt, dat = dat)
}

# NAFLD �?ALD
mr_nafld_ald <- run_mr_pair(iv_nafld, gwas_ids$ALD, "ALD", "NAFLD")
# ALD �?NAFLD
mr_ald_nafld <- run_mr_pair(iv_ald, gwas_ids$NAFLD, "NAFLD", "ALD")
# Alcohol �?NAFLD (causal role of alcohol in MASLD)
mr_alc_nafld <- run_mr_pair(iv_alcohol, gwas_ids$NAFLD, "NAFLD", "Alcohol_use")
# Alcohol �?ALD
mr_alc_ald   <- run_mr_pair(iv_alcohol, gwas_ids$ALD, "ALD", "Alcohol_use")

# ════════════════════════════════════════════════════════════
# 3. Forest plot of all MR results
# ════════════════════════════════════════════════════════════
all_mr <- bind_rows(
  lapply(list(mr_nafld_ald, mr_ald_nafld, mr_alc_nafld, mr_alc_ald),
         function(x) if (!is.null(x)) x$res)
)

if (nrow(all_mr) > 0) {
  all_mr_ivw <- all_mr %>%
    filter(method == "Inverse variance weighted") %>%
    mutate(
      OR     = exp(b),
      OR_lo  = exp(b - 1.96 * se),
      OR_hi  = exp(b + 1.96 * se),
      label  = paste0(exposure_label, " �?", outcome_label)
    )

  p_mr_forest <- ggplot(all_mr_ivw,
                         aes(y = label, x = OR, xmin = OR_lo, xmax = OR_hi)) +
    geom_pointrange(color = "#CC3333", size = 0.7) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +
    scale_x_log10() +
    labs(title = "MR: NAFLD �?ALD (bidirectional)",
         x = "Odds ratio (log scale, IVW)", y = NULL) +
    theme_classic(base_size = 11)

  ggsave(file.path(fig_dir, "MR_bidirectional_forest.pdf"),
         p_mr_forest, width = 7, height = 4)
}

# ════════════════════════════════════════════════════════════
# 4. Save
# ════════════════════════════════════════════════════════════
saveRDS(list(
  nafld_ald = mr_nafld_ald,
  ald_nafld = mr_ald_nafld,
  alc_nafld = mr_alc_nafld,
  alc_ald   = mr_alc_ald
), file.path(out_dir, "MR_results.rds"))

if (nrow(all_mr) > 0) {
  write.csv(all_mr, file.path(out_dir, "MR_all_results.csv"), row.names = FALSE)
}

cat("\n�?Script 06 complete.\n")
