brown_genes <- scan("MASLD_ALD/output/data/scst_signatures/BROWN_MODULE_FULL.txt",
                    what = "character", quiet = TRUE)
shared_df <- read.csv("MASLD_ALD/output/data/shared_DEGs_direction.csv")
core_genes <- intersect(brown_genes, shared_df[["gene"]])
core <- shared_df[shared_df[["gene"]] %in% core_genes, ]
core <- core[order(-abs(core[["logFC_MASLD"]])), ]
cat("Core genes:", nrow(core), "\n")
write.csv(core, "MASLD_ALD/output/data/Table_S19_BrownCore28.csv", row.names = FALSE)
cat("Saved Table_S19_BrownCore28.csv\n")
print(core[, c("gene", "logFC_MASLD", "logFC_ALD", "direction")])
