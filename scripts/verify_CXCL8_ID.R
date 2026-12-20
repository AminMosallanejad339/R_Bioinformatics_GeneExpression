source("scripts/config_GSE103001.R", encoding = "UTF-8")

counts <- read.csv(
  cfg_real$counts_file,
  row.names = 1,
  check.names = FALSE
)

gene_id <- "ENSG00000169429"

cat("CXCL8 Ensembl ID:", gene_id, "\n")
cat("Present in matrix:", gene_id %in% rownames(counts), "\n")

if (!gene_id %in% rownames(counts)) {
  stop("CXCL8 Ensembl ID was not found. Do not change the configuration.")
}

cfg_real$gene_of_interest <- gene_id

saveRDS(cfg_real, "data/GSE103001/processed/config_real.rds")

cat("Configured gene:", cfg_real$gene_of_interest, "\n")
cat("\nPASS: CXCL8 identifier verified and configuration saved\n")
