source("scripts/config_GSE103001.R", encoding = "UTF-8")

counts <- read.csv(
  cfg_real$counts_file,
  row.names = 1,
  check.names = FALSE
)

meta <- read.csv(
  cfg_real$metadata_file,
  stringsAsFactors = FALSE
)

counts <- as.matrix(counts)
storage.mode(counts) <- "numeric"

stopifnot(
  ncol(counts) == 44,
  all(meta$sample_id %in% colnames(counts)),
  all(is.finite(counts)),
  all(counts >= 0),
  all(counts == floor(counts))
)

meta <- meta[match(colnames(counts), meta$sample_id), ]
stopifnot(identical(meta$sample_id, colnames(counts)))

libs <- colSums(counts)
cpm <- sweep(counts, 2, libs, "/") * 1e6

ms <- min(table(meta$group))
keep <- rowSums(cpm >= cfg_real$cpm_min) >= ms

cat("\n--- REAL DATA FILTER AUDIT ---\n")
cat("Genes before filtering:", nrow(counts), "\n")
cat("Genes retained:", sum(keep), "\n")
cat("Genes removed:", sum(!keep), "\n")
cat("Minimum samples:", ms, "\n")
cat("CXCL8 present:", "CXCL8" %in% rownames(counts), "\n")
cat("CXCL8 retained:", "CXCL8" %in% rownames(counts) && keep["CXCL8"], "\n")

stopifnot(sum(keep) >= 10)

cat("\nPASS: Real count matrix and filtering audit\n")
