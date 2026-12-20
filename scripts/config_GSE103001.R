source("config.R", encoding = "UTF-8")

cfg_real <- cfg

cfg_real$counts_file  <- "data/GSE103001/processed/counts.csv"
cfg_real$metadata_file <- "data/GSE103001/processed/metadata.csv"
cfg_real$out_dir <- "outputs/GSE103001_paired"

cfg_real$sample_col <- "sample_id"
cfg_real$group_col <- "group"
cfg_real$patient_col <- "patient"
cfg_real$gene_of_interest <- "ENSG00000169429"

cfg_real$control_level <- "Normal"
cfg_real$case_level <- "Tumor"
cfg_real$de_method <- "deseq2"

cat("\n--- REAL DATA CONFIGURATION ---\n")
print(cfg_real)

stopifnot(
  file.exists(cfg_real$counts_file),
  file.exists(cfg_real$metadata_file),
  identical(cfg_real$sample_col, "sample_id"),
  identical(cfg_real$group_col, "group"),
  identical(cfg_real$patient_col, "patient"),
  identical(cfg_real$control_level, "Normal"),
  identical(cfg_real$case_level, "Tumor"),
  identical(cfg_real$de_method, "deseq2")
)

cat("\nPASS: Real dataset configuration validated\n")
