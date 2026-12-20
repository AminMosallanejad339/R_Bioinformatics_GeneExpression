source("scripts/config_GSE103001.R", encoding = "UTF-8")

stopifnot(
  identical(cfg_real$gene_of_interest, "ENSG00000169429"),
  identical(cfg_real$patient_col, "patient"),
  identical(cfg_real$de_method, "deseq2")
)

cat("PASS: persistent real configuration verified\n")
