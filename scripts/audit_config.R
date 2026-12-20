source("scripts/config_GSE103001.R", encoding = "UTF-8")

cat("min_samples:", if (is.null(cfg_real$min_samples)) "NULL" else cfg_real$min_samples, "\n")
cat("patient_col:", cfg_real$patient_col, "\n")
cat("DE method:", cfg_real$de_method, "\n")
