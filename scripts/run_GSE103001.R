options(stringsAsFactors = FALSE)

source("config.R", local = globalenv(), encoding = "UTF-8")
source("scripts/config_GSE103001.R", local = globalenv(), encoding = "UTF-8")
source("R/helpers.R", local = globalenv(), encoding = "UTF-8")
source("R/gsea.R", local = globalenv(), encoding = "UTF-8")
source("R/steps.R", local = globalenv(), encoding = "UTF-8")
source("R/pipeline.R", local = globalenv(), encoding = "UTF-8")

cat("\nSTARTING REAL GSE103001 PIPELINE\n")
cat("Paired design: ~ patient + group\n\n")

# Keep this run separate from previous analysis outputs.
cfg_real$out_dir <- "outputs/GSE103001_paired_edgeR_GSEA"

ctx <- run_pipeline(cfg_real)

cat("\n--- PIPELINE SUMMARY ---\n")
cat("Failed step:", if (is.null(ctx$failed_step)) "None" else ctx$failed_step, "\n")
cat("Output directory:", ctx$outdir, "\n")
cat("GSEA status:", if (is.null(ctx$gsea_status)) "Not available" else ctx$gsea_status, "\n")
if (!is.null(ctx$gsea_metadata)) {
  cat("GSEA mapped genes:", ctx$gsea_metadata$unique_entrez_genes, "\n")
}
if (!is.null(ctx$gsea)) {
  cat("GSEA GO terms:", nrow(as.data.frame(ctx$gsea)), "\n")
}
cat("DE design:", if (is.null(ctx$de_design)) "Not available" else ctx$de_design, "\n")

cat("\n--- STEP STATUS ---\n")
for (i in seq_along(ctx$status)) {
  cat(sprintf("Step %02d: %s\n", i, ctx$status[[i]]))
}

if (!is.null(ctx$res)) {
  cat("\n--- DIFFERENTIAL EXPRESSION ---\n")
  cat("Result dimensions:", paste(dim(ctx$res), collapse = " x "), "\n")
  if ("padj" %in% names(ctx$res)) {
    cat("Significant genes (padj < 0.05):",
        sum(!is.na(ctx$res$padj) & ctx$res$padj < 0.05), "\n")
  }
}

if (!is.null(ctx$checks)) {
  cat("\n--- FINAL CHECKS ---\n")
  print(ctx$checks)
}

if (!is.null(ctx$outdir) && dir.exists(ctx$outdir)) {
  cat("\n--- OUTPUT FILES ---\n")
  files <- list.files(ctx$outdir, recursive = TRUE)
  cat("File count:", length(files), "\n")
  print(files)
}

if (!is.null(ctx$failed_step)) {
  stop("Pipeline failed at step ", ctx$failed_step,
       ". See step status above.")
}

if (length(ctx$status) < 24 || any(!grepl("^OK$", unlist(ctx$status)))) {
  stop("Pipeline did not complete all 24 steps successfully.")
}

if (is.null(ctx$res) || nrow(ctx$res) == 0) {
  stop("Differential expression results are missing or empty.")
}

cat("\nPIPELINE COMPLETED: all 24 steps passed.\n")