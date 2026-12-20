options(stringsAsFactors = FALSE)

base <- "outputs/GSE103001_paired_edgeR_GSEA"
out  <- "outputs/GSE103001_sensitivity"

dir.create(out, recursive = TRUE, showWarnings = FALSE)

# 1. Read original data and QC results
counts <- read.csv(
  "data/GSE103001/processed/counts.csv",
  row.names = 1,
  check.names = FALSE
)

meta <- read.csv(
  "data/GSE103001/processed/metadata.csv",
  check.names = FALSE
)

qc <- read.csv(
  file.path(base, "tables/qc_metrics.csv"),
  check.names = FALSE
)

stopifnot(
  all(c("sample_id", "patient", "group") %in% names(meta)),
  all(c("sample", "flag") %in% names(qc))
)

# 2. Identify QC-passing samples
qc$sample <- as.character(qc$sample)
meta$sample_id <- as.character(meta$sample_id)

if (!all(meta$sample_id %in% colnames(counts))) {
  stop("Metadata sample IDs do not match count matrix columns.")
}

qc_flag <- setNames(as.character(qc$flag), qc$sample)

meta$qc_flag <- unname(qc_flag[meta$sample_id])

if (anyNA(meta$qc_flag)) {
  stop("Some metadata samples have no matching QC flag.")
}

check_samples <- meta$sample_id[meta$qc_flag == "CHECK"]
ok_samples <- meta$sample_id[meta$qc_flag == "ok"]

cat("CHECK samples:", length(check_samples), "\n")
cat("OK samples:", length(ok_samples), "\n")

# 3. Keep only complete patient pairs among OK samples
ok_meta <- meta[meta$qc_flag == "ok", , drop = FALSE]

pair_table <- table(ok_meta$patient, ok_meta$group)

required_groups <- c("Normal", "Tumor")
if (!all(required_groups %in% colnames(pair_table))) {
  stop("Expected Normal and Tumor groups were not found.")
}

complete_patients <- rownames(pair_table)[
  pair_table[, "Normal"] == 1 &
  pair_table[, "Tumor"] == 1
]

sens_meta <- ok_meta[
  ok_meta$patient %in% complete_patients,
  ,
  drop = FALSE
]

sens_meta <- sens_meta[
  match(
    unlist(lapply(complete_patients, function(p) {
      sens_meta$sample_id[sens_meta$patient == p]
    })),
    sens_meta$sample_id
  ),
  ,
  drop = FALSE
]

sens_samples <- sens_meta$sample_id

if (length(sens_samples) < 4 ||
    length(complete_patients) < 2) {
  stop("Too few complete patient pairs for sensitivity analysis.")
}

sens_counts <- counts[, sens_samples, drop = FALSE]

cat("Complete patients retained:", length(complete_patients), "\n")
cat("Samples retained:", length(sens_samples), "\n")
cat("Samples excluded:", ncol(counts) - length(sens_samples), "\n")

write.csv(
  sens_counts,
  file.path(out, "sensitivity_counts.csv"),
  quote = FALSE
)

write.csv(
  sens_meta[, setdiff(names(sens_meta), "qc_flag"), drop = FALSE],
  file.path(out, "sensitivity_metadata.csv"),
  row.names = FALSE,
  quote = FALSE
)

# 4. Load project pipeline
source("config.R", local = globalenv(), encoding = "UTF-8")
source("scripts/config_GSE103001.R",
       local = globalenv(), encoding = "UTF-8")
source("R/helpers.R", local = globalenv(), encoding = "UTF-8")
source("R/gsea.R", local = globalenv(), encoding = "UTF-8")
source("R/steps.R", local = globalenv(), encoding = "UTF-8")
source("R/pipeline.R", local = globalenv(), encoding = "UTF-8")

cfg_sens <- cfg_real
cfg_sens$counts_file <- file.path(out, "sensitivity_counts.csv")
cfg_sens$metadata_file <- file.path(out, "sensitivity_metadata.csv")
cfg_sens$out_dir <- out

cat("\nRunning sensitivity pipeline...\n")

ctx_sens <- run_pipeline(cfg_sens)

if (!is.null(ctx_sens$failed_step)) {
  stop(
    "Sensitivity pipeline failed at step ",
    ctx_sens$failed_step
  )
}

if (!is.null(ctx_sens$status) &&
    any(grepl("error|failed", unlist(ctx_sens$status),
              ignore.case = TRUE))) {
  stop("A pipeline stage reported an error.")
}

# 5. Read original and sensitivity results
de_original <- read.csv(
  file.path(base, "tables/de_results_all.csv"),
  check.names = FALSE
)

de_sens <- read.csv(
  file.path(out, "tables/de_results_all.csv"),
  check.names = FALSE
)

gsea_original <- read.csv(
  file.path(base, "tables/gsea_results.csv"),
  check.names = FALSE
)

gsea_sens <- read.csv(
  file.path(out, "tables/gsea_results.csv"),
  check.names = FALSE
)

# 6. Differential expression comparison
sig_original <- !is.na(de_original$padj) &
  de_original$padj < 0.05

sig_sens <- !is.na(de_sens$padj) &
  de_sens$padj < 0.05

strong_original <- sig_original &
  abs(de_original$log2FC) >= 1

strong_sens <- sig_sens &
  abs(de_sens$log2FC) >= 1

common_genes <- intersect(de_original$gene, de_sens$gene)

a <- de_original[match(common_genes, de_original$gene), ]
b <- de_sens[match(common_genes, de_sens$gene), ]

valid_fc <- is.finite(a$log2FC) & is.finite(b$log2FC)

fc_cor <- if (sum(valid_fc) >= 3) {
  cor(a$log2FC[valid_fc], b$log2FC[valid_fc],
      method = "spearman")
} else NA_real_

de_comparison <- data.frame(
  metric = c(
    "Genes tested",
    "FDR < 0.05",
    "FDR < 0.05 and |log2FC| >= 1",
    "Common genes",
    "Spearman correlation of log2FC"
  ),
  original = c(
    nrow(de_original),
    sum(sig_original),
    sum(strong_original),
    length(common_genes),
    NA
  ),
  sensitivity = c(
    nrow(de_sens),
    sum(sig_sens),
    sum(strong_sens),
    length(common_genes),
    fc_cor
  )
)

write.csv(
  de_comparison,
  file.path(out, "DE_sensitivity_comparison.csv"),
  row.names = FALSE
)

# 7. GSEA comparison
if (!all(c("ID", "p.adjust", "NES") %in% names(gsea_original)) ||
    !all(c("ID", "p.adjust", "NES") %in% names(gsea_sens))) {
  stop("Unexpected GSEA result columns.")
}

sig_gsea_original <- gsea_original$ID[
  !is.na(gsea_original$p.adjust) &
  gsea_original$p.adjust < 0.05
]

sig_gsea_sens <- gsea_sens$ID[
  !is.na(gsea_sens$p.adjust) &
  gsea_sens$p.adjust < 0.05
]

common_terms <- intersect(sig_gsea_original, sig_gsea_sens)
union_terms <- union(sig_gsea_original, sig_gsea_sens)

jaccard <- if (length(union_terms)) {
  length(common_terms) / length(union_terms)
} else NA_real_

gsea_comparison <- data.frame(
  metric = c(
    "GO terms returned",
    "GO terms with FDR < 0.05",
    "Significant terms shared",
    "Jaccard overlap of significant terms"
  ),
  original = c(
    nrow(gsea_original),
    length(sig_gsea_original),
    length(common_terms),
    NA
  ),
  sensitivity = c(
    nrow(gsea_sens),
    length(sig_gsea_sens),
    length(common_terms),
    jaccard
  )
)

write.csv(
  gsea_comparison,
  file.path(out, "GSEA_sensitivity_comparison.csv"),
  row.names = FALSE
)

# 8. Save shared and changed pathway tables
write.csv(
  data.frame(GO_ID = common_terms),
  file.path(out, "shared_significant_GO_terms.csv"),
  row.names = FALSE
)

# 9. Final summary
cat("\n========== SENSITIVITY ANALYSIS ==========\n")
cat("Original samples:", ncol(counts), "\n")
cat("CHECK samples:", length(check_samples), "\n")
cat("Complete OK patient pairs:", length(complete_patients), "\n")
cat("Sensitivity samples:", length(sens_samples), "\n\n")

print(de_comparison, row.names = FALSE)
cat("\n")
print(gsea_comparison, row.names = FALSE)

cat("\nOutput directory:", normalizePath(out), "\n")
cat("Sensitivity analysis completed.\n")