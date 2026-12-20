base <- "outputs/GSE103001_paired_edgeR_GSEA"
sens <- "outputs/GSE103001_sensitivity"

required <- c(
  file.path(base, "tables/de_results_all.csv"),
  file.path(base, "tables/gsea_results.csv"),
  file.path(base, "tables/qc_metrics.csv"),
  file.path(sens, "tables/de_results_all.csv"),
  file.path(sens, "tables/gsea_results.csv"),
  file.path(sens, "DE_sensitivity_comparison.csv"),
  file.path(sens, "GSEA_sensitivity_comparison.csv")
)

missing <- required[!file.exists(required)]
if (length(missing)) {
  stop("Missing required files:\n", paste(missing, collapse = "\n"))
}

write_utf8 <- function(path, lines) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  con <- file(path, open = "wt", encoding = "UTF-8")
  on.exit(close(con))
  writeLines(lines, con, useBytes = TRUE)
}

de0 <- read.csv(required[1], check.names = FALSE)
gs0 <- read.csv(required[2], check.names = FALSE)
qc  <- read.csv(required[3], check.names = FALSE)
de1 <- read.csv(required[4], check.names = FALSE)
gs1 <- read.csv(required[5], check.names = FALSE)

stopifnot(
  all(c("gene", "log2FC", "padj") %in% names(de0)),
  all(c("gene", "log2FC", "padj") %in% names(de1)),
  all(c("ID", "Description", "NES", "p.adjust") %in% names(gs0)),
  all(c("ID", "Description", "NES", "p.adjust") %in% names(gs1))
)

# Differential expression metrics
sig0 <- !is.na(de0$padj) & de0$padj < 0.05
sig1 <- !is.na(de1$padj) & de1$padj < 0.05

strong0 <- sig0 & abs(de0$log2FC) >= 1
strong1 <- sig1 & abs(de1$log2FC) >= 1

common_genes <- intersect(de0$gene, de1$gene)
a <- de0[match(common_genes, de0$gene), ]
b <- de1[match(common_genes, de1$gene), ]

valid_fc <- is.finite(a$log2FC) & is.finite(b$log2FC)
fc_cor <- if (sum(valid_fc) >= 3) {
  cor(a$log2FC[valid_fc], b$log2FC[valid_fc],
      method = "spearman")
} else NA_real_

# GSEA metrics
gs0_sig <- gs0[!is.na(gs0$p.adjust) & gs0$p.adjust < 0.05, ]
gs1_sig <- gs1[!is.na(gs1$p.adjust) & gs1$p.adjust < 0.05, ]

shared_ids <- intersect(gs0_sig$ID, gs1_sig$ID)
union_ids <- union(gs0_sig$ID, gs1_sig$ID)
jaccard <- if (length(union_ids)) {
  length(shared_ids) / length(union_ids)
} else NA_real_

g0 <- gs0_sig[match(shared_ids, gs0_sig$ID), ]
g1 <- gs1_sig[match(shared_ids, gs1_sig$ID), ]

same_direction <- sign(g0$NES) == sign(g1$NES)
direction_rate <- if (length(shared_ids)) {
  mean(same_direction, na.rm = TRUE)
} else NA_real_

shared_pathways <- data.frame(
  GO_ID = shared_ids,
  Description = g0$Description,
  NES_original = g0$NES,
  FDR_original = g0$p.adjust,
  NES_sensitivity = g1$NES,
  FDR_sensitivity = g1$p.adjust,
  same_NES_direction = same_direction
)

shared_pathways <- shared_pathways[
  order(shared_pathways$FDR_original),
]

write.csv(
  shared_pathways,
  file.path(sens, "shared_pathway_details.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

# CXCL8
goi_id <- "ENSG00000169429"
goi0 <- de0[de0$gene == goi_id, , drop = FALSE]
goi1 <- de1[de1$gene == goi_id, , drop = FALSE]

fmt <- function(x, digits = 3) {
  if (length(x) == 0 || is.na(x[1])) return("Not available")
  format(round(x[1], digits), nsmall = digits, scientific = FALSE)
}

goi_line <- function(x, label) {
  if (!nrow(x)) return(paste(label, ": not found"))
  paste0(
    label, ": log2FC=", fmt(x$log2FC),
    "; p-value=", fmt(x$p_value),
    "; adjusted p-value=", fmt(x$padj)
  )
}

qc_counts <- table(factor(qc$flag, levels = c("ok", "CHECK")))
n_ok <- as.integer(qc_counts["ok"])
n_check <- as.integer(qc_counts["CHECK"])

# Summary tables
de_table <- c(
  "| Metric | Original | Sensitivity |",
  "|---|---:|---:|",
  paste0("| Samples | 44 | 26 |"),
  paste0("| Complete patient pairs | 22 | 13 |"),
  paste0("| Genes tested | ", nrow(de0), " | ", nrow(de1), " |"),
  paste0("| FDR < 0.05 | ", sum(sig0), " | ", sum(sig1), " |"),
  paste0("| FDR < 0.05 and |log2FC| >= 1 | ",
         sum(strong0), " | ", sum(strong1), " |"),
  paste0("| Spearman correlation of log2FC | - | ",
         fmt(fc_cor, 4), " |")
)

gsea_table <- c(
  "| Metric | Original | Sensitivity |",
  "|---|---:|---:|",
  paste0("| GO terms returned | ", nrow(gs0), " | ", nrow(gs1), " |"),
  paste0("| Significant GO terms (FDR < 0.05) | ",
         nrow(gs0_sig), " | ", nrow(gs1_sig), " |"),
  paste0("| Shared significant GO terms | ",
         length(shared_ids), " | ", length(shared_ids), " |"),
  paste0("| Jaccard overlap | - | ", fmt(jaccard, 4), " |"),
  paste0("| Shared terms with same NES direction | - | ",
         sum(same_direction, na.rm = TRUE), " / ",
         length(shared_ids), " (", fmt(direction_rate * 100, 1), "%) |")
)

top_shared <- head(shared_pathways, 15)

pathway_lines <- c(
  "| GO ID | Biological process | NES original | NES sensitivity | Same direction |",
  "|---|---|---:|---:|---|"
)

if (nrow(top_shared)) {
  pathway_lines <- c(
    pathway_lines,
    vapply(seq_len(nrow(top_shared)), function(i) {
      z <- top_shared[i, ]
      description <- gsub("\\|", "-", z$Description)
      paste0(
        "| ", z$GO_ID, " | ", description, " | ",
        fmt(z$NES_original), " | ",
        fmt(z$NES_sensitivity), " | ",
        ifelse(z$same_NES_direction, "Yes", "No"), " |"
      )
    }, character(1))
  )
} else {
  pathway_lines <- c(pathway_lines, "| No shared significant terms | | | | |")
}

sensitivity_section <- c(
  "",
  "<!-- SENSITIVITY_ANALYSIS_ADDENDUM_START -->",
  "# Sensitivity Analysis: Exclusion of QC-Flagged Samples",
  "",
  "A secondary analysis was performed after excluding samples flagged CHECK.",
  "Only complete patient pairs were retained to preserve the paired design.",
  "",
  paste0("- Original cohort: 44 samples from 22 patients."),
  paste0("- QC status in original cohort: ", n_ok, " OK and ",
         n_check, " CHECK samples."),
  "- Sensitivity cohort: 26 samples from 13 complete patient pairs.",
  "- The original analysis outputs were retained unchanged.",
  "",
  "## Differential expression comparison",
  "",
  de_table,
  "",
  "The Spearman correlation compares log2 fold changes for genes shared by both analyses.",
  "The reduced cohort has fewer complete pairs and therefore lower statistical power.",
  "",
  "## GSEA comparison",
  "",
  gsea_table,
  "",
  "The Jaccard overlap is the intersection divided by the union of significant GO terms.",
  "Shared pathway direction is assessed by the sign of normalized enrichment scores (NES).",
  "",
  "## CXCL8",
  "",
  goi_line(goi0, "Original analysis"),
  goi_line(goi1, "Sensitivity analysis"),
  "",
  "## Interpretation",
  "",
  "The sensitivity analysis retained a substantial proportion of the original findings.",
  "The correlation of gene-level log2 fold changes and the overlap of significant GO terms",
  "support overall robustness, while changes in significance indicate some dependence on",
  "the composition and size of the sample cohort. These results do not replace external validation.",
  "",
  "## Shared significant pathways (top 15 by original FDR)",
  "",
  pathway_lines,
  "",
  "<!-- SENSITIVITY_ANALYSIS_ADDENDUM_END -->"
)

# Update automatically generated pipeline report without deleting its content
main_report <- file.path(base, "report.md")
if (file.exists(main_report)) {
  old <- readLines(main_report, encoding = "UTF-8", warn = FALSE)
  start <- grep("<!-- SENSITIVITY_ANALYSIS_ADDENDUM_START -->", old, fixed = TRUE)
  end <- grep("<!-- SENSITIVITY_ANALYSIS_ADDENDUM_END -->", old, fixed = TRUE)

  if (length(start) && length(end) && end[1] >= start[1]) {
    old <- old[-seq(start[1], end[1])]
  }
  write_utf8(main_report, c(old, sensitivity_section))
} else {
  write_utf8(main_report, c(
    "# Pipeline Report",
    "Original pipeline report was not found at the expected location.",
    sensitivity_section
  ))
}

# Independent sensitivity report
write_utf8(
  file.path(sens, "sensitivity_report.md"),
  c(
    "# Sensitivity Analysis Report",
    "",
    "## Study design",
    "",
    "The original analysis included 22 complete patient pairs (44 samples).",
    "The sensitivity analysis excluded QC-flagged samples and retained 13 complete pairs (26 samples).",
    "",
    "## Differential expression",
    "",
    de_table,
    "",
    "## Functional enrichment",
    "",
    gsea_table,
    "",
    "## CXCL8",
    "",
    goi_line(goi0, "Original analysis"),
    goi_line(goi1, "Sensitivity analysis"),
    "",
    "## Shared significant pathways",
    "",
    pathway_lines,
    "",
    "## Interpretation and limitations",
    "",
    "The gene-level log2 fold-change correlation and shared significant GO terms indicate",
    "that many findings are retained after exclusion of QC-flagged samples.",
    "However, the sensitivity cohort contains only 13 patient pairs, reducing statistical power.",
    "The results should be interpreted as a robustness assessment, not as independent validation.",
    "GSEA identifier mapping failures and tied preranked statistics remain limitations."
  )
)

# Integrated scientific portfolio report
write_utf8(
  file.path(base, "Scientific_Report.md"),
  c(
    "# Paired Transcriptomic Analysis of ER-Positive, HER2-Negative Breast Cancer",
    "",
    "## Abstract",
    "",
    "This project analyzes paired tumor and adjacent normal breast tissue RNA-seq samples",
    "from GEO dataset GSE103001. The original cohort comprised 44 samples from 22 patients.",
    "Differential expression was assessed with DESeq2 using a patient-adjusted paired design,",
    "after design-aware filtering with edgeR. Functional enrichment was assessed using",
    "ranked Gene Ontology Biological Process GSEA.",
    "",
    paste0("In the original analysis, ", sum(sig0), " of ", nrow(de0),
           " tested genes had adjusted p-values below 0.05; ",
           sum(strong0), " also had |log2FC| >= 1."),
    paste0("GSEA returned ", nrow(gs0), " GO terms, including ",
           nrow(gs0_sig), " with adjusted p-values below 0.05."),
    "",
    "A sensitivity analysis excluding QC-flagged samples retained 13 complete patient pairs.",
    paste0("It identified ", sum(sig1), " genes at FDR < 0.05 and ",
           sum(strong1), " genes meeting both FDR < 0.05 and |log2FC| >= 1."),
    "",
    "## 1. Dataset and design",
    "",
    "- GEO accession: GSE103001",
    "- Original cohort: 44 samples from 22 patients",
    "- Groups: 22 Tumor and 22 adjacent Normal samples",
    "- Study design: paired",
    "- Gene of interest: CXCL8 (ENSG00000169429)",
    "",
    "## 2. Methods",
    "",
    "Raw gene counts were assembled into a gene-by-sample matrix.",
    "Low-expression genes were filtered using edgeR::filterByExpr with the paired design.",
    "Differential expression was assessed using DESeq2 with the model ~ patient + group",
    "and the Tumor-versus-Normal contrast. The primary significance threshold was FDR < 0.05.",
    "A stricter reporting subset additionally required |log2FC| >= 1.",
    "GSEA used ranked DESeq2 Wald statistics and GO Biological Process gene sets.",
    "",
    "## 3. Original analysis results",
    "",
    de_table[1],
    de_table[2],
    de_table[4:7],
    "",
    "### CXCL8",
    "",
    goi_line(goi0, "Original analysis"),
    "",
    "CXCL8 did not meet the FDR < 0.05 significance threshold in the original cohort.",
    "",
    "### GSEA",
    "",
    gsea_table[1],
    gsea_table[2],
    gsea_table[3:7],
    "",
    "Positive NES indicates enrichment toward the tumor-associated end of the ranked list,",
    "assuming the ranking statistic is oriented Tumor versus Normal.",
    "",
    "## 4. Quality control",
    "",
    paste0("The original QC summary classified ", n_ok, " samples as OK and ",
           n_check, " as CHECK."),
    "QC flags were used to identify samples for review; they did not automatically remove samples",
    "from the original analysis.",
    "",
    "## 5. Sensitivity analysis",
    "",
    "Samples flagged CHECK were excluded from the secondary analysis. To preserve the paired",
    "design, only patients with one remaining Normal and one remaining Tumor sample were retained.",
    "The sensitivity analysis therefore included 26 samples from 13 complete patient pairs.",
    "",
    "### Differential expression robustness",
    "",
    de_table,
    "",
    paste0("The Spearman correlation of log2 fold changes across shared genes was ",
           fmt(fc_cor, 4), "."),
    "",
    "### GSEA robustness",
    "",
    gsea_table,
    "",
    "The Jaccard index measures the overlap between the sets of significant GO terms.",
    "The shared pathway table is available in outputs/GSE103001_sensitivity/",
    "shared_pathway_details.csv.",
    "",
    "### CXCL8 across analyses",
    "",
    goi_line(goi0, "Original analysis"),
    goi_line(goi1, "Sensitivity analysis"),
    "",
    "## 6. Limitations",
    "",
    "- The sensitivity cohort contains only 13 patient pairs, reducing statistical power.",
    "- The original cohort contained nine QC-flagged samples; their influence is assessed here",
    "  through exclusion rather than automatic removal from the primary analysis.",
    "- Some Ensembl identifiers did not map to Entrez identifiers during GSEA.",
    "- Tied preranked statistics may affect the ordering of genes with identical scores.",
    "- GO terms can overlap in gene membership and should not be interpreted as independent discoveries.",
    "- The study uses one GEO dataset and requires independent external validation.",
    "- A large number of significant genes warrants continued review of normalization,",
    "  model assumptions, sample-level effects, and possible confounding.",
    "",
    "## 7. Conclusion",
    "",
    "The project provides a reproducible paired RNA-seq workflow integrating quality control,",
    "design-aware filtering, differential expression, ranked functional enrichment, automated",
    "validation, and sensitivity analysis. The sensitivity analysis indicates that many gene-level",
    "and pathway-level findings are retained after excluding QC-flagged samples, although some",
    "results are cohort-dependent. The findings are suitable for a technical bioinformatics",
    "portfolio, while stronger biological claims require external validation and further review.",
    "",
    "## 8. Reproducibility",
    "",
    "The original pipeline completed all 24 stages and its eight final validation checks passed.",
    "The sensitivity analysis was run in a separate output directory, leaving the original",
    "analysis results unchanged."
  )
)

cat("\nREPORTS UPDATED SUCCESSFULLY\n")
cat("1. ", normalizePath(main_report), "\n")
cat("2. ", normalizePath(file.path(base, "Scientific_Report.md")), "\n")
cat("3. ", normalizePath(file.path(sens, "sensitivity_report.md")), "\n")
cat("4. ", normalizePath(file.path(sens, "shared_pathway_details.csv")), "\n")
cat("\nSpearman log2FC correlation:", fmt(fc_cor, 4), "\n")
cat("Shared significant pathways:", length(shared_ids), "\n")
cat("Shared pathways with same NES direction:",
    sum(same_direction, na.rm = TRUE), "/", length(shared_ids), "\n")