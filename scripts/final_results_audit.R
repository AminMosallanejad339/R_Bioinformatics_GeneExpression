base <- "outputs/GSE103001_paired_edgeR_GSEA"

de <- read.csv(file.path(base, "tables/de_results_all.csv"))
gsea <- read.csv(file.path(base, "tables/gsea_results.csv"))
qc <- read.csv(file.path(base, "tables/qc_metrics.csv"))

cat("\n--- DE RESULT COLUMNS ---\n")
print(names(de))

cat("\n--- DIFFERENTIAL EXPRESSION SUMMARY ---\n")
cat("Total genes:", nrow(de), "\n")
cat("FDR < 0.05:", sum(!is.na(de$padj) & de$padj < 0.05), "\n")
cat("FDR < 0.05 and |log2FC| >= 1:",
    sum(!is.na(de$padj) & de$padj < 0.05 &
        abs(de$log2FC) >= 1), "\n")

cat("\n--- CXCL8 / GOI ---\n")
print(de[de$gene == "ENSG00000169429",
         intersect(c("gene", "baseMean", "log2FC",
                     "p_value", "padj"), names(de))])

cat("\n--- GSEA RESULT COLUMNS ---\n")
print(names(gsea))
cat("GO terms:", nrow(gsea), "\n")

if ("p.adjust" %in% names(gsea)) {
  cat("GO terms with FDR < 0.05:",
      sum(!is.na(gsea$p.adjust) & gsea$p.adjust < 0.05), "\n")
  print(head(gsea[order(gsea$p.adjust),
    intersect(c("ID", "Description", "NES", "pvalue",
                "p.adjust", "qvalue"), names(gsea))], 10))
}

cat("\n--- QC FLAGS ---\n")
print(table(qc$flag, useNA = "ifany"))

cat("\n--- QC METRICS ---\n")
print(summary(qc[, intersect(
  c("library_size", "detected_genes", "zero_fraction",
    "top_gene_pct", "lib_ratio"), names(qc)
)]))