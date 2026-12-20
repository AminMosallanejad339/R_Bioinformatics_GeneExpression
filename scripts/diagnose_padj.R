x <- read.csv(
  "outputs/GSE103001_paired_edgeR_GSEA/tables/de_results_all.csv",
  check.names = FALSE
)

cat("Rows:", nrow(x), "\n")
cat("NA p-values:", sum(is.na(x$p_value)), "\n")
cat("NA adjusted p-values:", sum(is.na(x$padj)), "\n")

ok <- is.finite(x$p_value) & is.finite(x$padj)
d <- x$padj[ok] - x$p_value[ok]

cat("Finite pairs:", sum(ok), "\n")
cat("padj < p:", sum(d < 0), "\n")
cat("padj < p beyond 1e-12:", sum(d < -1e-12), "\n")
cat("Minimum padj-p:", if (length(d)) min(d) else NA, "\n")

if (any(d < -1e-12)) {
  print(head(x[which(ok)[d < -1e-12],
    c("gene", "p_value", "padj")], 10))
}