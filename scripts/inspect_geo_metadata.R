m <- read.csv(
  "data/GSE184717_metadata_raw.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

cat("\n===== METADATA COLUMNS =====\n")
print(colnames(m))

cat("\n===== SAMPLE ANNOTATIONS =====\n")

cols <- grep(
  "geo_accession|title|source_name|characteristics",
  colnames(m),
  ignore.case = TRUE
)

if (length(cols) == 0) {
  stop("No annotation columns found.")
}

print(m[, cols, drop = FALSE], row.names = FALSE)

cat("\n===== INSPECTION COMPLETED =====\n")