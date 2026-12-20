suppressPackageStartupMessages({
  library(GEOquery)
  library(SummarizedExperiment)
})

dir.create("data/GSE103001", recursive = TRUE, showWarnings = FALSE)

cat("Downloading GSE103001 metadata...\n")

gse <- getGEO(
  "GSE103001",
  GSEMatrix = TRUE,
  getGPL = FALSE
)

if (inherits(gse, "list") &&
    !inherits(gse, "SummarizedExperiment")) {
  eset <- gse[[1]]
} else {
  eset <- gse
}

if (inherits(eset, "SummarizedExperiment")) {
  meta <- as.data.frame(
    SummarizedExperiment::colData(eset)
  )
} else if (inherits(eset, "ExpressionSet")) {
  meta <- Biobase::pData(eset)
} else {
  stop("Unexpected GEO object: ", class(eset)[1])
}

if (nrow(meta) != 44) {
  stop("Expected 44 metadata records; found ", nrow(meta))
}

cols <- grep(
  "geo_accession|title|source_name|characteristics",
  names(meta),
  ignore.case = TRUE
)

if (length(cols) == 0) stop("Sample annotation columns missing.")

cat("\n===== OFFICIAL SAMPLE ANNOTATIONS =====\n")
print(meta[, cols, drop = FALSE], row.names = FALSE)

out <- "data/GSE103001/GSE103001_metadata_raw.csv"

write.csv(meta, out, row.names = FALSE, na = "")

cat("\nMETADATA SAVED:", out, "\n")
cat("SAMPLE COUNT:", nrow(meta), "\n")