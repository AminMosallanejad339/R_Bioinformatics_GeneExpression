options(timeout = 300)

suppressPackageStartupMessages({
  library(GEOquery)
  library(SummarizedExperiment)
})

cat("Downloading GEO metadata...\n")

gse <- getGEO(
  "GSE184717",
  GSEMatrix = TRUE,
  getGPL = FALSE
)

if (is.list(gse) && !inherits(gse, "SummarizedExperiment")) {
  if (length(gse) < 1) stop("GEO returned an empty list.")
  eset <- gse[[1]]
} else {
  eset <- gse
}

if (!inherits(eset, "SummarizedExperiment")) {
  stop("Unexpected GEO object type: ", class(eset)[1])
}

meta <- as.data.frame(
  SummarizedExperiment::colData(eset)
)

if (nrow(meta) < 1) stop("No sample metadata found.")

if (!"geo_accession" %in% colnames(meta)) {
  meta$geo_accession <- colnames(eset)
}

cat("\n===== SAMPLE COUNT =====\n")
print(nrow(meta))

cat("\n===== METADATA COLUMNS =====\n")
print(colnames(meta))

cat("\n===== SAMPLE DETAILS =====\n")

wanted <- intersect(
  c(
    "geo_accession",
    "title",
    "source_name_ch1",
    grep("^characteristics_ch1", colnames(meta), value = TRUE)
  ),
  colnames(meta)
)

if (length(wanted) == 0) {
  stop("No expected sample annotation columns found.")
}

print(meta[, wanted, drop = FALSE], row.names = FALSE)

out <- file.path("data", "GSE184717_metadata_raw.csv")

write.csv(meta, out, row.names = FALSE, na = "")

if (!file.exists(out) || file.info(out)$size == 0) {
  stop("Metadata output file was not created correctly.")
}

cat("\nMETADATA EXTRACTION SUCCESSFUL\n")
cat("Samples:", nrow(meta), "\n")
cat("Saved:", normalizePath(out), "\n")