base <- "data/GSE103001"
raw_dir <- file.path(base, "raw")
meta_file <- file.path(base, "GSE103001_metadata_raw.csv")

stopifnot(dir.exists(raw_dir), file.exists(meta_file))

files <- list.files(raw_dir, pattern = "\\.txt\\.gz$", full.names = TRUE)
meta <- read.csv(meta_file, stringsAsFactors = FALSE, check.names = FALSE)

file_ids <- sub(".*(GSM[0-9]+).*", "\\1", basename(files))
meta_ids <- meta$geo_accession

cat("RAW FILES:", length(files), "\n")
cat("METADATA ROWS:", nrow(meta), "\n")
cat("UNIQUE FILE IDS:", length(unique(file_ids)), "\n")
cat("MISSING FILES:", length(setdiff(meta_ids, file_ids)), "\n")
cat("EXTRA FILES:", length(setdiff(file_ids, meta_ids)), "\n")

if (length(files) != 44 ||
    nrow(meta) != 44 ||
    anyDuplicated(file_ids) ||
    length(setdiff(meta_ids, file_ids)) > 0 ||
    length(setdiff(file_ids, meta_ids)) > 0) {
  stop("Sample-to-file matching FAILED.")
}

read_count_file <- function(path) {
  read.delim(
    gzfile(path),
    header = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = "",
    check.names = FALSE
  )
}

idx <- order(file_ids)[1:2]
a <- read_count_file(files[idx[1]])
b <- read_count_file(files[idx[2]])

cat("\n===== FILE 1 =====\n")
cat("NAME:", basename(files[idx[1]]), "\n")
cat("DIMENSIONS:", nrow(a), "rows x", ncol(a), "columns\n")
print(head(a, 8))
cat("\nLAST ROWS:\n")
print(tail(a, 8))
cat("\nCOLUMN TYPES:\n")
print(sapply(a, class))

cat("\n===== FILE 2 =====\n")
cat("NAME:", basename(files[idx[2]]), "\n")
cat("DIMENSIONS:", nrow(b), "rows x", ncol(b), "columns\n")
print(head(b, 5))

if (ncol(a) < 2 || ncol(b) < 2) {
  stop("Count files have fewer than two columns.")
}

cat("\n===== GENE ID COMPARISON =====\n")
cat("IDENTICAL GENE ORDER:", identical(a[[1]], b[[1]]), "\n")
cat("SAME GENE SET:", setequal(a[[1]], b[[1]]), "\n")
cat("DUPLICATE GENE IDS FILE 1:", anyDuplicated(a[[1]]), "\n")
cat("NON-NUMERIC COUNTS FILE 1:",
    sum(is.na(suppressWarnings(as.numeric(a[[2]])))), "\n")
cat("NEGATIVE COUNTS FILE 1:",
    sum(suppressWarnings(as.numeric(a[[2]])) < 0, na.rm = TRUE), "\n")
cat("HTSeq SUMMARY ROWS:\n")
print(tail(a[grepl("^__", a[[1]]), , drop = FALSE], 10))

cat("\nRAW FILE STRUCTURE CHECK COMPLETED.\n")