options(stringsAsFactors = FALSE)

base_dir <- "data/GSE103001"
raw_dir <- file.path(base_dir, "raw")
meta_file <- file.path(base_dir, "GSE103001_metadata_raw.csv")
out_dir <- file.path(base_dir, "processed")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

stopifnot(dir.exists(raw_dir), file.exists(meta_file))

meta <- read.csv(meta_file, check.names = FALSE)

required <- c("geo_accession", "title")
if (!all(required %in% names(meta))) {
  stop("Metadata is missing required columns: ", 
       paste(setdiff(required, names(meta)), collapse = ", "))
}

meta$geo_accession <- trimws(as.character(meta$geo_accession))
meta$title <- trimws(as.character(meta$title))

if (nrow(meta) != 44L || anyDuplicated(meta$geo_accession)) {
  stop("Metadata must contain exactly 44 unique GSM accessions.")
}

parsed <- regexec("^(Pat_[^_]+)_(normal|tumor)$", meta$title, ignore.case = TRUE)
parts <- regmatches(meta$title, parsed)

if (any(lengths(parts) != 3L)) {
  stop("Could not parse patient/group from every metadata title.")
}

meta$patient <- vapply(parts, `[`, character(1), 2)
meta$group <- factor(
  tools::toTitleCase(tolower(vapply(parts, `[`, character(1), 3))),
  levels = c("Normal", "Tumor")
)

pair_table <- table(meta$patient, meta$group)

if (nrow(pair_table) != 22L ||
    ncol(pair_table) != 2L ||
    any(pair_table != 1L)) {
  print(pair_table)
  stop("Expected exactly 22 patients, each with one Normal and one Tumor sample.")
}

files <- list.files(raw_dir, pattern = "\\.txt\\.gz$", full.names = TRUE)

if (length(files) != 44L) {
  stop("Expected 44 raw count files; found ", length(files))
}

file_ids <- sub("_.*$", "", basename(files))

if (anyDuplicated(file_ids)) {
  stop("Duplicate GSM IDs found in raw filenames.")
}

idx <- match(meta$geo_accession, file_ids)

if (anyNA(idx) || length(setdiff(file_ids, meta$geo_accession)) > 0L) {
  stop("Raw files and metadata GSM accessions do not match exactly.")
}

files <- files[idx]

read_count_file <- function(path) {
  x <- read.delim(
    gzfile(path),
    header = FALSE,
    sep = "\t",
    quote = "",
    stringsAsFactors = FALSE,
    colClasses = c("character", "character")
  )

  if (ncol(x) != 2L) stop("Unexpected column count: ", basename(path))

  colnames(x) <- c("gene_id", "count")
  x <- x[!startsWith(x$gene_id, "__"), , drop = FALSE]

  if (anyNA(x$gene_id) || any(!nzchar(x$gene_id)) ||
      anyDuplicated(x$gene_id)) {
    stop("Invalid or duplicated gene IDs: ", basename(path))
  }

  count <- suppressWarnings(as.numeric(x$count))

  if (anyNA(count) || any(!is.finite(count)) ||
      any(count < 0) || any(count != floor(count))) {
    stop("Counts must be finite non-negative integers: ", basename(path))
  }

  x$count <- count
  x
}

message("Reading and validating all 44 count files...")

first <- read_count_file(files[1])
gene_ids <- first$gene_id

counts <- matrix(
  NA_real_,
  nrow = length(gene_ids),
  ncol = length(files),
  dimnames = list(gene_ids, meta$geo_accession)
)

counts[, 1] <- first$count

for (i in 2:length(files)) {
  x <- read_count_file(files[i])

  if (!identical(x$gene_id, gene_ids)) {
    stop("Gene IDs/order differ in file: ", basename(files[i]))
  }

  counts[, i] <- x$count
}

if (anyNA(counts) || any(!is.finite(counts)) ||
    any(counts < 0) || any(counts != floor(counts))) {
  stop("Final count matrix failed numeric/integer validation.")
}

meta_out <- data.frame(
  sample_id = meta$geo_accession,
  patient = meta$patient,
  group = meta$group,
  title = meta$title,
  geo_accession = meta$geo_accession
)

rownames(meta_out) <- meta_out$sample_id

if (!identical(colnames(counts), meta_out$sample_id)) {
  stop("Count matrix columns do not match metadata sample order.")
}

write.csv(
  data.frame(gene_id = rownames(counts), counts, check.names = FALSE),
  file.path(out_dir, "counts.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

write.csv(
  meta_out,
  file.path(out_dir, "metadata.csv"),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

saveRDS(counts, file.path(out_dir, "counts_matrix.rds"))
saveRDS(meta_out, file.path(out_dir, "metadata.rds"))

cat("\n===== DATASET VALIDATION PASSED =====\n")
cat("Samples:", ncol(counts), "\n")
cat("Genes:", nrow(counts), "\n")
cat("Patients:", nrow(pair_table), "\n")
cat("Normal:", sum(meta_out$group == "Normal"), "\n")
cat("Tumor:", sum(meta_out$group == "Tumor"), "\n")
cat("Paired patients:", sum(rowSums(pair_table == 1L) == 2L), "\n")
cat("Output:", normalizePath(out_dir), "\n")