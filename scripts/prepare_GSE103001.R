# Prepare the official GSE103001 raw-count dataset.
# Run from the repository root:
#   Rscript scripts/prepare_GSE103001.R

options(stringsAsFactors = FALSE)

base_dir <- file.path("data", "GSE103001")
raw_dir <- file.path(base_dir, "raw")
tar_file <- file.path(base_dir, "GSE103001_RAW.tar")

dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

raw_url <- paste0(
  "https://ftp.ncbi.nlm.nih.gov/geo/series/",
  "GSE103nnn/GSE103001/suppl/GSE103001_RAW.tar"
)

if (!file.exists(tar_file)) {
  message("Downloading official GSE103001 supplementary raw-count archive...")
  utils::download.file(
    raw_url,
    destfile = tar_file,
    mode = "wb",
    method = "libcurl",
    quiet = FALSE
  )
}

if (!file.exists(tar_file) || is.na(file.info(tar_file)$size) ||
    file.info(tar_file)$size < 1000) {
  stop("The GEO raw-count archive is missing or unexpectedly small: ", tar_file)
}

members <- utils::untar(tar_file, list = TRUE)
count_members <- members[grepl("\\.txt\\.gz$", members, ignore.case = TRUE)]
if (length(count_members) != 44L) {
  stop("Expected 44 .txt.gz files in GSE103001_RAW.tar; found ",
       length(count_members), ". Inspect the archive before proceeding.")
}

utils::untar(tar_file, exdir = raw_dir)

raw_files <- list.files(raw_dir, pattern = "\\.txt\\.gz$", full.names = TRUE)
if (length(raw_files) != 44L) {
  stop("Expected 44 extracted .txt.gz count files; found ", length(raw_files))
}

required <- c("GEOquery", "SummarizedExperiment", "Biobase")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  stop("Missing packages: ", paste(missing, collapse = ", "),
       ". Run Rscript scripts/install_packages.R first.")
}

message("Retrieving official GSE103001 sample annotations...")
source("scripts/extract_GSE103001_metadata.R", local = globalenv(), encoding = "UTF-8")

message("Building and validating the paired count matrix...")
source("scripts/build_GSE103001_matrix.R", local = globalenv(), encoding = "UTF-8")

message("GSE103001 data preparation completed.")
message("Raw counts: ", normalizePath(raw_dir))
message("Processed inputs: ", normalizePath(file.path(base_dir, "processed")))
