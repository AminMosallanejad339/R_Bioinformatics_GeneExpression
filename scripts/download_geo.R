# ======================================================================
#  Download a public RNA-seq dataset from GEO and prepare
#  data/counts.csv and data/metadata.csv for the pipeline.
#  Usage:  Rscript download_geo.R GSE123456
# ======================================================================
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("Usage: Rscript download_geo.R <GSE_ID>")
gse_id <- args[1]
if (!requireNamespace("GEOquery", quietly = TRUE)) stop("Install GEOquery first")
dir.create("data", showWarnings = FALSE)

message("Downloading ", gse_id, " ...")

# --- 1. Fetch series matrix (expression values + sample metadata) -----
gse <- GEOquery::getGEO(gse_id, GSEMatrix = TRUE, AnnotGPL = TRUE,
                        returnType = "ExpressionSet")
eset <- if (is.list(gse)) gse[[1]] else gse

expr  <- Biobase::exprs(eset)
pheno <- Biobase::pData(eset)

# --- 2. Decide grouping column -----------------------------------------
candidates <- c("source_name_ch1", "characteristics_ch1", "title")
group_col <- candidates[candidates %in% colnames(pheno)][1]
if (is.na(group_col)) group_col <- colnames(pheno)[1]
message("Using group column: ", group_col)

groups <- as.character(pheno[[group_col]])
metadata <- data.frame(sample = colnames(expr), group = groups,
                       stringsAsFactors = FALSE)

# --- 3. Save series-matrix values as fallback counts -------------------
counts <- data.frame(gene = rownames(expr), expr, check.names = FALSE)
write.csv(counts,   "data/counts.csv",   row.names = FALSE)
write.csv(metadata, "data/metadata.csv", row.names = FALSE)
message("Saved data/counts.csv and data/metadata.csv (series matrix values).")

# --- 4. Check whether values look like raw integer counts --------------
all_int <- all(is.finite(as.matrix(expr))) &&
           all(abs(as.matrix(expr) - round(as.matrix(expr))) < 1e-6)
if (all_int) {
  message("Series matrix contains integer-like values; DESeq2 can use it directly.")
} else {
  message("WARNING: series matrix is NOT raw integer counts (likely FPKM/TPM/log).")
  message("  Download supplementary RAW counts manually from GEO and replace data/counts.csv.")
  message("  For GSE301483 see: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE301483")
}

message("Done. Inspect data/metadata.csv and set cfg$control_level / cfg$case_level accordingly.")