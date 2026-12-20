# ======================================================================
#  Install all required packages (idempotent).
# ======================================================================
pkgs <- c("ggplot2", "dplyr", "tidyr", "shiny", "htmltools", "scales", "tools")
# Bioconductor packages
bioc <- c("DESeq2", "GEOquery")

missing <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(missing)) {
  cat("Installing CRAN packages:", paste(missing, collapse = ", "), "\n")
  install.packages(missing, repos = "https://cloud.r-project.org")
}

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
missing_bioc <- bioc[!bioc %in% rownames(installed.packages())]
if (length(missing_bioc)) {
  cat("Installing Bioconductor packages:", paste(missing_bioc, collapse = ", "), "\n")
  BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)
}

cat("All packages are installed.\n")