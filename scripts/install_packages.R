# Install the packages required by the dataset-specific analysis and Shiny app.
cran <- c("ggplot2", "dplyr", "tidyr", "shiny", "htmltools",
          "scales", "ggrepel", "BiocManager")
bioc <- c("DESeq2", "edgeR", "GEOquery", "SummarizedExperiment",
          "Biobase", "clusterProfiler", "org.Hs.eg.db")

missing_cran <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran)) {
  install.packages(missing_cran, repos = "https://cloud.r-project.org")
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

missing_bioc <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_bioc)) {
  BiocManager::install(missing_bioc, ask = FALSE, update = FALSE)
}

all_required <- unique(c(cran, bioc))
missing_final <- all_required[
  !vapply(all_required, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_final)) {
  stop("Package installation incomplete: ",
       paste(missing_final, collapse = ", "))
}

cat("All required CRAN and Bioconductor packages are available.\n")
