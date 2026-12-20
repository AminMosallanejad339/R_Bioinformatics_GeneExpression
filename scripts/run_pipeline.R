#!/usr/bin/env Rscript
# Legacy demo pipeline runner.
# Run from the repository root with: Rscript scripts/run_pipeline.R

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)

if (!length(file_arg)) {
  stop("Could not determine the script path from commandArgs().")
}

script_path <- normalizePath(
  sub("^--file=", "", file_arg[1]),
  winslash = "/",
  mustWork = TRUE
)
project_root <- normalizePath(
  file.path(dirname(script_path), ".."),
  winslash = "/",
  mustWork = TRUE
)
setwd(project_root)

if (!isTRUE(l10n_info()[["UTF-8"]])) {
  suppressWarnings(try(Sys.setlocale("LC_CTYPE", "C.UTF-8"), silent = TRUE))
}

source_utf8 <- function(path) {
  eval(
    parse(
      text = readLines(path, encoding = "UTF-8", warn = FALSE),
      keep.source = FALSE
    ),
    envir = globalenv()
  )
}

source_utf8("config.R")
source_utf8("R/pipeline.R")

ctx <- run_pipeline(
  cfg,
  progress = function(i, title) {
    cat(sprintf("[%02d/24] %s\n", i, title))
  }
)

cat(
  "\nPipeline status:",
  sum(unlist(ctx$status) == "OK"),
  "of 24 stages completed successfully\n"
)
cat("Full report:", file.path(cfg$out_dir, "report.md"), "\n")

if (!is.null(ctx$failed_step)) {
  quit(status = 1)
}
