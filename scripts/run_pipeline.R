#!/usr/bin/env Rscript
# Run:  Rscript run_pipeline.R
args <- commandArgs(trailingOnly = FALSE)
f <- sub("--file=", "", args[grep("--file=", args)])
if (length(f)) setwd(dirname(normalizePath(f)))
if (!l10n_info()[["UTF-8"]]) suppressWarnings(try(Sys.setlocale("LC_CTYPE", "C.UTF-8"), silent = TRUE))
source_utf8 <- function(f) eval(parse(text = readLines(f, encoding = "UTF-8", warn = FALSE), keep.source = FALSE), envir = globalenv())
source_utf8("config.R")
source_utf8("R/pipeline.R")
ctx <- run_pipeline(cfg, progress = function(i, t) cat(sprintf("[%02d/24] %s\n", i, t)))
cat("\nPipeline status:", sum(unlist(ctx$status) == "OK"), "of 24 stages completed successfully\n")
cat("Full report:", file.path(cfg$out_dir, "report.md"), "\n")
if (!is.null(ctx$failed_step)) quit(status = 1)