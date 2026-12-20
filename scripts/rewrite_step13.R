path <- "R/steps.R"
src <- readLines(path, encoding = "UTF-8", warn = FALSE)

start <- grep("^step13\\s*<-\\s*function", src)
end <- grep("^step14\\s*<-\\s*function", src)

if (length(start) != 1 || length(end) != 1 || end <= start) {
  stop("Could not uniquely locate step13 boundaries.")
}

new_function <- c(
'step13 <- function(ctx) {',
'  cfg <- ctx$cfg',
'  g <- as.character(cfg$gene_of_interest)',
'',
'  required <- c("gene", "p_value", "log2FC")',
'  missing_cols <- setdiff(required, names(ctx$res))',
'  if (length(missing_cols)) {',
'    stop("step13: missing result columns: ", paste(missing_cols, collapse = ", "))',
'  }',
'  if (length(g) != 1L || is.na(g) || !nzchar(trimws(g))) {',
'    stop("step13: gene_of_interest must be one non-empty identifier.")',
'  }',
'',
'  hits <- which(!is.na(ctx$res$gene) & as.character(ctx$res$gene) == g)',
'  ctx$goi_ok <- FALSE',
'  ctx$goi_p <- NA_real_',
'  ctx$goi_padj <- NA_real_',
'  ctx$goi_fc <- NA_real_',
'',
'  if (!length(hits)) {',
'    add_section(ctx, 13, "Gene-of-interest test",',
'      paste0("Gene ", g, " was not found in the differential-expression results."))',
'    return(invisible(ctx))',
'  }',
'  if (length(hits) > 1L) {',
'    stop("step13: duplicated gene identifier in results: ", g)',
'  }',
'',
'  r <- ctx$res[hits, , drop = FALSE]',
'  ctx$goi_p <- as.numeric(r$p_value[[1]])',
'  ctx$goi_padj <- if ("padj" %in% names(r)) as.numeric(r$padj[[1]]) else NA_real_',
'  ctx$goi_fc <- as.numeric(r$log2FC[[1]])',
'  ctx$goi_ok <- TRUE',
'',
'  fmt_value <- function(x) {',
'    if (length(x) != 1L || is.na(x) || !is.finite(x)) "NA" else format(round(x, 4), nsmall = 4)',
'  }',
'',
'  add_section(ctx, 13, "Gene-of-interest test",',
'    paste0("Gene ", g, ": log2FC = ", fmt_value(ctx$goi_fc),',
'           ", p = ", fmt_p(ctx$goi_p),',
'           ", FDR = ", fmt_p(ctx$goi_padj), "."),',
'    tables = list(list(caption = "Result for the gene of interest", df = r)))',
'  invisible(ctx)',
'}',
''
)

updated <- c(src[seq_len(start - 1)], new_function, src[end:length(src)])
writeLines(updated, path, useBytes = TRUE)

parse(path)
cat("PASS: step13 syntax check\n")

env <- new.env(parent = globalenv())
sys.source(path, envir = env)

env$add_section <- function(...) invisible(NULL)
env$fmt_p <- function(x) if (is.na(x)) "NA" else format(x)

make_ctx <- function(gene, p = 0.01, fc = 1.5, padj = 0.03) {
  ctx <- new.env()
  ctx$cfg <- list(gene_of_interest = gene)
  ctx$res <- data.frame(
    gene = c("ENSG00000169429", "ENSG00000000003"),
    p_value = c(p, 0.2),
    log2FC = c(fc, -0.5),
    padj = c(padj, 0.4)
  )
  ctx
}

valid <- make_ctx("ENSG00000169429")
env$step13(valid)
stopifnot(valid$goi_ok, valid$goi_p == 0.01, valid$goi_fc == 1.5)

absent <- make_ctx("ENSG_NOT_FOUND")
env$step13(absent)
stopifnot(!absent$goi_ok, is.na(absent$goi_p), is.na(absent$goi_fc))

na_result <- make_ctx("ENSG00000169429", p = NA, fc = NA, padj = NA)
env$step13(na_result)
stopifnot(na_result$goi_ok, is.na(na_result$goi_p), is.na(na_result$goi_fc))

duplicated <- make_ctx("ENSG00000169429")
duplicated$res <- rbind(duplicated$res, duplicated$res[1, ])
dup_error <- tryCatch({
  env$step13(duplicated)
  FALSE
}, error = function(e) grepl("duplicated gene identifier", conditionMessage(e)))
stopifnot(dup_error)

cat("PASS: valid gene test\n")
cat("PASS: absent gene test\n")
cat("PASS: NA statistics test\n")
cat("PASS: duplicated gene rejection test\n")
