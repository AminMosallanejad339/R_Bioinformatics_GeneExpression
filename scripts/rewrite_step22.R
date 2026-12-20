path <- "R/steps.R"
src <- readLines(path, encoding = "UTF-8")

start <- grep("^step22\\s*<-\\s*function", src)
end <- grep("^step23\\s*<-\\s*function", src)

if (length(start) != 1 || length(end) != 1 || end <= start) {
  stop("Could not locate step22 boundaries.")
}

new_fun <- c(
'step22 <- function(ctx) {',
'  td <- ctx$tabdir',
'  if (is.null(td) || length(td) != 1 || !nzchar(td)) stop("A valid table output directory is required.")',
'  if (!dir.exists(td)) stop("Table output directory does not exist.")',
'  if (file.access(td, 2) != 0) stop("Table output directory is not writable.")',
'',
'  required <- c("qc", "res", "logcpm", "z", "long")',
'  missing <- required[!vapply(required, function(x) !is.null(ctx[[x]]), logical(1))]',
'  if (length(missing)) stop(paste("Missing export data:", paste(missing, collapse = ", ")))',
'',
'  check_df <- function(x, nm) {',
'    if (!is.data.frame(x) || nrow(x) == 0 || ncol(x) == 0) stop(paste("Invalid or empty table:", nm))',
'    if (anyDuplicated(names(x)) || any(!nzchar(names(x)))) stop(paste("Invalid column names:", nm))',
'    x',
'  }',
'',
'  wide <- function(m, nm) {',
'    if (!is.matrix(m) && !is.data.frame(m)) stop(paste("Expected matrix or data frame:", nm))',
'    m <- as.matrix(m)',
'    if (nrow(m) == 0 || ncol(m) == 0) stop(paste("Empty matrix:", nm))',
'    if (is.null(rownames(m)) || anyNA(rownames(m)) || any(!nzchar(rownames(m))) || anyDuplicated(rownames(m))) stop(paste("Invalid row names:", nm))',
'    if (is.null(colnames(m)) || anyNA(colnames(m)) || any(!nzchar(colnames(m))) || anyDuplicated(colnames(m))) stop(paste("Invalid column names:", nm))',
'    data.frame(gene = rownames(m), m, check.names = FALSE)',
'  }',
'',
'  qc <- check_df(ctx$qc, "qc")',
'  res <- check_df(ctx$res, "res")',
'  long <- check_df(ctx$long, "long")',
'  if (!"gene" %in% names(res) || !"status" %in% names(res)) stop("DE results must contain gene and status columns.")',
'  if (anyNA(res$gene) || any(!nzchar(as.character(res$gene)))) stop("DE result gene identifiers are missing.")',
'  if (anyNA(res$status)) stop("DE result status values are missing.")',
'',
'  tables <- list(',
'    qc_metrics.csv = qc,',
'    logcpm_filtered.csv = wide(ctx$logcpm, "logcpm"),',
'    de_results_all.csv = res,',
'    de_significant.csv = res[res$status != "NS", , drop = FALSE],',
'    heatmap_zscore.csv = wide(ctx$z, "z"),',
'    long_format.csv = long',
'  )',
'',
'  out <- data.frame(file = character(), rows = integer(), cols = integer(),',
'                    stringsAsFactors = FALSE)',
'  for (nm in names(tables)) {',
'    df <- tables[[nm]]',
'    if (!is.data.frame(df) || ncol(df) == 0) stop(paste("Invalid export table:", nm))',
'    target <- file.path(td, nm)',
'    tryCatch(utils::write.csv(df, target, row.names = FALSE, na = ""),',
'      error = function(e) stop(paste("CSV export failed for", nm, ":", conditionMessage(e))))',
'    if (!file.exists(target) || is.na(file.info(target)$size) || file.info(target)$size <= 0) stop(paste("CSV file missing or empty:", nm))',
'    verified <- tryCatch(utils::read.csv(target, check.names = FALSE), error = function(e) NULL)',
'    if (is.null(verified) || nrow(verified) != nrow(df) || ncol(verified) != ncol(df)) stop(paste("CSV verification failed:", nm))',
'    out[nrow(out) + 1, ] <- list(nm, nrow(df), ncol(df))',
'  }',
'',
'  ctx$files_written <- out',
'  add_section(ctx, 22, "Analysis table export",',
'    "All key tables were exported and verified as CSV files.",',
'    tables = list(list(caption = "Table files", df = out)))',
'}'
)

out <- c(src[seq_len(start - 1)], new_fun, src[end:length(src)])
writeLines(out, path, useBytes = TRUE)

parse(path)
cat("PASS: step22 syntax check\n")

env <- new.env(parent = globalenv())
env$add_section <- function(ctx, n, title, text = character(),
                            tables = list(), figs = character()) {
  ctx$sections[[length(ctx$sections) + 1]] <- list(
    n = n, title = title, text = text, tables = tables, figs = figs
  )
  invisible(NULL)
}
sys.source(path, envir = env)

make_ctx <- function() {
  d <- tempfile("step22_")
  dir.create(d)
  ctx <- new.env(parent = emptyenv())
  ctx$tabdir <- d
  ctx$qc <- data.frame(sample = c("s1", "s2"), library_size = c(100, 120))
  ctx$res <- data.frame(gene = c("g1", "g2"), log2FC = c(1, -1),
                        p_value = c(.01, .02), padj = c(.02, .03),
                        status = c("Up", "Down"))
  ctx$logcpm <- matrix(c(1, 2, 3, 4), 2,
                       dimnames = list(c("g1", "g2"), c("s1", "s2")))
  ctx$z <- matrix(c(-1, 1, -.5, .5), 2,
                  dimnames = list(c("g1", "g2"), c("s1", "s2")))
  ctx$long <- data.frame(gene = c("g1", "g2"), sample = c("s1", "s2"),
                         group = c("Control", "Case"), logcpm = c(1, 2))
  ctx$sections <- list()
  ctx
}

ctx <- make_ctx()
env$step22(ctx)
expected <- c("qc_metrics.csv", "logcpm_filtered.csv", "de_results_all.csv",
              "de_significant.csv", "heatmap_zscore.csv", "long_format.csv")
stopifnot(
  all(file.exists(file.path(ctx$tabdir, expected))),
  nrow(ctx$files_written) == 6,
  length(ctx$sections) == 1
)
cat("PASS: six CSV exports and verification\n")

bad <- make_ctx()
bad$res$status <- NULL
err <- try(env$step22(bad), silent = TRUE)
stopifnot(inherits(err, "try-error"))
cat("PASS: missing DE status rejection\n")

bad <- make_ctx()
bad$z <- matrix(numeric(0), 0, 0)
err <- try(env$step22(bad), silent = TRUE)
stopifnot(inherits(err, "try-error"))
cat("PASS: empty heatmap matrix rejection\n")

bad <- make_ctx()
bad$long <- data.frame()
err <- try(env$step22(bad), silent = TRUE)
stopifnot(inherits(err, "try-error"))
cat("PASS: empty long table rejection\n")

bad <- make_ctx()
bad$tabdir <- file.path(bad$tabdir, "missing")
err <- try(env$step22(bad), silent = TRUE)
stopifnot(inherits(err, "try-error"))
cat("PASS: missing output directory rejection\n")

bad <- make_ctx()
bad$res$gene[1] <- NA
err <- try(env$step22(bad), silent = TRUE)
stopifnot(inherits(err, "try-error"))
cat("PASS: missing gene identifier rejection\n")

cat("ALL STEP22 TESTS PASSED\n")