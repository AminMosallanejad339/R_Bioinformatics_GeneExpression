path <- "R/steps.R"
lines <- readLines(path, warn = FALSE, encoding = "UTF-8")

start <- grep("^step19\\s*<-\\s*function", lines)
end <- grep("^step20\\s*<-\\s*function", lines)

if (length(start) != 1L || length(end) != 1L || end <= start)
  stop("Could not locate step19 boundaries.")

replacement <- c(
'step19 <- function(ctx) {',
'  if (is.null(ctx$z) || is.null(ctx$heat_log))',
'    stop("Z-score or heatmap expression matrix is missing.")',
'  z <- ctx$z',
'  sub <- ctx$heat_log',
'  if (!is.matrix(z) || !is.matrix(sub) || !is.numeric(z) || !is.numeric(sub))',
'    stop("Z-score and heatmap expression data must be numeric matrices.")',
'  if (nrow(z) < 1L || ncol(z) < 1L || !identical(dim(z), dim(sub)))',
'    stop("Z-score and heatmap expression matrices must have matching non-empty dimensions.")',
'  if (is.null(rownames(z)) || is.null(colnames(z)) ||',
'      is.null(rownames(sub)) || is.null(colnames(sub)))',
'    stop("Both matrices must have row and column names.")',
'  if (anyDuplicated(rownames(z)) || anyDuplicated(colnames(z)) ||',
'      anyDuplicated(rownames(sub)) || anyDuplicated(colnames(sub)))',
'    stop("Matrix row and column names must be unique.")',
'  if (!identical(rownames(z), rownames(sub)) ||',
'      !identical(colnames(z), colnames(sub)))',
'    stop("Z-score and expression matrix names or order do not match.")',
'  if (any(!is.finite(z)) || any(!is.finite(sub)))',
'    stop("Matrices contain non-finite values.")',
'  if (is.null(ctx$meta) || is.null(ctx$meta$sample) || is.null(ctx$group))',
'    stop("Sample metadata or group information is missing.")',
'  if (length(ctx$group) != nrow(ctx$meta) || anyNA(ctx$meta$sample) ||',
'      anyDuplicated(as.character(ctx$meta$sample)) || anyNA(ctx$group))',
'    stop("Sample metadata or group information is invalid.")',
'  idx <- match(colnames(z), as.character(ctx$meta$sample))',
'  if (anyNA(idx)) stop("Some matrix samples are missing from metadata.")',
'  group_values <- as.character(ctx$group[idx])',
'  if (anyNA(group_values) || any(!nzchar(group_values)))',
'    stop("A sample has missing or empty group information.")',
'  long <- data.frame(',
'    gene = rep(rownames(z), times = ncol(z)),',
'    sample = rep(colnames(z), each = nrow(z)),',
'    logcpm = as.vector(sub),',
'    z_score = as.vector(z),',
'    group = rep(group_values, each = nrow(z)),',
'    stringsAsFactors = FALSE',
'  )',
'  if (nrow(long) != nrow(z) * ncol(z) || anyNA(long))',
'    stop("Long-format table validation failed.")',
'  ctx$long <- long',
'  add_section(ctx, 19, "Data reshaping to long format",',
'    paste0("Long table: **", nrow(long), "** rows = ",',
'           nrow(z), " genes x ", ncol(z), " samples."),',
'    tables = list(list(caption = "First six rows", df = head(long, 6))))',
'}',
''
)

updated <- c(lines[seq_len(start - 1L)], replacement,
             lines[end:length(lines)])
writeLines(updated, path, useBytes = TRUE)

parse(path)
cat("PASS: step19 syntax check\n")

env <- new.env(parent = globalenv())
env$add_section <- function(ctx, ...) ctx
sys.source(path, envir = env)

make_ctx <- function() {
  z <- matrix(c(-1, 1, 0.5, -0.5, 1.2, -1.2),
              nrow = 2,
              dimnames = list(c("geneA", "geneB"),
                              c("S1", "S2", "S3")))
  sub <- matrix(c(5, 7, 6, 8, 9, 4),
                nrow = 2, dimnames = dimnames(z))
  list(z = z, heat_log = sub,
       meta = data.frame(sample = c("S1", "S2", "S3")),
       group = factor(c("Normal", "Tumor", "Normal")))
}

ctx <- env$step19(make_ctx())
stopifnot(nrow(ctx$long) == 6L,
          identical(names(ctx$long),
                    c("gene", "sample", "logcpm", "z_score", "group")),
          identical(ctx$long$sample, rep(c("S1", "S2", "S3"), each = 2)),
          identical(ctx$long$gene, rep(c("geneA", "geneB"), 3)))
cat("PASS: valid long-format conversion and sample alignment\n")

expect_error <- function(x, label) {
  failed <- inherits(try(env$step19(x), silent = TRUE), "try-error")
  if (!failed) stop(paste("Expected rejection:", label))
  cat("PASS:", label, "\n")
}

bad <- make_ctx()
bad$heat_log <- bad$heat_log[1, , drop = FALSE]
expect_error(bad, "matrix dimension mismatch")

bad <- make_ctx()
bad$z[1, 1] <- Inf
expect_error(bad, "non-finite Z-score rejection")

bad <- make_ctx()
bad$meta$sample[1] <- "OTHER"
expect_error(bad, "sample metadata mismatch rejection")

bad <- make_ctx()
bad$group[1] <- NA
expect_error(bad, "missing group rejection")

bad <- make_ctx()
bad$z <- bad$z[, 1:2, drop = FALSE]
bad$heat_log <- bad$heat_log[, 1:2, drop = FALSE]
bad$z <- bad$z[, 2:1, drop = FALSE]
expect_error(bad, "sample order mismatch rejection")

cat("ALL STEP19 TESTS PASSED\n")