path <- "R/steps.R"
src <- readLines(path, encoding = "UTF-8", warn = FALSE)

start <- grep("^step14\\s*<-\\s*function", src)
end <- grep("^step15\\s*<-\\s*function", src)

if (length(start) != 1 || length(end) != 1 || end <= start) {
  stop("Could not uniquely locate step14 boundaries.")
}

new_function <- c(
'step14 <- function(ctx) {',
'  cfg <- ctx$cfg',
'  res <- ctx$res',
'',
'  required <- c("gene", "log2FC", "p_value", "padj")',
'  missing_cols <- setdiff(required, names(res))',
'  if (length(missing_cols)) {',
'    stop("step14: missing columns: ", paste(missing_cols, collapse = ", "))',
'  }',
'  if (!is.numeric(res$log2FC) || !is.numeric(res$p_value) || !is.numeric(res$padj)) {',
'    stop("step14: log2FC, p_value and padj must be numeric.")',
'  }',
'  if (nrow(res) == 0L) stop("step14: differential-expression results are empty.")',
'  if (anyDuplicated(res$gene)) stop("step14: duplicated gene identifiers detected.")',
'  if (any(!is.na(res$p_value) & (res$p_value < 0 | res$p_value > 1))) {',
'    stop("step14: p-values must be between 0 and 1.")',
'  }',
'  if (any(!is.na(res$padj) & (res$padj < 0 | res$padj > 1))) {',
'    stop("step14: adjusted p-values must be between 0 and 1.")',
'  }',
'  if (length(cfg$fdr_cutoff) != 1L || !is.finite(cfg$fdr_cutoff) ||',
'      cfg$fdr_cutoff <= 0 || cfg$fdr_cutoff >= 1) {',
'    stop("step14: fdr_cutoff must be between 0 and 1.")',
'  }',
'  if (length(cfg$lfc_cutoff) != 1L || !is.finite(cfg$lfc_cutoff) || cfg$lfc_cutoff < 0) {',
'    stop("step14: lfc_cutoff must be a non-negative finite number.")',
'  }',
'',
'  res$direction <- ifelse(is.na(res$log2FC), NA_character_,',
'    ifelse(res$log2FC > 0, "Up", ifelse(res$log2FC < 0, "Down", "Flat")))',
'',
'  significant <- !is.na(res$padj) & !is.na(res$log2FC) &',
'    res$padj < cfg$fdr_cutoff & abs(res$log2FC) >= cfg$lfc_cutoff',
'',
'  res$status <- "NS"',
'  res$status[significant & res$log2FC > 0] <- "Up"',
'  res$status[significant & res$log2FC < 0] <- "Down"',
'  res$status[significant & res$log2FC == 0] <- "NS"',
'',
'  ord <- order(is.na(res$padj), res$padj, is.na(res$p_value), res$p_value)',
'  res <- res[ord, , drop = FALSE]',
'  rownames(res) <- NULL',
'  ctx$res <- res',
'',
'  cnt <- table(factor(res$status, levels = c("Up", "Down", "NS")))',
'  top <- head(res[, c("gene", "log2FC", "p_value", "padj", "status"), drop = FALSE], 10)',
'',
'  add_section(ctx, 14, "Genome-wide statistical testing",',
'    c(paste0("**", nrow(res), "** genes were tested. Significant genes: **Up = ",',
'      cnt["Up"], "**, **Down = ", cnt["Down"], "** (FDR < ", cfg$fdr_cutoff,',
'      " and |log2FC| >= ", cfg$lfc_cutoff, ").")),',
'    tables = list(list(caption = "Top 10 genes by FDR", df = top)))',
'  invisible(ctx)',
'}',
''
)

updated <- c(src[seq_len(start - 1)], new_function, src[end:length(src)])
writeLines(updated, path, useBytes = TRUE)

parse(path)
cat("PASS: step14 syntax check\n")

env <- new.env(parent = globalenv())
sys.source(path, envir = env)
env$add_section <- function(...) invisible(NULL)

make_ctx <- function() {
  ctx <- new.env()
  ctx$cfg <- list(fdr_cutoff = 0.05, lfc_cutoff = 1)
  ctx$res <- data.frame(
    gene = c("g1", "g2", "g3", "g4", "g5"),
    log2FC = c(2, -2, 0.2, NA, 1.5),
    p_value = c(0.001, 0.002, 0.3, NA, 0.01),
    padj = c(0.01, 0.02, 0.4, NA, 0.03)
  )
  ctx
}

valid <- make_ctx()
env$step14(valid)
stopifnot(
  identical(valid$res$status[match(c("g1", "g2"), valid$res$gene)], c("Up", "Down")),
  valid$res$status[match("g3", valid$res$gene)] == "NS",
  is.na(valid$res$direction[match("g4", valid$res$gene)]),
  nrow(valid$res) == 5
)
cat("PASS: valid results and NA handling\n")

bad_p <- make_ctx()
bad_p$res$p_value[1] <- 1.5
err <- tryCatch({ env$step14(bad_p); FALSE }, error = function(e) TRUE)
stopifnot(err)
cat("PASS: invalid p-value rejection\n")

bad_dup <- make_ctx()
bad_dup$res$gene[2] <- "g1"
err <- tryCatch({ env$step14(bad_dup); FALSE }, error = function(e) TRUE)
stopifnot(err)
cat("PASS: duplicate gene rejection\n")

empty <- make_ctx()
empty$res <- empty$res[FALSE, ]
err <- tryCatch({ env$step14(empty); FALSE }, error = function(e) TRUE)
stopifnot(err)
cat("PASS: empty results rejection\n")
