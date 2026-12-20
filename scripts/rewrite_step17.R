path <- "R/steps.R"
src <- readLines(path, encoding = "UTF-8", warn = FALSE)

start <- grep("^step17\\s*<-\\s*function", src)
end <- grep("^step18\\s*<-\\s*function", src)

if (length(start) != 1 || length(end) != 1 || end <= start) {
  stop("Could not uniquely locate step17 boundaries.")
}

new_function <- c(
'step17 <- function(ctx) {',
'  cfg <- ctx$cfg',
'  res <- ctx$res',
'',
'  if (is.null(res) || !is.data.frame(res) ||',
'      !all(c("gene", "padj") %in% names(res))) {',
'    stop("step17: results must contain gene and padj columns.")',
'  }',
'  if (is.null(ctx$logcpm) || !is.matrix(ctx$logcpm) ||',
'      !is.numeric(ctx$logcpm)) {',
'    stop("step17: ctx$logcpm must be a numeric matrix.")',
'  }',
'  if (is.null(rownames(ctx$logcpm)) || is.null(colnames(ctx$logcpm))) {',
'    stop("step17: expression matrix must have gene and sample names.")',
'  }',
'  if (anyDuplicated(rownames(ctx$logcpm)) || anyDuplicated(colnames(ctx$logcpm))) {',
'    stop("step17: duplicated gene or sample names detected in expression matrix.")',
'  }',
'  if (any(!is.finite(ctx$logcpm))) {',
'    stop("step17: expression matrix contains non-finite values.")',
'  }',
'  if (!is.numeric(res$padj)) {',
'    stop("step17: padj must be numeric.")',
'  }',
'  if (length(cfg$top_n_heatmap) != 1L || !is.finite(cfg$top_n_heatmap) ||',
'      cfg$top_n_heatmap < 2 || cfg$top_n_heatmap != as.integer(cfg$top_n_heatmap)) {',
'    stop("step17: top_n_heatmap must be an integer >= 2.")',
'  }',
'',
'  ranked <- res$gene[!is.na(res$padj) & !is.na(res$gene)]',
'  ranked <- ranked[!duplicated(ranked)]',
'  available <- intersect(ranked, rownames(ctx$logcpm))',
'  genes <- utils::head(available, as.integer(cfg$top_n_heatmap))',
'',
'  g <- cfg$gene_of_interest',
'  if (!is.null(g) && length(g) == 1L && !is.na(g) &&',
'      g %in% rownames(ctx$logcpm) && !g %in% genes) {',
'    if (length(genes) >= as.integer(cfg$top_n_heatmap)) {',
'      genes[length(genes)] <- g',
'    } else {',
'      genes <- c(genes, g)',
'    }',
'  }',
'',
'  genes <- unique(genes)',
'  if (length(genes) < 2L) {',
'    stop("step17: at least 2 available genes are required for a heatmap.")',
'  }',
'  if (is.null(ctx$group) || length(ctx$group) != ncol(ctx$logcpm)) {',
'    stop("step17: group vector must match expression matrix columns.")',
'  }',
'',
'  o <- order(ctx$group)',
'  sub <- ctx$logcpm[genes, o, drop = FALSE]',
'  z <- t(scale(t(sub)))',
'  z[!is.finite(z)] <- 0',
'',
'  if (!identical(dim(z), dim(sub)) || any(!is.finite(z))) {',
'    stop("step17: Z-score matrix validation failed.")',
'  }',
'',
'  ctx$heat_genes <- genes',
'  ctx$heat_log <- sub',
'  ctx$z <- z',
'',
'  add_section(ctx, 17, "Heatmap and Z-score preparation",',
'    c(paste0("**", length(genes), "** top genes were selected. Z-score was computed per gene."),',
'      "Z-scores put low- and high-expressed genes on the same scale."))',
'  invisible(ctx)',
'}',
''
)

updated <- c(src[seq_len(start - 1)], new_function, src[end:length(src)])
writeLines(updated, path, useBytes = TRUE)

parse(path)
cat("PASS: step17 syntax check\n")

env <- new.env(parent = globalenv())
sys.source(path, envir = env)
env$add_section <- function(...) invisible(NULL)

make_ctx <- function() {
  ctx <- new.env()
  ctx$cfg <- list(top_n_heatmap = 3, gene_of_interest = "g5")
  ctx$res <- data.frame(
    gene = paste0("g", 1:5),
    padj = c(0.001, 0.002, 0.003, NA, 0.01)
  )
  ctx$logcpm <- matrix(
    c(1, 2, 3, 4,
      2, 3, 4, 5,
      3, 4, 5, 6,
      4, 5, 6, 7,
      5, 5, 5, 5),
    nrow = 5, byrow = TRUE,
    dimnames = list(paste0("g", 1:5), paste0("s", 1:4))
  )
  ctx$group <- factor(c("Normal", "Normal", "Tumor", "Tumor"))
  ctx
}

valid <- make_ctx()
env$step17(valid)
stopifnot(
  length(valid$heat_genes) == 3,
  "g5" %in% valid$heat_genes,
  all(is.finite(valid$z)),
  identical(dim(valid$z), dim(valid$heat_log)),
  all(valid$z["g5", ] == 0)
)
cat("PASS: valid gene selection and Z-score\n")

missing <- make_ctx()
missing$logcpm <- missing$logcpm[1:1, , drop = FALSE]
err <- tryCatch({ env$step17(missing); FALSE }, error = function(e) TRUE)
stopifnot(err)
cat("PASS: insufficient available genes rejected\n")

bad_matrix <- make_ctx()
bad_matrix$logcpm[1, 1] <- NA_real_
err <- tryCatch({ env$step17(bad_matrix); FALSE }, error = function(e) TRUE)
stopifnot(err)
cat("PASS: non-finite expression values rejected\n")

bad_config <- make_ctx()
bad_config$cfg$top_n_heatmap <- 1
err <- tryCatch({ env$step17(bad_config); FALSE }, error = function(e) TRUE)
stopifnot(err)
cat("PASS: invalid top_n_heatmap rejected\n")

bad_group <- make_ctx()
bad_group$group <- factor(c("Normal", "Tumor"))
err <- tryCatch({ env$step17(bad_group); FALSE }, error = function(e) TRUE)
stopifnot(err)
cat("PASS: group alignment validation\n")
