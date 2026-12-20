path <- "R/steps.R"
src <- readLines(path, encoding = "UTF-8", warn = FALSE)

start <- grep("^step18\\s*<-\\s*function", src)
end <- grep("^step19\\s*<-\\s*function", src)

if (length(start) != 1 || length(end) != 1 || end <= start) {
  stop("Could not uniquely locate step18 boundaries.")
}

new_function <- c(
'step18 <- function(ctx) {',
'  cfg <- ctx$cfg',
'  z <- ctx$z',
'',
'  if (is.null(z) || !is.matrix(z) || !is.numeric(z)) {',
'    stop("step18: ctx$z must be a numeric matrix.")',
'  }',
'  if (nrow(z) < 2L || ncol(z) < 2L) {',
'    stop("step18: at least 2 genes and 2 samples are required.")',
'  }',
'  if (is.null(rownames(z)) || is.null(colnames(z)) ||',
'      anyDuplicated(rownames(z)) || anyDuplicated(colnames(z))) {',
'    stop("step18: unique gene and sample names are required.")',
'  }',
'  if (any(!is.finite(z))) {',
'    stop("step18: Z-score matrix contains non-finite values.")',
'  }',
'  if (is.null(ctx$meta) || !is.data.frame(ctx$meta) ||',
'      !all(c("sample", "group") %in% names(ctx$meta))) {',
'    stop("step18: metadata must contain sample and group columns.")',
'  }',
'  if (is.null(ctx$group) || length(ctx$group) != nrow(ctx$meta) ||',
'      anyNA(ctx$meta$sample) || anyDuplicated(ctx$meta$sample) ||',
'      !setequal(as.character(ctx$meta$sample), colnames(z))) {',
'    stop("step18: metadata samples do not match heatmap samples.")',
'  }',
'',
'  idx <- match(colnames(z), as.character(ctx$meta$sample))',
'  if (anyNA(idx)) stop("step18: sample metadata alignment failed.")',
'  group_values <- as.character(ctx$group[idx])',
'  if (anyNA(group_values) || any(!nzchar(group_values))) {',
'    stop("step18: missing or empty sample groups detected.")',
'  }',
'',
'  clustering <- tryCatch(stats::hclust(stats::dist(z)),',
'    error = function(e) stop("step18: gene clustering failed: ", conditionMessage(e)))',
'  ord <- rownames(z)[clustering$order]',
'',
'  d <- data.frame(',
'    gene = factor(rep(rownames(z), ncol(z)), levels = rev(ord)),',
'    sample = factor(rep(colnames(z), each = nrow(z)), levels = colnames(z)),',
'    z = as.vector(z),',
'    stringsAsFactors = FALSE',
'  )',
'  d$group <- factor(rep(group_values, each = nrow(z)))',
'',
'  p <- ggplot2::ggplot(d, ggplot2::aes(x = sample, y = gene, fill = z)) +',
'    ggplot2::geom_tile(colour = "white", linewidth = 0.4) +',
'    ggplot2::facet_grid(~group, scales = "free_x", space = "free_x") +',
'    ggplot2::scale_fill_gradient2(',
'      low = COL_CTRL, mid = COL_MID, high = COL_CASE,',
'      midpoint = 0, limits = c(-2.5, 2.5),',
'      oob = scales::squish, name = "Z-score"',
'    ) +',
'    ggplot2::labs(',
'      title = paste0("Top ", nrow(z), " genes (row Z-score)"),',
'      x = NULL, y = NULL',
'    ) +',
'    theme_bio() + ggplot2::theme(',
'      panel.grid = ggplot2::element_blank(),',
'      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),',
'      axis.text.y = ggplot2::element_text(size = ifelse(nrow(z) > 40, 6, 8)),',
'      strip.text = ggplot2::element_text(face = "bold")',
'    )',
'',
'  plot_width <- max(6, 0.4 * ncol(z) + 3)',
'  plot_height <- max(4, 0.2 * nrow(z) + 2)',
'  f <- register_plot(ctx, "18_heatmap", p, plot_width, plot_height)',
'  add_section(ctx, 18, "Heatmap rendering",',
'    "Rows are genes (hierarchically clustered), columns are samples, groups are faceted.",',
'    figs = f)',
'  invisible(ctx)',
'}',
''
)

updated <- c(src[seq_len(start - 1)], new_function, src[end:length(src)])
writeLines(updated, path, useBytes = TRUE)

parse(path)
cat("PASS: step18 syntax check\n")

env <- new.env(parent = globalenv())
sys.source(path, envir = env)

env$COL_CTRL <- "#2166ac"
env$COL_MID <- "#f7f7f7"
env$COL_CASE <- "#b2182b"
env$theme_bio <- function() ggplot2::theme_minimal()
env$register_plot <- function(ctx, name, plot, width, height) {
  ctx$registered <- list(name = name, plot = plot, width = width, height = height)
  "plot18"
}
env$add_section <- function(ctx, ...) {
  ctx$section_added <- TRUE
  invisible(NULL)
}

make_ctx <- function() {
  z <- matrix(
    c(-1, 0, 1, 2,
       1, 0, -1, -2,
       0.5, 1, -0.5, -1),
    nrow = 3, byrow = TRUE,
    dimnames = list(c("g1", "g2", "g3"), c("s1", "s2", "s3", "s4"))
  )
  ctx <- new.env()
  ctx$cfg <- list()
  ctx$z <- z
  ctx$meta <- data.frame(
    sample = c("s1", "s2", "s3", "s4"),
    group = c("Normal", "Normal", "Tumor", "Tumor")
  )
  ctx$group <- factor(c("Normal", "Normal", "Tumor", "Tumor"))
  ctx
}

valid <- make_ctx()
env$step18(valid)
stopifnot(
  identical(valid$registered$name, "18_heatmap"),
  inherits(valid$registered$plot, "ggplot"),
  isTRUE(valid$section_added),
  valid$registered$width >= 6,
  valid$registered$height >= 4
)
cat("PASS: valid heatmap and plot registration\n")

bad_z <- make_ctx()
bad_z$z[1, 1] <- NA_real_
err <- tryCatch({ env$step18(bad_z); FALSE }, error = function(e) TRUE)
stopifnot(err)
cat("PASS: non-finite Z-score rejection\n")

bad_meta <- make_ctx()
bad_meta$meta$sample[1] <- "unknown"
err <- tryCatch({ env$step18(bad_meta); FALSE }, error = function(e) TRUE)
stopifnot(err)
cat("PASS: sample metadata mismatch rejection\n")

small <- make_ctx()
small$z <- small$z[1, , drop = FALSE]
err <- tryCatch({ env$step18(small); FALSE }, error = function(e) TRUE)
stopifnot(err)
cat("PASS: insufficient genes rejection\n")

bad_group <- make_ctx()
bad_group$group[1] <- NA
err <- tryCatch({ env$step18(bad_group); FALSE }, error = function(e) TRUE)
stopifnot(err)
cat("PASS: missing group rejection\n")
