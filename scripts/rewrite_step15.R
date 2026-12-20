path <- "R/steps.R"
src <- readLines(path, encoding = "UTF-8", warn = FALSE)

start <- grep("^step15\\s*<-\\s*function", src)
end <- grep("^step16\\s*<-\\s*function", src)

if (length(start) != 1 || length(end) != 1 || end <= start) {
  stop("Could not uniquely locate step15 boundaries.")
}

new_function <- c(
'step15 <- function(ctx) {',
'  cfg <- ctx$cfg',
'  res <- ctx$res',
'',
'  if (is.null(res) || !is.data.frame(res) || !"log2FC" %in% names(res)) {',
'    stop("step15: ctx$res must contain a log2FC column.")',
'  }',
'  if (!is.numeric(res$log2FC)) {',
'    stop("step15: log2FC must be numeric.")',
'  }',
'  if (length(cfg$lfc_cutoff) != 1L || !is.finite(cfg$lfc_cutoff) || cfg$lfc_cutoff < 0) {',
'    stop("step15: lfc_cutoff must be a non-negative finite number.")',
'  }',
'',
'  valid_fc <- res$log2FC[is.finite(res$log2FC)]',
'  if (length(valid_fc) == 0L) {',
'    stop("step15: no finite log2FC values are available for plotting.")',
'  }',
'',
'  p <- ggplot2::ggplot(data.frame(log2FC = valid_fc), ggplot2::aes(x = log2FC)) +',
'    ggplot2::geom_histogram(bins = 60, fill = "#8a8a8a", colour = "white", linewidth = 0.2) +',
'    ggplot2::geom_vline(xintercept = c(-cfg$lfc_cutoff, cfg$lfc_cutoff),',
'                        linetype = "dashed", colour = "#444444") +',
'    ggplot2::labs(title = "Distribution of log2 fold change",',
'      subtitle = paste0(cfg$case_level, " vs ", cfg$control_level),',
'      x = "log2 fold change", y = "Genes") + theme_bio()',
'',
'  f <- register_plot(ctx, "15_log2fc_hist", p, 7, 4.2)',
'  add_section(ctx, 15, "Effect size and direction of change",',
'    c("log2FC = effect size; sign = direction. p-value alone is not enough; both are needed."),',
'    figs = f)',
'  invisible(ctx)',
'}',
''
)

updated <- c(src[seq_len(start - 1)], new_function, src[end:length(src)])
writeLines(updated, path, useBytes = TRUE)

parse(path)
cat("PASS: step15 syntax check\n")

env <- new.env(parent = globalenv())
sys.source(path, envir = env)

env$theme_bio <- function() ggplot2::theme_minimal()
env$register_plot <- function(ctx, name, plot, width, height) {
  ctx$registered <- list(name = name, plot = plot, width = width, height = height)
  "plot15"
}
env$add_section <- function(ctx, ...) {
  ctx$section_added <- TRUE
  invisible(NULL)
}

make_ctx <- function(fc) {
  ctx <- new.env()
  ctx$cfg <- list(
    lfc_cutoff = 1,
    case_level = "Tumor",
    control_level = "Normal"
  )
  ctx$res <- data.frame(log2FC = fc)
  ctx
}

valid <- make_ctx(c(-2, -1, 0, 1, 2))
env$step15(valid)
stopifnot(
  identical(valid$registered$name, "15_log2fc_hist"),
  isTRUE(valid$section_added),
  inherits(valid$registered$plot, "ggplot")
)
cat("PASS: valid log2FC plot\n")

with_na <- make_ctx(c(-2, NA, 1, Inf, -Inf, 2))
env$step15(with_na)
stopifnot(inherits(with_na$registered$plot, "ggplot"))
cat("PASS: NA and infinite values handled\n")

empty <- make_ctx(c(NA, Inf, -Inf))
err <- tryCatch({ env$step15(empty); FALSE }, error = function(e) TRUE)
stopifnot(err)
cat("PASS: no finite values rejected\n")

invalid <- make_ctx(c(-2, 1, 2))
invalid$cfg$lfc_cutoff <- -1
err <- tryCatch({ env$step15(invalid); FALSE }, error = function(e) TRUE)
stopifnot(err)
cat("PASS: invalid cutoff rejected\n")
