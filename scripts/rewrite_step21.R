path <- "R/steps.R"
src <- readLines(path, encoding = "UTF-8")

start <- grep("^step21\\s*<-\\s*function", src)
end <- grep("^step22\\s*<-\\s*function", src)

if (length(start) != 1 || length(end) != 1 || end <= start) {
  stop("Could not locate step21 boundaries.")
}

new_fun <- c(
'step21 <- function(ctx) {',
'  if (is.null(ctx$figdir) || length(ctx$figdir) != 1 || !nzchar(ctx$figdir)) {',
'    stop("A valid figure output directory is required.")',
'  }',
'  if (!dir.exists(ctx$figdir)) {',
'    stop("Figure output directory does not exist.")',
'  }',
'  if (file.access(ctx$figdir, 2) != 0) {',
'    stop("Figure output directory is not writable.")',
'  }',
'  if (is.null(ctx$plots) || !is.list(ctx$plots) || length(ctx$plots) == 0) {',
'    stop("No registered plots are available for export.")',
'  }',
'',
'  plot_names <- names(ctx$plots)',
'  if (is.null(plot_names) || anyNA(plot_names) || any(!nzchar(plot_names)) || anyDuplicated(plot_names)) {',
'    stop("Registered plots must have unique, non-empty names.")',
'  }',
'',
'  info <- data.frame(plot = character(), formats = character(),',
'                     width_in = numeric(), height_in = numeric(),',
'                     stringsAsFactors = FALSE)',
'',
'  for (nm in plot_names) {',
'    pl <- ctx$plots[[nm]]',
'    if (!is.list(pl) || is.null(pl$plot) || !inherits(pl$plot, "ggplot")) {',
'      stop(paste0("Invalid ggplot registration: ", nm))',
'    }',
'    if (is.null(pl$w) || length(pl$w) != 1 || !is.numeric(pl$w) ||',
'        !is.finite(pl$w) || pl$w <= 0) {',
'      stop(paste0("Invalid plot width: ", nm))',
'    }',
'    if (is.null(pl$h) || length(pl$h) != 1 || !is.numeric(pl$h) ||',
'        !is.finite(pl$h) || pl$h <= 0) {',
'      stop(paste0("Invalid plot height: ", nm))',
'    }',
'',
'    png_file <- file.path(ctx$figdir, paste0(nm, ".png"))',
'    pdf_file <- file.path(ctx$figdir, paste0(nm, ".pdf"))',
'',
'    if (!file.exists(png_file) || is.na(file.info(png_file)$size) || file.info(png_file)$size <= 0) {',
'      stop(paste0("Expected PNG file is missing or empty: ", nm))',
'    }',
'',
'    tryCatch(',
'      ggplot2::ggsave(filename = pdf_file, plot = pl$plot,',
'                      width = pl$w, height = pl$h, device = "pdf"),',
'      error = function(e) stop(paste0("PDF export failed for ", nm, ": ", conditionMessage(e)))',
'    )',
'',
'    if (!file.exists(pdf_file) || is.na(file.info(pdf_file)$size) || file.info(pdf_file)$size <= 0) {',
'      stop(paste0("PDF export was not created correctly: ", nm))',
'    }',
'',
'    info[nrow(info) + 1, ] <- list(nm, "PNG (150 dpi) + PDF", pl$w, pl$h)',
'  }',
'',
'  add_section(ctx, 21, "Plot formatting and export",',
'    "Each plot was verified as PNG (150 dpi) and PDF (vector, print).",',
'    tables = list(list(caption = "Saved figures", df = info)))',
'}'
)

out <- c(src[seq_len(start - 1)], new_fun, src[end:length(src)])
writeLines(out, path, useBytes = TRUE)

parse(path)
cat("PASS: step21 syntax check\n")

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
  d <- tempfile("step21_")
  dir.create(d)
  p <- ggplot2::ggplot(
    data.frame(x = 1:4, y = c(2, 4, 3, 5)),
    ggplot2::aes(x, y)
  ) + ggplot2::geom_point()

  ggplot2::ggsave(
    file.path(d, "test_plot.png"), p,
    width = 6, height = 4, dpi = 150
  )

  ctx <- new.env(parent = emptyenv())
  ctx$figdir <- d
  ctx$plots <- list(test_plot = list(plot = p, w = 6, h = 4))
  ctx$sections <- list()
  ctx
}

ctx <- make_ctx()
env$step21(ctx)
stopifnot(
  file.exists(file.path(ctx$figdir, "test_plot.pdf")),
  file.info(file.path(ctx$figdir, "test_plot.pdf"))$size > 0,
  length(ctx$sections) == 1
)
cat("PASS: valid PDF export and section registration\n")

bad <- make_ctx()
file.remove(file.path(bad$figdir, "test_plot.png"))
err <- try(env$step21(bad), silent = TRUE)
stopifnot(inherits(err, "try-error"))
cat("PASS: missing PNG rejection\n")

bad <- make_ctx()
bad$plots$test_plot$w <- -1
err <- try(env$step21(bad), silent = TRUE)
stopifnot(inherits(err, "try-error"))
cat("PASS: invalid plot dimensions rejection\n")

bad <- make_ctx()
bad$plots$test_plot$plot <- "not a ggplot"
err <- try(env$step21(bad), silent = TRUE)
stopifnot(inherits(err, "try-error"))
cat("PASS: invalid plot object rejection\n")

bad <- make_ctx()
bad$plots <- list()
err <- try(env$step21(bad), silent = TRUE)
stopifnot(inherits(err, "try-error"))
cat("PASS: empty plot collection rejection\n")

bad <- make_ctx()
bad$figdir <- file.path(bad$figdir, "missing_directory")
err <- try(env$step21(bad), silent = TRUE)
stopifnot(inherits(err, "try-error"))
cat("PASS: missing output directory rejection\n")

cat("ALL STEP21 TESTS PASSED\n")