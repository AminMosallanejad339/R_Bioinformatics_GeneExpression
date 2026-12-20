path <- "R/steps.R"
src <- readLines(path, encoding = "UTF-8")

start <- grep("^step23\\s*<-\\s*function", src)
end <- grep("^step24\\s*<-\\s*function", src)

if (length(start) != 1 || length(end) != 1 || end <= start) {
  stop("Could not locate step23 boundaries.")
}

new_fun <- c(
'step23 <- function(ctx) {',
'  if (is.null(ctx$outdir) || length(ctx$outdir) != 1 || !nzchar(ctx$outdir)) {',
'    stop("A valid report output directory is required.")',
'  }',
'  if (!dir.exists(ctx$outdir)) stop("Report output directory does not exist.")',
'  if (file.access(ctx$outdir, 2) != 0) stop("Report output directory is not writable.")',
'  if (is.null(ctx$figdir) || length(ctx$figdir) != 1 || !dir.exists(ctx$figdir)) {',
'    stop("A valid figure directory is required.")',
'  }',
'',
'  png_files <- list.files(ctx$figdir, pattern = "\\\\.png$", full.names = TRUE, ignore.case = TRUE)',
'  nfig <- length(png_files)',
'  if (nfig > 0) {',
'    sizes <- file.info(png_files)$size',
'    if (anyNA(sizes) || any(sizes <= 0)) stop("One or more PNG figures are empty or unreadable.")',
'  }',
'',
'  report_file <- file.path(ctx$outdir, "report.md")',
'  add_section(ctx, 23, "Final report generation",',
'    paste0("Markdown report: `", report_file, "` (", nfig, " PNG figures)."))',
'',
'  if (!exists("render_report", mode = "function", inherits = TRUE)) {',
'    stop("render_report() is not available.")',
'  }',
'  tryCatch(render_report(ctx),',
'    error = function(e) stop(paste0("Report generation failed: ", conditionMessage(e))))',
'',
'  if (!file.exists(report_file)) stop("Report file was not created.")',
'  size <- file.info(report_file)$size',
'  if (is.na(size) || size <= 0) stop("Generated report is empty.")',
'  report_text <- tryCatch(readLines(report_file, encoding = "UTF-8", warn = FALSE),',
'                          error = function(e) stop(paste("Cannot read generated report:", conditionMessage(e))))',
'  if (length(report_text) == 0 || !any(nzchar(trimws(report_text)))) {',
'    stop("Generated report contains no readable content.")',
'  }',
'  invisible(ctx)',
'}'
)

out <- c(src[seq_len(start - 1)], new_fun, src[end:length(src)])
writeLines(out, path, useBytes = TRUE)

parse(path)
cat("PASS: step23 syntax check\n")

env <- new.env(parent = globalenv())

env$add_section <- function(ctx, n, title, text = character(),
                            tables = list(), figs = character()) {
  ctx$sections[[length(ctx$sections) + 1]] <- list(
    n = n, title = title, text = text, tables = tables, figs = figs
  )
  invisible(NULL)
}

env$render_report <- function(ctx) {
  writeLines(
    c("# Test report", "Step 23 report generation test passed."),
    file.path(ctx$outdir, "report.md"),
    useBytes = TRUE
  )
  invisible(TRUE)
}

sys.source(path, envir = env)

make_ctx <- function() {
  out <- tempfile("step23_out_")
  fig <- tempfile("step23_fig_")
  dir.create(out)
  dir.create(fig)

  ctx <- new.env(parent = emptyenv())
  ctx$outdir <- out
  ctx$figdir <- fig
  ctx$sections <- list()
  ctx
}

ctx <- make_ctx()
file.create(file.path(ctx$figdir, "test.png"))
env$step23(ctx)
stopifnot(
  file.exists(file.path(ctx$outdir, "report.md")),
  file.info(file.path(ctx$outdir, "report.md"))$size > 0,
  length(ctx$sections) == 1
)
cat("PASS: valid report generation and verification\n")

bad <- make_ctx()
bad$outdir <- file.path(bad$outdir, "missing")
err <- try(env$step23(bad), silent = TRUE)
stopifnot(inherits(err, "try-error"))
cat("PASS: missing output directory rejection\n")

bad <- make_ctx()
bad$figdir <- file.path(bad$figdir, "missing")
err <- try(env$step23(bad), silent = TRUE)
stopifnot(inherits(err, "try-error"))
cat("PASS: missing figure directory rejection\n")

bad <- make_ctx()
file.create(file.path(bad$figdir, "broken.png"))
env$render_report <- function(ctx) {
  stop("Deliberate report failure")
}
err <- try(env$step23(bad), silent = TRUE)
stopifnot(inherits(err, "try-error"))
cat("PASS: report generation failure handling\n")

bad <- make_ctx()
env$render_report <- function(ctx) {
  file.create(file.path(ctx$outdir, "report.md"))
}
err <- try(env$step23(bad), silent = TRUE)
stopifnot(inherits(err, "try-error"))
cat("PASS: empty report rejection\n")

cat("ALL STEP23 TESTS PASSED\n")