source("R/steps.R", local = globalenv(), encoding = "UTF-8")

add_section <- function(ctx, n, title, text = character(),
                        tables = list(), figs = character()) {
  ctx$sections[[length(ctx$sections) + 1]] <- list(
    n = n, title = title, text = text, tables = tables, figs = figs
  )
}

render_report <- function(ctx) {
  writeLines(
    c("# Test report", "Report generation test passed."),
    file.path(ctx$outdir, "report.md")
  )
}

make_png <- function(path) {
  writeBin(as.raw(c(
    137,80,78,71,13,10,26,10,
    0,0,0,13,73,72,68,82,
    0,0,0,1,0,0,0,1,8,6,0,0,0,31,21,196,137,
    0,0,0,11,73,68,65,84,
    120,156,99,248,15,0,1,1,1,0,24,221,141,181,
    0,0,0,0,73,69,78,68,174,66,96,130
  )), path)
}

make_ctx <- function() {
  out <- tempfile("step23_out_")
  fig <- tempfile("step23_fig_")
  dir.create(out)
  dir.create(fig)
  ctx <- new.env(parent = globalenv())
  ctx$outdir <- out
  ctx$figdir <- fig
  ctx$sections <- list()
  ctx
}

ctx <- make_ctx()
make_png(file.path(ctx$figdir, "test.png"))
step23(ctx)
stopifnot(file.exists(file.path(ctx$outdir, "report.md")))
stopifnot(file.info(file.path(ctx$outdir, "report.md"))$size > 0)
stopifnot(length(ctx$sections) == 1)
cat("PASS: valid report generation\n")

bad <- make_ctx()
bad$outdir <- file.path(bad$outdir, "missing")
stopifnot(inherits(try(step23(bad), silent = TRUE), "try-error"))
cat("PASS: missing output directory rejection\n")

bad <- make_ctx()
bad$figdir <- file.path(bad$figdir, "missing")
stopifnot(inherits(try(step23(bad), silent = TRUE), "try-error"))
cat("PASS: missing figure directory rejection\n")

bad <- make_ctx()
make_png(file.path(bad$figdir, "test.png"))
render_report <- function(ctx) stop("Deliberate report failure")
stopifnot(inherits(try(step23(bad), silent = TRUE), "try-error"))
cat("PASS: report generation failure handling\n")

bad <- make_ctx()
render_report <- function(ctx) {
  file.create(file.path(ctx$outdir, "report.md"))
}
stopifnot(inherits(try(step23(bad), silent = TRUE), "try-error"))
cat("PASS: empty report rejection\n")

cat("ALL STEP23 TESTS PASSED\n")