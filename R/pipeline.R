# ======================= Pipeline runner ==============================
source_utf8 <- function(f) eval(parse(text = readLines(f, encoding = "UTF-8", warn = FALSE), keep.source = FALSE), envir = globalenv())
source_utf8("R/helpers.R")
source_utf8("R/steps.R")
source_utf8("R/gsea.R")

STEP_TITLES <- c(
  "Final Gene Expression Analysis Project", "Project path setup", "Research question definition",
  "Data ingestion", "Sample validation and alignment", "Numeric matrix construction",
  "QC metrics computation", "Library size plot", "Low-expression gene filtering",
  "CPM normalization and log transformation", "Post-normalization expression distribution",
  "Differential expression setup", "Gene-of-interest test", "Genome-wide statistical testing",
  "Effect size and direction of change", "Multiple testing correction",
  "Heatmap and Z-score preparation", "Heatmap rendering", "Data reshaping to long format",
  "Layered plot construction", "Plot formatting and export", "Analysis table export",
  "Final report generation", "Final validation and conclusion")

run_pipeline <- function(cfg, progress = NULL, stop_at = 24) {
  ctx <- new.env()
  ctx$cfg <- cfg
  ctx$sections <- list(); ctx$plots <- list(); ctx$status <- list()
  steps <- mget(sprintf("step%02d", 1:24), envir = globalenv())
  for (i in seq_len(min(stop_at, 24))) {
    if (is.function(progress)) progress(i, STEP_TITLES[i])
    res <- tryCatch({ steps[[i]](ctx); NULL }, error = function(e) conditionMessage(e))
    if (!is.null(res)) {
      ctx$status[[i]] <- paste("ERROR:", res)
      add_section(ctx, i, STEP_TITLES[i], c(paste0("**Error in this stage:** `", res, "`"),
                                            "The pipeline stopped at this stage."))
      ctx$failed_step <- i
      break
    } else ctx$status[[i]] <- "OK"
  }
  if (!is.null(ctx$outdir) && is.null(ctx$failed_step)) {
    tryCatch(
      run_gsea(ctx),
      error = function(e) {
        ctx$gsea_status <- paste("failed:", conditionMessage(e))
        message("GSEA error: ", conditionMessage(e))
        NULL
      }
    )

    tryCatch(
      add_gsea_section(ctx),
      error = function(e) {
        ctx$gsea_report_status <- paste("failed:", conditionMessage(e))
        message("GSEA report error: ", conditionMessage(e))
        NULL
      }
    )
  }
  if (!is.null(ctx$outdir)) try(render_report(ctx), silent = TRUE)
  ctx
}

render_report <- function(ctx) {
  cfg <- ctx$cfg
  out <- c(paste0("# ", cfg$project_title), "",
           paste0("*Run date:* ", format(Sys.time(), "%Y-%m-%d %H:%M"),
                  " &nbsp;|&nbsp; *R:* ", R.version.string), "",
           "> This report was generated automatically from a full pipeline run.", "",
           "## Stage index", "")
  for (s in ctx$sections) out <- c(out, sprintf("%d. [%s](#step-%02d)", s$n, s$title, s$n))
  out <- c(out, "")
  for (s in ctx$sections) {
    out <- c(out, sprintf("<a id=\"step-%02d\"></a>", s$n), "",
             sprintf("## %02d. %s", s$n, s$title), "")
    if (length(s$text)) out <- c(out, s$text, "")
    for (tb in s$tables) {
      if (!is.null(tb$caption)) out <- c(out, paste0("**", tb$caption, "**"), "")
      out <- c(out, md_table(tb$df), "")
    }
    for (f in s$figs) out <- c(out, sprintf("![%s](figures/%s)",
                                            tools::file_path_sans_ext(basename(f)), f), "")
    code <- step_code(s$n)
    if (!is.null(code)) out <- c(out,
                                 "<details><summary>R code for this stage</summary>",
                                 "", "```r", code, "```", "", "</details>", "")
  }
  writeLines(enc2utf8(out), file.path(ctx$outdir, "report.md"), useBytes = TRUE)
  invisible(file.path(ctx$outdir, "report.md"))
}