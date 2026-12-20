# ======================================================================
#  Shiny dashboard to run the 24-stage pipeline
#  Run in R:   shiny::runApp()     (from inside the project folder)
# ======================================================================
library(shiny)
if (!l10n_info()[["UTF-8"]]) suppressWarnings(try(Sys.setlocale("LC_CTYPE", "C.UTF-8"), silent = TRUE))
source_utf8 <- function(f) eval(parse(text = readLines(f, encoding = "UTF-8", warn = FALSE), keep.source = FALSE), envir = globalenv())
source_utf8("config.R")
source_utf8("R/pipeline.R")
dir.create("outputs", showWarnings = FALSE)
addResourcePath("outfiles", normalizePath("outputs"))

base_cfg <- cfg

inline_md <- function(x) {
  x <- htmltools::htmlEscape(x)
  x <- gsub("\\*\\*(.+?)\\*\\*", "<b>\\1</b>", x)
  x <- gsub("`(.+?)`", "<code>\\1</code>", x)
  x
}
text_block <- function(lines) {
  out <- list(); bullets <- character()
  flush <- function() if (length(bullets)) {
    out[[length(out) + 1]] <<- tags$ul(lapply(bullets, function(b) tags$li(HTML(inline_md(b)))))
    bullets <<- character()
  }
  for (l in lines) {
    if (grepl("^- ", l)) bullets <- c(bullets, sub("^- ", "", l))
    else { flush(); if (nzchar(l)) out[[length(out) + 1]] <- tags$p(HTML(inline_md(l))) }
  }
  flush(); tags$div(class = "txt", out)
}
df_html <- function(df) {
  f <- function(x) if (is.numeric(x)) ifelse(is.na(x), "NA", formatC(x, digits = 4, format = "g")) else as.character(x)
  tags$div(class = "tbl", tags$table(
    tags$thead(tags$tr(lapply(names(df), tags$th))),
    tags$tbody(lapply(seq_len(nrow(df)), function(i)
      tags$tr(lapply(df, function(col) tags$td(f(col[i]))))))))
}

ui <- fluidPage(
  tags$head(tags$title("Bioinformatics Final Project"), tags$style(HTML("
    body{background:#f6f7f9;color:#191919;font-family:system-ui,-apple-system,'Segoe UI',Tahoma,sans-serif}
    h2.title{font-weight:700;margin:18px 0 2px} .sub{color:#666;margin-bottom:14px}
    .kpis{display:flex;gap:12px;flex-wrap:wrap;margin:10px 0 16px}
    .kpi{background:#fff;border-radius:10px;padding:10px 16px;min-width:130px;border:1px solid #e6e6e6}
    .kpi .v{font-size:24px;font-weight:700} .kpi .l{color:#666;font-size:12px}
    .card{background:#fff;border:1px solid #e6e6e6;border-radius:10px;padding:14px 18px;margin-bottom:14px}
    .side .radio{margin:0} .side input[type=radio]{display:none}
    .side .radio label{display:block;padding:4px 6px;border-radius:6px;margin:0;font-weight:400}
    .side .radio label:hover{background:#eef3fb}
    .side .radio input:checked + span{font-weight:700;color:#257de0}
    .txt{line-height:1.9} .tbl{overflow-x:auto;margin:8px 0 14px}
    table{border-collapse:collapse;font-size:12.5px} th,td{border-bottom:1px solid #eee;padding:4px 10px;text-align:left;white-space:nowrap}
    th{background:#fafafa} img.fig{max-width:100%;border:1px solid #eee;border-radius:6px;margin:8px 0}
    pre{font-size:12px;max-height:420px;overflow:auto} .cap{font-weight:600;margin-top:10px}
    .stepbox{max-height:640px;overflow-y:auto}
  "))),
  h2(class = "title", "R / Bioinformatics - Final Project Dashboard"),
  div(class = "sub", "Interactive runner for the 24-stage gene expression analysis pipeline"),
  uiOutput("kpis"),
  fluidRow(
    column(3,
      div(class = "card",
        h5("1) Data"),
        radioButtons("src", NULL, c("Demo data" = "demo", "Upload my data" = "upload")),
        conditionalPanel("input.src == 'upload'",
          fileInput("counts", "counts.csv (first column = gene)", accept = ".csv"),
          fileInput("meta", "metadata.csv", accept = ".csv")),
        textInput("sample_col", "Sample column in metadata", base_cfg$sample_col),
        textInput("group_col", "Group column in metadata", base_cfg$group_col),
        fluidRow(column(6, textInput("ctrl", "Control group", base_cfg$control_level)),
                 column(6, textInput("case", "Case group", base_cfg$case_level))),
        textInput("gene", "Gene of interest", base_cfg$gene_of_interest),
        h5("2) Statistics"),
        selectInput("test", "Test", c("Welch t-test" = "t", "Wilcoxon" = "wilcox"), base_cfg$test),
        fluidRow(column(6, numericInput("cpm", "Min CPM", base_cfg$cpm_min, min = 0, step = 0.5)),
                 column(6, numericInput("topn", "Heatmap genes", base_cfg$top_n_heatmap, min = 5, max = 100))),
        fluidRow(column(6, numericInput("fdr", "FDR cutoff", base_cfg$fdr_cutoff, min = 0.001, max = 1, step = 0.01)),
                 column(6, numericInput("lfc", "|log2FC|", base_cfg$lfc_cutoff, min = 0, step = 0.25))),
        actionButton("run", "Run full pipeline", class = "btn-primary", width = "100%")),
      div(class = "card side stepbox", h5("Stage navigator"),
          radioButtons("step", NULL, choices = setNames(sprintf("%02d", 1:24),
                                                         sprintf("%02d  %s", 1:24, STEP_TITLES)))),
      div(class = "card",
          downloadButton("dl_report", "Markdown report", width = "100%"), tags$br(), tags$br(),
          downloadButton("dl_zip", "All outputs (ZIP)", width = "100%"))),
    column(9, uiOutput("content"))))

server <- function(input, output, session) {
  rv <- reactiveValues(ctx = NULL, stamp = 0)

  observeEvent(input$run, {
    c2 <- base_cfg
    if (input$src == "upload") {
      if (is.null(input$counts) || is.null(input$meta)) {
        showNotification("Please upload both files first.", type = "error"); return()
      }
      c2$counts_file <- input$counts$datapath; c2$metadata_file <- input$meta$datapath
    }
    c2$sample_col <- input$sample_col; c2$group_col <- input$group_col
    c2$control_level <- input$ctrl; c2$case_level <- input$case
    c2$gene_of_interest <- input$gene; c2$test <- input$test
    c2$cpm_min <- input$cpm; c2$top_n_heatmap <- input$topn
    c2$fdr_cutoff <- input$fdr; c2$lfc_cutoff <- input$lfc
    ctx <- NULL
    withProgress(message = "Running pipeline...", value = 0, {
      ctx <- run_pipeline(c2, progress = function(i, t)
        setProgress(i / 24, detail = sprintf("%02d  %s", i, t)))
    })
    rv$ctx <- ctx; rv$stamp <- as.numeric(Sys.time())
    ok <- vapply(1:24, function(i) identical(ctx$status[i][[1]], "OK"), logical(1))
    lab <- sprintf("%s %02d  %s", ifelse(ok, "OK", "--"), 1:24, STEP_TITLES)
    updateRadioButtons(session, "step",
                       choices = setNames(sprintf("%02d", 1:24), lab),
                       selected = input$step)
    if (!is.null(ctx$failed_step))
      showNotification(paste("Error in stage", ctx$failed_step), type = "error")
  })

  output$kpis <- renderUI({
    ctx <- rv$ctx; if (is.null(ctx) || is.null(ctx$res)) return(NULL)
    r <- ctx$res; k <- function(v, l) div(class = "kpi", div(class = "v", v), div(class = "l", l))
    g <- ctx$cfg$gene_of_interest
    gr <- if ("padj" %in% names(r) && g %in% r$gene) r[r$gene == g, ] else NULL
    div(class = "kpis",
      k(ncol(ctx$counts), "Samples"),
      k(nrow(ctx$counts_f), "Genes after filter"),
      if ("status" %in% names(r)) k(sum(r$status == "Up"), "Up genes"),
      if ("status" %in% names(r)) k(sum(r$status == "Down"), "Down genes"),
      if (!is.null(gr)) k(round(gr$log2FC, 2), paste0("log2FC ", g)),
      if (!is.null(gr)) k(formatC(gr$padj, digits = 2, format = "e"), paste0("FDR ", g)))
  })

  output$content <- renderUI({
    ctx <- rv$ctx
    if (is.null(ctx)) return(div(class = "card txt",
      h4("Get started"),
      p("Choose data and settings in the left panel and click 'Run full pipeline'. You can also test immediately with the demo data."),
      p("After running, open any stage from the Stage navigator to see its text, tables, figures, and R code.")))
    s <- ctx$sections[[input$step]]
    if (is.null(s)) return(div(class = "card txt",
      "This stage was not executed (the pipeline stopped before it)."))
    code <- step_code(s$n)
    div(class = "card",
      h3(sprintf("%02d - %s", s$n, s$title)),
      text_block(s$text),
      lapply(s$tables, function(tb) tagList(div(class = "cap", tb$caption),
                                            df_html(head(tb$df, 40)))),
      lapply(s$figs, function(f) tags$img(class = "fig",
                                          src = sprintf("outfiles/%s?v=%s", f, rv$stamp))),
      if (!is.null(code)) tags$details(tags$summary("R code for this stage"),
                                       tags$pre(tags$code(paste(code, collapse = "\n")))))
  })

  output$dl_report <- downloadHandler("report.md", function(file) {
    req(rv$ctx); file.copy(file.path(rv$ctx$outdir, "report.md"), file)
  })
  output$dl_zip <- downloadHandler("bioinfo_outputs.zip", function(file) {
    req(rv$ctx); old <- setwd(dirname(rv$ctx$outdir)); on.exit(setwd(old))
    utils::zip(file, files = basename(rv$ctx$outdir), flags = "-r9Xq")
  })
}

shinyApp(ui, server)
