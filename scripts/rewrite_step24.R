path <- "R/steps.R"
src <- readLines(path, encoding = "UTF-8")

start <- grep("^step24\\s*<-\\s*function", src)
if (length(start) != 1) stop("Could not locate step24.")

new_fun <- c(
'step24 <- function(ctx) {',
'  cfg <- ctx$cfg',
'  res <- ctx$res',
'  checks <- data.frame(check = character(), status = character(),',
'                       stringsAsFactors = FALSE)',
'',
'  add <- function(name, ok) {',
'    checks[nrow(checks) + 1, ] <<- list(',
'      check = name, status = if (isTRUE(ok)) "PASS" else "FAIL"',
'    )',
'  }',
'',
'  safe_check <- function(expr) {',
'    tryCatch(isTRUE(force(expr)), error = function(e) FALSE)',
'  }',
'',
'  status_values <- tryCatch(unlist(ctx$status, use.names = FALSE),',
'                            error = function(e) character())',
'  add("Stages 1-22 completed without error",',
'      length(status_values) >= 22 && all(status_values[1:22] == "OK"))',
'',
'  sample_ok <- safe_check(',
'    is.matrix(ctx$logcpm) && !is.null(ctx$meta$sample) &&',
'    identical(colnames(ctx$logcpm), as.character(ctx$meta$sample))',
'  )',
'  add("Sample order matches between matrix and metadata", sample_ok)',
'',
'  expression_ok <- safe_check(',
'    is.matrix(ctx$logcpm) && is.numeric(ctx$logcpm) &&',
'    length(ctx$logcpm) > 0 && all(is.finite(ctx$logcpm))',
'  )',
'  add("log2CPM contains no NA/Inf", expression_ok)',
'',
'  library_ok <- safe_check(',
'    is.numeric(ctx$libs) && length(ctx$libs) > 0 &&',
'    all(is.finite(ctx$libs)) && all(ctx$libs > 0)',
'  )',
'  add("Library sizes are positive", library_ok)',
'',
'  p_ok <- safe_check(',
'    is.data.frame(res) && "p_value" %in% names(res) &&',
'    is.numeric(res$p_value) && nrow(res) > 0 &&',
'    all(is.finite(res$p_value)) &&',
'    all(res$p_value >= 0 & res$p_value <= 1)',
'  )',
'  add("p-values are finite and in [0, 1]", p_ok)',
'',
'  fdr_ok <- safe_check(',
'    is.data.frame(res) && all(c("p_value", "padj") %in% names(res)) &&',
'    is.numeric(res$p_value) && is.numeric(res$padj) &&',
'    all(is.finite(res$p_value)) && all(is.finite(res$padj)) &&',
'    all(res$padj >= res$p_value - 1e-12) &&',
'    all(res$padj >= 0 & res$padj <= 1)',
'  )',
'  add("Adjusted p-values are valid and >= raw p-values", fdr_ok)',
'',
'  figs_ok <- safe_check(',
'    is.list(ctx$plots) && length(ctx$plots) > 0 &&',
'    !is.null(names(ctx$plots)) && all(nzchar(names(ctx$plots))) &&',
'    all(file.exists(file.path(ctx$figdir, paste0(names(ctx$plots), ".png")))',
'    )',
'  )',
'  add("All registered figures exist on disk", figs_ok)',
'',
'  tables_ok <- safe_check(',
'    is.data.frame(ctx$files_written) && "file" %in% names(ctx$files_written) &&',
'    nrow(ctx$files_written) > 0 &&',
'    all(!is.na(ctx$files_written$file)) &&',
'    all(nzchar(as.character(ctx$files_written$file))) &&',
'    all(file.exists(file.path(ctx$tabdir, ctx$files_written$file)))',
'  )',
'  add("All exported tables exist on disk", tables_ok)',
'',
'  ctx$checks <- checks',
'',
'  n_up <- if (is.data.frame(res) && "status" %in% names(res))',
'    sum(res$status == "Up", na.rm = TRUE) else NA_integer_',
'  n_dn <- if (is.data.frame(res) && "status" %in% names(res))',
'    sum(res$status == "Down", na.rm = TRUE) else NA_integer_',
'',
'  n_initial <- if (is.matrix(ctx$counts) || is.data.frame(ctx$counts))',
'    nrow(ctx$counts) else NA_integer_',
'  n_tested <- if (is.matrix(ctx$counts_f) || is.data.frame(ctx$counts_f))',
'    nrow(ctx$counts_f) else NA_integer_',
'',
'  case_level <- if (!is.null(cfg$case_level)) as.character(cfg$case_level) else "case"',
'  control_level <- if (!is.null(cfg$control_level)) as.character(cfg$control_level) else "control"',
'  fdr_cutoff <- if (is.numeric(cfg$fdr_cutoff) && length(cfg$fdr_cutoff) == 1)',
'    cfg$fdr_cutoff else NA_real_',
'  lfc_cutoff <- if (is.numeric(cfg$lfc_cutoff) && length(cfg$lfc_cutoff) == 1)',
'    cfg$lfc_cutoff else NA_real_',
'',
'  concl <- paste0(',
'    "Of **", n_initial, "** initial genes, **", n_tested,',
'    "** were tested; **", n_up, "** up and **", n_dn,',
'    "** down in `", case_level, "` vs `", control_level,',
'    "` (FDR < ", fdr_cutoff, ", |log2FC| >= ", lfc_cutoff, ")."',
'  )',
'',
'  g <- cfg$gene_of_interest',
'  if (!is.null(g) && length(g) == 1 && !is.na(g) && nzchar(as.character(g)) &&',
'      is.data.frame(res) && all(c("gene", "log2FC", "p_value", "padj") %in% names(res))) {',
'    hit <- which(as.character(res$gene) == as.character(g))',
'    if (length(hit) == 1) {',
'      r <- res[hit, , drop = FALSE]',
'      fmt <- if (exists("fmt_p", mode = "function", inherits = TRUE)) fmt_p else function(x) format(x, scientific = TRUE, digits = 3)',
'      concl <- c(concl, paste0("Gene **", g, "**: log2FC = ",',
'        if (is.finite(r$log2FC)) round(r$log2FC, 2) else "NA",',
'        ", p = ", fmt(r$p_value), ", FDR = ", fmt(r$padj), "."))',
'      ctx$kpi_goi <- r',
'    } else {',
'      concl <- c(concl, paste0("Gene **", g, "** was not found uniquely in the differential-expression results."))',
'    }',
'  }',
'',
'  add_section(ctx, 24, "Final validation and conclusion", concl,',
'    tables = list(list(caption = "Final checklist", df = checks)))',
'',
'  if (any(checks$status == "FAIL")) {',
'    warning("Some final checks failed.", call. = FALSE)',
'  }',
'  invisible(ctx)',
'}'
)

backup <- paste0(path, ".backup_step24_", format(Sys.time(), "%Y%m%d_%H%M%S"))
file.copy(path, backup, overwrite = FALSE)

out <- c(src[seq_len(start - 1)], new_fun)
writeLines(out, path, useBytes = TRUE)
parse(path)
cat("PASS: step24 syntax check\n")

env <- new.env(parent = globalenv())
env$add_section <- function(ctx, n, title, text = character(),
                            tables = list(), figs = character()) {
  ctx$sections[[length(ctx$sections) + 1]] <- list(
    n = n, title = title, text = text, tables = tables, figs = figs
  )
}
env$fmt_p <- function(x) format(x, scientific = TRUE, digits = 3)
sys.source(path, envir = env)

make_ctx <- function() {
  root <- tempfile("step24_")
  dir.create(root)
  dir.create(file.path(root, "fig"))
  dir.create(file.path(root, "tab"))

  ctx <- new.env(parent = emptyenv())
  ctx$cfg <- list(
    gene_of_interest = "GENE1",
    case_level = "Tumor",
    control_level = "Normal",
    fdr_cutoff = 0.05,
    lfc_cutoff = 1
  )
  ctx$status <- as.list(rep("OK", 22))
  ctx$logcpm <- matrix(1:12, nrow = 3,
    dimnames = list(paste0("g", 1:3), paste0("s", 1:4)))
  ctx$meta <- data.frame(sample = paste0("s", 1:4))
  ctx$libs <- rep(100, 4)
  ctx$res <- data.frame(
    gene = c("GENE1", "GENE2"),
    log2FC = c(2, -2),
    p_value = c(0.001, 0.01),
    padj = c(0.002, 0.02),
    status = c("Up", "Down")
  )
  ctx$counts <- matrix(1, nrow = 100, ncol = 4)
  ctx$counts_f <- matrix(1, nrow = 80, ncol = 4)
  ctx$figdir <- file.path(root, "fig")
  ctx$tabdir <- file.path(root, "tab")
  ctx$plots <- list(plotA = list())
  ctx$files_written <- data.frame(file = "table.csv")
  ctx$sections <- list()

  writeBin(as.raw(c(1, 2, 3)), file.path(ctx$figdir, "plotA.png"))
  write.csv(data.frame(x = 1), file.path(ctx$tabdir, "table.csv"),
            row.names = FALSE)
  ctx
}

ctx <- make_ctx()
env$step24(ctx)
stopifnot(nrow(ctx$checks) == 8)
stopifnot(all(ctx$checks$status == "PASS"))
stopifnot(!is.null(ctx$kpi_goi))
stopifnot(length(ctx$sections) == 1)
cat("PASS: valid complete dataset\n")

bad <- make_ctx()
bad$status <- as.list(rep("OK", 10))
env$step24(bad)
stopifnot(bad$checks$status[1] == "FAIL")
cat("PASS: incomplete stage status handled\n")

bad <- make_ctx()
bad$logcpm[1, 1] <- Inf
env$step24(bad)
stopifnot(bad$checks$status[3] == "FAIL")
cat("PASS: non-finite expression detection\n")

bad <- make_ctx()
bad$res$p_value[1] <- 1.5
env$step24(bad)
stopifnot(bad$checks$status[5] == "FAIL")
cat("PASS: invalid p-value detection\n")

bad <- make_ctx()
bad$res$padj[1] <- 0.0001
env$step24(bad)
stopifnot(bad$checks$status[6] == "FAIL")
cat("PASS: inconsistent adjusted p-value detection\n")

bad <- make_ctx()
unlink(file.path(bad$figdir, "plotA.png"))
env$step24(bad)
stopifnot(bad$checks$status[7] == "FAIL")
cat("PASS: missing figure detection\n")

bad <- make_ctx()
unlink(file.path(bad$tabdir, "table.csv"))
env$step24(bad)
stopifnot(bad$checks$status[8] == "FAIL")
cat("PASS: missing table detection\n")

bad <- make_ctx()
bad$res <- bad$res[FALSE, ]
env$step24(bad)
stopifnot(any(bad$checks$status == "FAIL"))
cat("PASS: empty DE results handled\n")

cat("ALL STEP24 TESTS PASSED\n")