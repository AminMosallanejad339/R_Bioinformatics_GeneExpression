path <- "R/steps.R"
src <- readLines(path, encoding = "UTF-8", warn = FALSE)

start <- grep("^step16\\s*<-\\s*function", src)
end <- grep("^step17\\s*<-\\s*function", src)

if (length(start) != 1 || length(end) != 1 || end <= start) {
  stop("Could not uniquely locate step16 boundaries.")
}

new_function <- c(
'step16 <- function(ctx) {',
'  cfg <- ctx$cfg',
'  res <- ctx$res',
'',
'  required <- c("gene", "log2FC", "p_value", "padj", "status")',
'  missing_cols <- setdiff(required, names(res))',
'  if (length(missing_cols)) {',
'    stop("step16: missing columns: ", paste(missing_cols, collapse = ", "))',
'  }',
'  if (!is.numeric(res$log2FC) || !is.numeric(res$p_value) || !is.numeric(res$padj)) {',
'    stop("step16: log2FC, p_value and padj must be numeric.")',
'  }',
'  if (length(cfg$fdr_cutoff) != 1L || !is.finite(cfg$fdr_cutoff) ||',
'      cfg$fdr_cutoff <= 0 || cfg$fdr_cutoff >= 1) {',
'    stop("step16: fdr_cutoff must be between 0 and 1.")',
'  }',
'  if (length(cfg$lfc_cutoff) != 1L || !is.finite(cfg$lfc_cutoff) || cfg$lfc_cutoff < 0) {',
'    stop("step16: lfc_cutoff must be a non-negative finite number.")',
'  }',
'  if (any(!is.na(res$p_value) & (res$p_value < 0 | res$p_value > 1))) {',
'    stop("step16: p-values must be between 0 and 1.")',
'  }',
'  if (any(!is.na(res$padj) & (res$padj < 0 | res$padj > 1))) {',
'    stop("step16: adjusted p-values must be between 0 and 1.")',
'  }',
'  if (any(!is.na(res$status) & !res$status %in% c("Up", "Down", "NS"))) {',
'    stop("step16: status contains unsupported values.")',
'  }',
'',
'  d <- res[is.finite(res$log2FC) & is.finite(res$p_value), , drop = FALSE]',
'  if (nrow(d) == 0L) {',
'    stop("step16: no rows with finite log2FC and p_value are available.")',
'  }',
'',
'  d$plot_p <- pmax(d$p_value, .Machine$double.xmin)',
'  d$plot_status <- factor(d$status, levels = c("Up", "Down", "NS"))',
'  cols <- c(Up = "#d62728", Down = "#1f77b4", NS = "#b5b5b5")',
'',
'  label_data <- d[!is.na(d$padj), , drop = FALSE]',
'  label_data <- label_data[order(label_data$padj, label_data$p_value), , drop = FALSE]',
'  top10 <- utils::head(label_data, 10)',
'',
'  p <- ggplot2::ggplot(d, ggplot2::aes(x = log2FC, y = -log10(plot_p), colour = plot_status)) +',
'    ggplot2::geom_point(size = 1.1, alpha = 0.75, na.rm = TRUE) +',
'    ggplot2::geom_vline(xintercept = c(-cfg$lfc_cutoff, cfg$lfc_cutoff),',
'      linetype = "dashed", colour = "#777777", linewidth = 0.3) +',
'    ggplot2::geom_hline(yintercept = -log10(cfg$fdr_cutoff),',
'      linetype = "dotted", colour = "#777777", linewidth = 0.3) +',
'    ggplot2::scale_colour_manual(values = cols, name = NULL, drop = FALSE) +',
'    ggplot2::labs(title = "Volcano plot",',
'      subtitle = paste0("FDR < ", cfg$fdr_cutoff,',
'        " and |log2FC| >= ", cfg$lfc_cutoff),',
'      x = "log2 fold change", y = "-log10(p-value)") + theme_bio()',
'',
'  if (requireNamespace("ggrepel", quietly = TRUE) && nrow(top10) > 0L) {',
'    p <- p + ggrepel::geom_text_repel(data = top10,',
'      ggplot2::aes(x = log2FC, y = -log10(plot_p), label = gene),',
'      size = 3, max.overlaps = 20, show.legend = FALSE)',
'  }',
'',
'  f <- register_plot(ctx, "16_volcano", p, 7, 5)',
'  add_section(ctx, 16, "Multiple testing correction",',
'    c("Benjamini-Hochberg (FDR) correction was applied.",',
'      "Top 10 genes by FDR are labeled; horizontal line marks the FDR cutoff."),',
'    figs = f)',
'  invisible(ctx)',
'}',
''
)

updated <- c(src[seq_len(start - 1)], new_function, src[end:length(src)])
writeLines(updated, path, useBytes = TRUE)

parse(path)
cat("PASS: step16 syntax check\n")

env <- new.env(parent = globalenv())
sys.source(path, envir = env)
env$theme_bio <- function() ggplot2::theme_minimal()
env$register_plot <- function(ctx, name, plot, width, height) {
  ctx$registered <- list(name = name, plot = plot, width = width, height = height)
  "plot16"
}
env$add_section <- function(ctx, ...) {
  ctx$section_added <- TRUE
  invisible(NULL)
}

make_ctx <- function() {
  ctx <- new.env()
  ctx$cfg <- list(fdr_cutoff = 0.05, lfc_cutoff = 1)
  ctx$res <- data.frame(
    gene = paste0("g", 1:6),
    log2FC = c(2, -2, 0.5, NA, 1.5, -1.5),
    p_value = c(0, 0.001, 0.5, 0.02, NA, 0.03),
    padj = c(0.001, 0.002, 0.6, NA, 0.01, 0.03),
    status = c("Up", "Down", "NS", "NS", "Up", "Down")
  )
  ctx
}

valid <- make_ctx()
env$step16(valid)
stopifnot(
  identical(valid$registered$name, "16_volcano"),
  inherits(valid$registered$plot, "ggplot"),
  isTRUE(valid$section_added)
)
cat("PASS: valid volcano plot and zero p-value handling\n")

bad <- make_ctx()
bad$res$p_value[1] <- 1.2
err <- tryCatch({ env$step16(bad); FALSE }, error = function(e) TRUE)
stopifnot(err)
cat("PASS: invalid p-value rejection\n")

bad_status <- make_ctx()
bad_status$res$status[1] <- "Unknown"
err <- tryCatch({ env$step16(bad_status); FALSE }, error = function(e) TRUE)
stopifnot(err)
cat("PASS: invalid status rejection\n")

empty <- make_ctx()
empty$res$log2FC <- NA_real_
err <- tryCatch({ env$step16(empty); FALSE }, error = function(e) TRUE)
stopifnot(err)
cat("PASS: no plottable rows rejection\n")
