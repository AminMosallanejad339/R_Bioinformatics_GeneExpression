path <- "R/steps.R"
src <- readLines(path, encoding = "UTF-8")

start <- grep("^step20\\s*<-\\s*function", src)
end <- grep("^step21\\s*<-\\s*function", src)

if (length(start) != 1 || length(end) != 1 || end <= start) {
  stop("Could not locate step20 boundaries.")
}

new_fun <- c(
'step20 <- function(ctx) {',
'  cfg <- ctx$cfg',
'  long <- ctx$long',
'',
'  required_cfg <- c("gene_of_interest", "top_n_layered", "seed")',
'  if (!all(required_cfg %in% names(cfg))) stop("Missing step20 configuration.")',
'',
'  if (is.null(long) || !is.data.frame(long) || nrow(long) == 0) stop("ctx$long must be a non-empty data frame.")',
'  required_cols <- c("gene", "sample", "group", "logcpm")',
'  if (!all(required_cols %in% names(long))) stop("ctx$long is missing required columns.")',
'',
'  if (!is.numeric(long$logcpm) || any(!is.finite(long$logcpm))) stop("logcpm must contain only finite numeric values.")',
'  if (anyNA(long$gene) || anyNA(long$sample) || anyNA(long$group)) stop("Gene, sample, and group values cannot be missing.")',
'',
'  top_n <- cfg$top_n_layered',
'  if (length(top_n) != 1 || !is.numeric(top_n) || !is.finite(top_n) || top_n < 1 || top_n != as.integer(top_n)) stop("top_n_layered must be a positive integer.")',
'  if (length(cfg$seed) != 1 || !is.numeric(cfg$seed) || !is.finite(cfg$seed)) stop("seed must be one finite numeric value.")',
'',
'  if (is.null(ctx$res) || !is.data.frame(ctx$res) || !"gene" %in% names(ctx$res)) stop("ctx$res must contain a gene column.")',
'  if (is.null(ctx$heat_genes) || length(ctx$heat_genes) < 1 || anyNA(ctx$heat_genes)) stop("ctx$heat_genes must contain valid genes.")',
'',
'  heat_genes <- unique(as.character(ctx$heat_genes))',
'  available <- unique(as.character(long$gene))',
'  if (!all(heat_genes %in% available)) stop("Some heat_genes are absent from ctx$long.")',
'',
'  ranked <- as.character(ctx$res$gene)',
'  ranked <- ranked[!is.na(ranked) & ranked %in% heat_genes]',
'  genes <- head(unique(ranked), as.integer(top_n))',
'',
'  goi <- as.character(cfg$gene_of_interest)',
'  if (length(goi) == 1 && !is.na(goi) && nzchar(goi) && goi %in% heat_genes && !goi %in% genes) {',
'    if (length(genes) == 0) genes <- goi else genes[length(genes)] <- goi',
'  }',
'',
'  genes <- unique(genes)',
'  if (length(genes) == 0) stop("No ranked genes are available for the layered plot.")',
'',
'  d <- long[as.character(long$gene) %in% genes, , drop = FALSE]',
'  d <- d[is.finite(d$logcpm), , drop = FALSE]',
'  if (nrow(d) == 0) stop("No finite expression values remain for selected genes.")',
'  if (!setequal(unique(as.character(d$gene)), genes)) stop("Some selected genes have no plottable expression values.")',
'',
'  d$gene <- factor(as.character(d$gene), levels = genes)',
'  d$group <- factor(as.character(d$group))',
'  if (nlevels(droplevels(d$group)) < 2) stop("At least two groups are required for the layered plot.")',
'',
'  sample_group <- unique(d[, c("sample", "group")])',
'  if (anyDuplicated(sample_group$sample)) stop("A sample maps to multiple groups.")',
'',
'  set.seed(as.integer(cfg$seed))',
'  p <- ggplot2::ggplot(d, ggplot2::aes(x = group, y = logcpm, colour = group, fill = group)) +',
'    ggplot2::geom_boxplot(alpha = 0.15, outlier.shape = NA, width = 0.5, linewidth = 0.4) +',
'    ggplot2::geom_jitter(width = 0.1, size = 1.8, alpha = 0.9) +',
'    ggplot2::stat_summary(fun = mean, geom = "point", shape = 23, size = 3, colour = "#191919", fill = "white") +',
'    ggplot2::facet_wrap(~gene, scales = "free_y") +',
'    ggplot2::scale_colour_manual(values = group_colors(cfg), name = NULL) +',
'    ggplot2::scale_fill_manual(values = group_colors(cfg), guide = "none") +',
'    ggplot2::labs(title = "Top genes: layered view", subtitle = "box + samples + mean (diamond)", x = NULL, y = "log2(CPM + 1)") +',
'    theme_bio() + ggplot2::theme(axis.text.x = ggplot2::element_blank(), strip.text = ggplot2::element_text(face = "bold"))',
'',
'  f <- register_plot(ctx, "20_layered", p, 8, 5.5)',
'  add_section(ctx, 20, "Layered plot construction",',
'    paste0("Layers: box + sample points + mean diamond. Genes: ", paste(genes, collapse = ", "), "."),',
'    figs = f)',
'}'
)

out <- c(src[seq_len(start - 1)], new_fun, src[end:length(src)])
writeLines(out, path, useBytes = TRUE)

parse(path)
cat("PASS: step20 syntax check\n")

env <- new.env(parent = globalenv())
env$theme_bio <- function() ggplot2::theme_minimal()
env$group_colors <- function(cfg) c(Control = "#2878B5", Case = "#D1495B")
env$register_plot <- function(ctx, name, p, w, h) {
  if (!inherits(p, "ggplot")) stop("Plot registration received invalid plot.")
  ctx$plots[[name]] <- list(plot = p, w = w, h = h)
  paste0(name, ".png")
}
env$add_section <- function(ctx, ...) ctx
sys.source(path, envir = env)

make_ctx <- function() {
  genes <- c("g1", "g2", "g3")
  samples <- paste0("s", 1:6)
  long <- expand.grid(gene = genes, sample = samples, stringsAsFactors = FALSE)
  long$group <- ifelse(long$sample %in% samples[1:3], "Control", "Case")
  long$logcpm <- seq_len(nrow(long)) / 10
  ctx <- new.env(parent = emptyenv())
  ctx$cfg <- list(gene_of_interest = "g3", top_n_layered = 2, seed = 42)
  ctx$long <- long
  ctx$res <- data.frame(gene = genes, padj = c(.001, .01, .02))
  ctx$heat_genes <- genes
  ctx$plots <- list()
  ctx$sections <- list()
  ctx$figdir <- tempdir()
  ctx
}

ctx <- make_ctx()
out <- env$step20(ctx)
stopifnot("20_layered" %in% names(out$plots), inherits(out$plots[["20_layered"]]$plot, "ggplot"))
cat("PASS: valid layered plot and registration\n")

bad <- make_ctx()
bad$long$logcpm[1] <- Inf
err <- try(env$step20(bad), silent = TRUE)
stopifnot(inherits(err, "try-error"))
cat("PASS: non-finite expression rejection\n")

bad <- make_ctx()
bad$long$group[1] <- NA
err <- try(env$step20(bad), silent = TRUE)
stopifnot(inherits(err, "try-error"))
cat("PASS: missing group rejection\n")

bad <- make_ctx()
bad$cfg$top_n_layered <- 0
err <- try(env$step20(bad), silent = TRUE)
stopifnot(inherits(err, "try-error"))
cat("PASS: invalid top_n rejection\n")

bad <- make_ctx()
bad$res$gene <- "unknown"
bad$cfg$gene_of_interest <- ""
err <- try(env$step20(bad), silent = TRUE)
stopifnot(inherits(err, "try-error"))
cat("PASS: no available genes rejection\n")

bad <- make_ctx()
bad$long$group[bad$long$sample == "s6"] <- "Control"
bad$long$group[bad$long$sample == "s5"] <- "Control"
bad$long$group[bad$long$sample == "s4"] <- "Control"
err <- try(env$step20(bad), silent = TRUE)
stopifnot(inherits(err, "try-error"))
cat("PASS: single group rejection\n")

cat("ALL STEP20 TESTS PASSED\n")