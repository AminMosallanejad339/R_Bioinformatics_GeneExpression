library(ggplot2)
# ======================================================================
#  Shared helpers: section registry, plot registry, colors, themes,
#  markdown tables, p-value formatting, per-row Welch t-test.
# ======================================================================
COL_CASE <- "#d95f02"
COL_CTRL <- "#1b9e77"
COL_MID  <- "#f0f0f0"

group_colors <- function(cfg) {
  c(setNames(COL_CTRL, cfg$control_level),
    setNames(COL_CASE, cfg$case_level))
}

theme_bio <- function(base_size = 11) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "#eeeeee", linewidth = 0.3),
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 2),
      plot.subtitle = ggplot2::element_text(colour = "#555555"),
      axis.title = ggplot2::element_text(colour = "#333333"),
      strip.background = ggplot2::element_rect(fill = "#f5f5f5", colour = NA),
      strip.text = ggplot2::element_text(colour = "#333333")
    )
}

fmt_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 1e-300) return("< 1e-300")
  if (p < 0.001) return(formatC(p, format = "e", digits = 2))
  formatC(p, format = "f", digits = 3)
}

md_table <- function(df) {
  if (!nrow(df)) return("_(empty table)_")
  esc <- function(x) gsub("\\|", "\\\\|", as.character(x))
  fmt <- function(x) {
    if (is.numeric(x)) ifelse(is.na(x), "NA", formatC(x, digits = 4, format = "g"))
    else esc(x)
  }
  header <- paste0("| ", paste(names(df), collapse = " | "), " |")
  sep    <- paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|")
  rows   <- apply(df, 1, function(r) paste0("| ", paste(fmt(r), collapse = " | "), " |"))
  paste(c(header, sep, rows), collapse = "\n")
}

# Registry of sections (for report and Shiny)
add_section <- function(ctx, n, title, text = character(),
                        tables = list(), figs = character()) {
  ctx$sections[[length(ctx$sections) + 1]] <- list(
    n = n, title = title, text = text, tables = tables, figs = figs)
  invisible(NULL)
}

# Register a ggplot and save it as PNG; returns relative path
register_plot <- function(ctx, name, plot, w = 7, h = 5) {
  fn <- paste0(name, ".png")
  ggplot2::ggsave(file.path(ctx$figdir, fn), plot, width = w, height = h, dpi = 150, bg = "white")
  ctx$plots[[name]] <- list(plot = plot, w = w, h = h)
  fn
}

# Extract the R code block for stage n from R/steps.R
step_code <- function(n) {
  marker <- sprintf("#### STEP %02d ####", n)
  lines <- readLines("R/steps.R", encoding = "UTF-8", warn = FALSE)
  start <- which(lines == marker)
  if (!length(start)) return(NULL)
  start <- start[1] + 1
  end <- which(seq_along(lines) > start & grepl("^#### STEP", lines))
  end <- if (length(end)) end[1] - 1 else length(lines)
  lines[start:end]
}

# Vectorized Welch t-test per row
welch_rows <- function(mat, is_case) {
  a <- mat[, is_case, drop = FALSE]
  b <- mat[, !is_case, drop = FALSE]
  n1 <- ncol(a); n2 <- ncol(b)
  m1 <- rowMeans(a); m2 <- rowMeans(b)
  v1 <- apply(a, 1, stats::var); v2 <- apply(b, 1, stats::var)
  se2 <- v1 / n1 + v2 / n2
  tstat <- (m1 - m2) / sqrt(se2)
  df <- (se2^2) / ((v1 / n1)^2 / (n1 - 1) + (v2 / n2)^2 / (n2 - 1))
  p <- 2 * stats::pt(-abs(tstat), df)
  list(p = p, stat = tstat)
}