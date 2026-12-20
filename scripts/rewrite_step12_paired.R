path <- "R/steps.R"
src <- paste(readLines(path, encoding = "UTF-8", warn = FALSE),
             collapse = "\n")

new_step <- '
#### STEP 12 ####
step12 <- function(ctx) {
  cfg <- ctx$cfg

  if (!identical(cfg$de_method, "deseq2")) {
    w <- welch_rows(ctx$logcpm, ctx$is_case)
    res <- data.frame(
      gene = rownames(ctx$logcpm),
      mean_ctrl = rowMeans(ctx$logcpm[, !ctx$is_case, drop = FALSE]),
      mean_case = rowMeans(ctx$logcpm[, ctx$is_case, drop = FALSE]),
      statistic = w$stat,
      p_value = w$p,
      stringsAsFactors = FALSE
    )
    res$log2FC <- res$mean_case - res$mean_ctrl
    res$padj <- p.adjust(res$p_value, method = "BH")
    ctx$res <- res
    add_section(ctx, 12, "Differential expression setup (Welch t-test)",
      c("Per-gene Welch t-test was applied to log2(CPM+1) values.",
        "This fallback is intended for teaching; DESeq2 is recommended for raw RNA-seq counts."),
      tables = list(list(caption = "Top 10 genes by p-value (raw)",
        df = head(res[order(res$p_value), ], 10))))
    return(invisible())
  }

  if (!requireNamespace("DESeq2", quietly = TRUE))
    stop("DESeq2 is not installed; run install_packages.R")

  counts <- ctx$counts_f
  if (is.null(counts) || !is.matrix(counts) || !is.numeric(counts))
    stop("Filtered raw count matrix is missing or invalid.")
  if (anyNA(counts) || any(!is.finite(counts)) ||
      any(counts < 0) || any(counts != round(counts)))
    stop("DESeq2 requires finite, non-negative integer raw counts.")
  if (nrow(counts) < 2 || ncol(counts) < 4)
    stop("Insufficient genes or samples for differential expression.")

  if (is.null(rownames(counts)) || anyDuplicated(rownames(counts)))
    stop("Count matrix must have unique gene identifiers.")
  if (is.null(colnames(counts)) || anyDuplicated(colnames(counts)))
    stop("Count matrix must have unique sample identifiers.")

  meta <- ctx$meta
  if (is.null(meta) || !all(c("sample", "group") %in% names(meta)))
    stop("Sample metadata must contain sample and group columns.")

  idx <- match(colnames(counts), meta$sample)
  if (anyNA(idx))
    stop("Count matrix samples do not match metadata samples.")
  meta <- meta[idx, , drop = FALSE]

  group <- factor(as.character(meta$group),
                  levels = c(cfg$control_level, cfg$case_level))
  if (anyNA(group) || any(table(group) < 2))
    stop("Both comparison groups must contain at least two samples.")

  paired <- !is.null(cfg$patient_col) &&
    length(cfg$patient_col) == 1 &&
    nzchar(as.character(cfg$patient_col)) &&
    "patient" %in% names(meta)

  if (paired) {
    patient <- trimws(as.character(meta$patient))
    if (anyNA(patient) || any(!nzchar(patient)))
      stop("Patient identifiers contain missing or empty values.")

    pair_table <- table(
      patient,
      factor(as.character(group),
             levels = c(cfg$control_level, cfg$case_level))
    )
    if (ncol(pair_table) != 2 || any(pair_table != 1))
      stop("Paired DESeq2 requires exactly one sample from each group per patient.")

    col_df <- data.frame(
      patient = factor(patient),
      group = group,
      row.names = meta$sample
    )
    design_formula <- ~ patient + group
    design_label <- "~ patient + group (paired)"
  } else {
    col_df <- data.frame(
      group = group,
      row.names = meta$sample
    )
    design_formula <- ~ group
    design_label <- "~ group (unpaired)"
  }

  if (!identical(rownames(col_df), colnames(counts)))
    stop("DESeq2 metadata order does not match count matrix columns.")

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = round(counts),
    colData = col_df,
    design = design_formula
  )

  dds <- DESeq2::DESeq(dds, quiet = TRUE)

  res <- DESeq2::results(
    dds,
    contrast = c("group", cfg$case_level, cfg$control_level)
  )

  df <- as.data.frame(res)
  df$gene <- rownames(df)
  names(df)[names(df) == "log2FoldChange"] <- "log2FC"
  names(df)[names(df) == "stat"] <- "statistic"
  names(df)[names(df) == "pvalue"] <- "p_value"

  df <- df[, c(
    "gene", "baseMean", "log2FC", "lfcSE",
    "statistic", "p_value", "padj"
  )]

  if (!all(df$gene %in% rownames(ctx$logcpm)))
    stop("DESeq2 result genes do not match normalized expression matrix.")

  df$mean_ctrl <- rowMeans(
    ctx$logcpm[df$gene, !ctx$is_case, drop = FALSE]
  )
  df$mean_case <- rowMeans(
    ctx$logcpm[df$gene, ctx$is_case, drop = FALSE]
  )

  ctx$res <- df
  ctx$dds <- dds
  ctx$de_design <- design_label

  add_section(ctx, 12, "Differential expression setup (DESeq2)",
    c(
      paste0("Counts were modeled with DESeq2 using design `",
             design_label, "`."),
      "DESeq2 estimates size factors and dispersions and fits a negative binomial generalized linear model.",
      paste0("The reported contrast is ", cfg$case_level,
             " versus ", cfg$control_level, "."),
      "Differential expression results are stored in ctx$res and used downstream."
    ),
    tables = list(list(caption = "Top 10 genes by p-value (raw)",
      df = head(df[order(df$p_value), ], 10)))
  )
  invisible()
}
'

pattern <- "(?s)#### STEP 12 ####\\s*step12 <- function\\(ctx\\) \\{.*?(?=#### STEP 13 ####)"
if (!grepl(pattern, src, perl = TRUE))
  stop("Could not locate complete STEP 12 function.")

updated <- sub(pattern, paste0(new_step, "\n\n"), src, perl = TRUE)
if (identical(updated, src))
  stop("STEP 12 replacement did not modify the file.")

writeLines(enc2utf8(updated), path, useBytes = TRUE)

parsed <- parse(path, encoding = "UTF-8")
step_expr <- NULL
for (e in parsed) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      identical(e[[2]], as.name("step12"))) {
    step_expr <- e
    break
  }
}
if (is.null(step_expr)) stop("step12 not found after rewrite.")

test_env <- new.env(parent = globalenv())
test_env$add_section <- function(ctx, ...) invisible(NULL)
eval(step_expr, envir = test_env)

make_test_ctx <- function(paired = TRUE) {
  set.seed(2026)
  n_patient <- 6
  n_gene <- 300
  patient <- paste0("P", seq_len(n_patient))
  samples <- c(paste0("N", seq_len(n_patient)),
               paste0("T", seq_len(n_patient)))

  base <- matrix(
    rnbinom(n_gene * n_patient, mu = 100, size = 10),
    nrow = n_gene
  )
  tumor <- matrix(
    rnbinom(n_gene * n_patient, mu = 100, size = 10),
    nrow = n_gene
  )
  tumor[1:30, ] <- matrix(
    rnbinom(30 * n_patient, mu = 250, size = 10),
    nrow = 30
  )

  counts <- cbind(base, tumor)
  rownames(counts) <- paste0("ENSG", seq_len(n_gene))
  colnames(counts) <- samples

  meta <- data.frame(
    sample = samples,
    group = factor(
      c(rep("Normal", n_patient), rep("Tumor", n_patient)),
      levels = c("Normal", "Tumor")
    ),
    stringsAsFactors = FALSE
  )

  if (paired) {
    meta$patient <- rep(patient, 2)
  }

  logcpm <- log2(sweep(counts, 2, colSums(counts), "/") * 1e6 + 1)

  cfg <- list(
    de_method = "deseq2",
    control_level = "Normal",
    case_level = "Tumor"
  )
  if (paired) cfg$patient_col <- "patient"

  list(
    cfg = cfg,
    counts_f = counts,
    logcpm = logcpm,
    meta = meta,
    group = meta$group,
    is_case = meta$group == "Tumor"
  )
}

# Test 1: paired model
ctx_paired <- make_test_ctx(TRUE)
test_env$step12(ctx_paired)
stopifnot(
  nrow(ctx_paired$res) == 300,
  identical(ctx_paired$de_design, "~ patient + group (paired)"),
  all(c("gene", "log2FC", "p_value", "padj") %in% names(ctx_paired$res)),
  identical(as.character(DESeq2::design(ctx_paired$dds)),
            "~patient + group")
)

# Test 2: unpaired Demo model
ctx_unpaired <- make_test_ctx(FALSE)
test_env$step12(ctx_unpaired)
stopifnot(
  nrow(ctx_unpaired$res) == 300,
  identical(ctx_unpaired$de_design, "~ group (unpaired)"),
  identical(as.character(DESeq2::design(ctx_unpaired$dds)), "~group")
)

cat("PASS: R syntax check\n")
cat("PASS: paired DESeq2 model (~ patient + group)\n")
cat("PASS: unpaired DESeq2 model (~ group)\n")
cat("PASS: DE result schema compatibility\n")
