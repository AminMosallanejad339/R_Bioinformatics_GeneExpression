# =======================================================================
#  24 pipeline stages. Each stage operates on `ctx`.
#  The "#### STEP NN ####" markers are used to extract each stage code
#  into the report.
# =======================================================================

# ---- Safe helper for scalar string conversion -------------------------
.scalar_chr <- function(x) {
  if (is.null(x) || length(x) == 0) return("")
  as.character(x)[1]
}

# ---- Safe package version ---------------------------------------------
.pkg_ver <- function(p) {
  if (!requireNamespace(p, quietly = TRUE)) return("not installed")
  tryCatch(.scalar_chr(utils::packageVersion(p)), error = function(e) "unknown")
}

# ---- Safe session info writer -----------------------------------------
.write_session_info <- function(path) {
  txt <- tryCatch(
    paste(capture.output(sessionInfo()), collapse = "\n"),
    error = function(e) paste("sessionInfo() failed:", conditionMessage(e))
  )
  con <- file(path, open = "w", encoding = "UTF-8")
  on.exit(close(con), add = TRUE)
  writeLines(txt, con)
  invisible(TRUE)
}

#### STEP 01 ####
step01 <- function(ctx) {
  cfg <- ctx$cfg
  set.seed(cfg$seed)
  ctx$start <- Sys.time()
  info <- data.frame(
    item  = c("Project title", "R", "ggplot2", "DESeq2", "seed",
              "Gene of interest", "DE method"),
    value = c(
      .scalar_chr(cfg$project_title),
      .scalar_chr(R.version.string),
      .pkg_ver("ggplot2"),
      .pkg_ver("DESeq2"),
      .scalar_chr(cfg$seed),
      .scalar_chr(cfg$gene_of_interest),
      .scalar_chr(cfg$de_method)
    ),
    stringsAsFactors = FALSE)
  add_section(ctx, 1, "Final Gene Expression Analysis Project",
    c("This project is a complete, reproducible gene expression analysis: from raw count data to final conclusions.",
      "All settings live in `config.R`; change it and the whole pipeline runs on your data."),
    tables = list(list(caption = "Run metadata", df = info)))
}

#### STEP 02 ####
step02 <- function(ctx) {
  cfg <- ctx$cfg
  ctx$outdir <- cfg$out_dir
  ctx$figdir <- file.path(cfg$out_dir, "figures")
  ctx$tabdir <- file.path(cfg$out_dir, "tables")
  for (d in c(ctx$outdir, ctx$figdir, ctx$tabdir))
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  unlink(list.files(c(ctx$figdir, ctx$tabdir), full.names = TRUE))
  for (f in c(cfg$counts_file, cfg$metadata_file))
    if (!file.exists(f)) stop("Input file not found: ", f)
  .write_session_info(file.path(ctx$outdir, "session_info.txt"))
  add_section(ctx, 2, "Project path setup",
    c("Output folders were created and previous outputs removed. Input files were verified.",
      "R and package versions were saved to `outputs/session_info.txt`."),
    tables = list(list(caption = "Paths", df = data.frame(
      what = c("counts", "metadata", "figures", "tables"),
      path = c(cfg$counts_file, cfg$metadata_file, ctx$figdir, ctx$tabdir),
      stringsAsFactors = FALSE))))
}

#### STEP 03 ####
step03 <- function(ctx) {
  cfg <- ctx$cfg
  g <- cfg$gene_of_interest
  add_section(ctx, 3, "Research question definition",
    c(paste0("**Question:** does expression of **", g,
             "** differ significantly between the `", cfg$case_level,
             "` and `", cfg$control_level, "` groups? And which other genes change across the transcriptome?"),
      "",
      paste0("- Null hypothesis (H0): no differential expression between groups."),
      paste0("- Alternative (H1): differential expression between groups (two-sided)."),
      paste0("- Significance: FDR < ", cfg$fdr_cutoff,
             " and |log2FC| >= ", cfg$lfc_cutoff, ".")))
}

#### STEP 04 ####
step04 <- function(ctx) {
  cfg <- ctx$cfg
  ctx$counts_raw <- read.csv(cfg$counts_file, check.names = FALSE, stringsAsFactors = FALSE)
  ctx$meta_raw   <- read.csv(cfg$metadata_file, check.names = FALSE, stringsAsFactors = FALSE)
  cr <- ctx$counts_raw
  prev <- cr[1:min(5, nrow(cr)), 1:min(5, ncol(cr)), drop = FALSE]
  add_section(ctx, 4, "Data ingestion",
    c(paste0("Count matrix: **", nrow(cr), "** genes x **", ncol(cr) - 1,
             "** samples. Metadata: **", nrow(ctx$meta_raw),
             "** rows with columns ", paste(names(ctx$meta_raw), collapse = ", "), ".")),
    tables = list(list(caption = "Count matrix preview", df = prev),
                  list(caption = "Metadata preview", df = head(ctx$meta_raw, 6))))
}





#### STEP 05 ####
step05 <- function(ctx) {
  cfg <- ctx$cfg
  cr <- ctx$counts_raw
  meta <- ctx$meta_raw

  chk <- data.frame(
    check = character(), result = character(),
    status = character(), stringsAsFactors = FALSE
  )

  add <- function(name, result, ok, fatal = TRUE) {
    status <- if (isTRUE(ok)) "PASS" else if (fatal) "FAIL" else "WARN"
    chk[nrow(chk) + 1, ] <<- list(name, result, status)
    if (!isTRUE(ok) && fatal) {
      ctx$chk <- chk
      stop(name, ": ", result, call. = FALSE)
    }
  }

  patient_col <- cfg$patient_col
  paired <- !is.null(patient_col) &&
    length(patient_col) == 1 &&
    !is.na(patient_col) &&
    nzchar(as.character(patient_col))

  need <- c(cfg$sample_col, cfg$group_col)
  if (paired) need <- c(need, patient_col)

  add("Metadata columns", paste(need, collapse = ", "),
      all(need %in% names(meta)))

  add("Count matrix structure", "Gene ID column and sample columns",
      ncol(cr) >= 5 && nrow(cr) >= 1)

  smp_c <- colnames(cr)[-1]
  smp_m <- as.character(meta[[cfg$sample_col]])

  add("Unique sample names", "No duplicated sample identifiers",
      !anyDuplicated(smp_m) && !anyDuplicated(smp_c))

  common <- smp_c[smp_c %in% smp_m]
  add("Common samples", paste(length(common), "of", length(smp_c)),
      length(common) >= 4)

  add("Samples without metadata", paste(setdiff(smp_c, smp_m), collapse = ","),
      length(setdiff(smp_c, smp_m)) == 0, fatal = FALSE)

  add("Metadata samples without counts", paste(setdiff(smp_m, smp_c), collapse = ","),
      length(setdiff(smp_m, smp_c)) == 0, fatal = FALSE)

  meta <- meta[match(common, smp_m), , drop = FALSE]
  grp <- as.character(meta[[cfg$group_col]])

  add("No missing group values", "Group labels are present",
      !anyNA(grp) && all(nzchar(grp)))

  add("Both target groups present",
      paste(unique(grp), collapse = ", "),
      all(c(cfg$control_level, cfg$case_level) %in% grp))

  tab <- table(factor(grp,
      levels = c(cfg$control_level, cfg$case_level)))

  add("At least 2 samples per group",
      paste(names(tab), tab, sep = "=", collapse = ", "),
      all(tab >= 2))

  num <- as.matrix(cr[, common, drop = FALSE])
  suppressWarnings(storage.mode(num) <- "numeric")

  add("Counts are numeric", "All count columns are numeric",
      is.numeric(num) && !anyNA(num))
  add("No missing counts", "No NA values",
      !anyNA(num))
  add("Counts are non-negative", "All counts >= 0",
      all(num >= 0))
  add("Counts are integers (raw)", "Raw counts are integer-valued",
      all(num == round(num)), fatal = FALSE)

  aligned_group <- factor(grp, levels = c(
    cfg$control_level, cfg$case_level
  ))

  aligned <- data.frame(
    sample = common,
    group = aligned_group,
    stringsAsFactors = FALSE
  )

  if (paired) {
    patient <- trimws(as.character(meta[[patient_col]]))

    add("No missing patient IDs", "Every sample has a patient identifier",
        !anyNA(patient) && all(nzchar(patient)))

    pair_tab <- table(
      patient,
      factor(grp, levels = c(cfg$control_level, cfg$case_level))
    )

    complete_pairs <- nrow(pair_tab) > 0 &&
      ncol(pair_tab) == 2 &&
      all(pair_tab == 1)

    add("Complete paired patient structure",
        paste0(nrow(pair_tab), " patients; exactly one sample per group"),
        complete_pairs)

    aligned$patient <- patient
  }

  ctx$meta <- aligned
  ctx$chk <- chk

  add_section(ctx, 5, "Sample validation and alignment",
    c(
      "Sample names were matched between the count matrix and metadata, and metadata was reordered to match matrix column order.",
      if (paired)
        paste0("Paired design validation was performed using patient column: ", patient_col, ".")
      else
        "No patient column was configured; unpaired sample validation was used.",
      "This stage is critical: mismatched sample order and group labels silently produce wrong results."
    ),
    tables = list(list(caption = "Validation checks", df = chk))
  )
}


#### STEP 06 ####
step06 <- function(ctx) {
  cr <- ctx$counts_raw; cfg <- ctx$cfg
  mat <- as.matrix(cr[, ctx$meta$sample, drop = FALSE])
  storage.mode(mat) <- "double"
  ids <- trimws(as.character(cr[[1]]))
  ok <- nzchar(ids) & !is.na(ids)
  mat <- mat[ok, , drop = FALSE]; ids <- ids[ok]
  n_dup <- sum(duplicated(ids))
  if (n_dup > 0) mat <- rowsum(mat, group = ids, reorder = FALSE)
  else rownames(mat) <- ids
  ctx$counts <- mat
  ctx$group  <- ctx$meta$group
  ctx$is_case <- ctx$group == cfg$case_level
  add_section(ctx, 6, "Numeric matrix construction",
    c(paste0("Final numeric matrix: **", nrow(mat), "** genes x **", ncol(mat),
             "** samples. Gene names were moved to `rownames`."),
      paste0("Duplicate genes merged (summed): ", n_dup, "."),
      paste0("Sample counts: ", cfg$control_level, " = ", sum(!ctx$is_case),
             ", ", cfg$case_level, " = ", sum(ctx$is_case), ".")))
}

#### STEP 07 ####
step07 <- function(ctx) {
  m <- ctx$counts
  lib <- colSums(m)
  qc <- data.frame(
    sample = colnames(m),
    group = ctx$group,
    library_size = lib,
    detected_genes = colSums(m > 0),
    zero_fraction = colMeans(m == 0),
    top_gene_pct = apply(m, 2, max) / lib * 100,
    stringsAsFactors = FALSE)
  qc$lib_ratio <- qc$library_size / median(qc$library_size)
  qc$flag <- ifelse(qc$lib_ratio < 0.5 | qc$lib_ratio > 2 |
                    qc$detected_genes < 0.5 * median(qc$detected_genes),
                    "CHECK", "ok")
  ctx$qc <- qc
  add_section(ctx, 7, "QC metrics computation",
    c("Per sample: library size, detected genes, zero fraction, and share of the most-expressed gene.",
      "Samples whose library size is far from the median, or whose detected gene count is < half the median, are flagged `CHECK`.",
      paste0("**Flagged samples:** ",
             ifelse(any(qc$flag == "CHECK"),
                    paste(qc$sample[qc$flag == "CHECK"], collapse = ", "), "none"))),
    tables = list(list(caption = "QC metrics", df = qc)))
}

#### STEP 08 ####
step08 <- function(ctx) {
  qc <- ctx$qc; cfg <- ctx$cfg
  qc$sample <- factor(qc$sample, levels = qc$sample)
  p <- ggplot(qc, aes(sample, library_size / 1e6, fill = group)) +
    geom_col(width = 0.7) +
    geom_hline(yintercept = median(qc$library_size) / 1e6,
               linetype = "dashed", colour = "#666666") +
    scale_fill_manual(values = group_colors(cfg), name = NULL) +
    labs(title = "Library size per sample", subtitle = "dashed line = median",
         x = NULL, y = "Total counts (millions)") +
    theme_bio() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  f <- register_plot(ctx, "08_library_size", p,
                     w = max(6, 0.45 * nrow(qc) + 2.5), h = 4.5)
  add_section(ctx, 8, "Library size plot",
    "Large differences in library size explain why normalization is needed.", figs = f)
}

#### STEP 09 ####
step09 <- function(ctx) {
  cfg <- ctx$cfg
  m <- ctx$counts

  if (!requireNamespace("edgeR", quietly = TRUE))
    stop("edgeR is required for filterByExpr filtering.")
  if (is.null(m) || !is.matrix(m) || !is.numeric(m) ||
      anyNA(m) || any(!is.finite(m)) || any(m < 0) ||
      any(m != round(m)))
    stop("Filtering requires a finite non-negative integer count matrix.")
  if (is.null(rownames(m)) || anyDuplicated(rownames(m)) ||
      is.null(colnames(m)) || anyDuplicated(colnames(m)))
    stop("Count matrix must have unique gene and sample identifiers.")

  meta <- ctx$meta
  if (is.null(meta) || !all(c("sample", "group") %in% names(meta)))
    stop("Metadata must contain sample and group columns.")
  idx <- match(colnames(m), meta$sample)
  if (anyNA(idx)) stop("Count matrix samples do not match metadata.")
  meta <- meta[idx, , drop = FALSE]
  if (!identical(as.character(meta$sample), colnames(m)))
    stop("Metadata order does not match count matrix columns.")

  group <- factor(as.character(meta$group),
                  levels = c(cfg$control_level, cfg$case_level))
  if (anyNA(group) || any(table(group) < 2))
    stop("Both comparison groups need at least two samples.")

  paired <- !is.null(cfg$patient_col) &&
    length(cfg$patient_col) == 1 &&
    nzchar(as.character(cfg$patient_col)) &&
    "patient" %in% names(meta)

  if (paired) {
    patient <- trimws(as.character(meta$patient))
    if (anyNA(patient) || any(!nzchar(patient)))
      stop("Patient identifiers contain missing or empty values.")
    pair_table <- table(patient, group)
    if (ncol(pair_table) != 2 || any(pair_table != 1))
      stop("Paired filtering requires exactly one sample per group for each patient.")
    design <- model.matrix(~ factor(patient) + group)
    design_label <- "~ patient + group (paired)"
  } else {
    design <- model.matrix(~ group)
    design_label <- "~ group (unpaired)"
  }

  y <- edgeR::DGEList(counts = m)
  keep <- edgeR::filterByExpr(y, design = design)
  if (sum(keep) < 10)
    stop("Fewer than 10 genes remained after edgeR::filterByExpr.")

  ctx$libs <- colSums(m)
  ctx$keep <- keep
  ctx$counts_f <- m[keep, , drop = FALSE]
  ctx$filter_method <- "edgeR::filterByExpr"
  ctx$filter_design <- design_label

  g <- cfg$gene_of_interest
  goi_txt <- if (is.null(g) || !length(g) || is.na(g) || !nzchar(g))
    "No gene of interest was configured."
  else if (!g %in% rownames(m))
    paste0("Warning: gene ", g, " is absent from the data.")
  else if (keep[g])
    paste0("Gene ", g, " was retained after filtering.")
  else
    paste0("Warning: gene ", g, " was filtered out; testing it is not possible.")

  add_section(ctx, 9, "Design-aware low-expression gene filtering",
    c(
      "Low-expression genes were filtered using `edgeR::filterByExpr` with the experimental design matrix.",
      paste0("Design used: ", design_label, "."),
      "This filtering step does not normalize counts; DESeq2 subsequently models the retained raw integer counts.",
      goi_txt
    ),
    tables = list(list(caption = "Filter summary", df = data.frame(
      stage = c("Before filtering", "Retained", "Removed"),
      genes = c(nrow(m), sum(keep), sum(!keep)),
      stringsAsFactors = FALSE)))
  )
}

#### STEP 10 ####
step10 <- function(ctx) {
  cpm <- t(t(ctx$counts_f) / ctx$libs * 1e6)
  ctx$cpm <- cpm
  ctx$logcpm <- log2(cpm + 1)
  sub <- ctx$logcpm[1:min(5, nrow(cpm)), 1:min(4, ncol(cpm)), drop = FALSE]
  add_section(ctx, 10, "CPM normalization and log transformation",
    c("CPM = counts / library size x 10^6, then `log2(CPM + 1)`.",
      "Log brings the distribution closer to normal and stabilizes variance."),
    tables = list(list(caption = "Sample of log2(CPM+1) matrix",
      df = data.frame(gene = rownames(sub), round(sub, 3),
                      check.names = FALSE, stringsAsFactors = FALSE))))
}

#### STEP 11 ####
step11 <- function(ctx) {
  cfg <- ctx$cfg; L <- ctx$logcpm
  d <- data.frame(sample = rep(colnames(L), each = nrow(L)), value = as.vector(L),
                  group = rep(ctx$group, each = nrow(L)),
                  stringsAsFactors = FALSE)
  d$sample <- factor(d$sample, levels = colnames(L))
  p1 <- ggplot(d, aes(value, group = sample, colour = group)) +
    geom_density(linewidth = 0.5) +
    scale_colour_manual(values = group_colors(cfg), name = NULL) +
    labs(title = "Expression density per sample", subtitle = "after CPM + log2",
         x = "log2(CPM + 1)", y = "Density") + theme_bio()
  p2 <- ggplot(d, aes(sample, value, fill = group)) +
    geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3,
                 linewidth = 0.3, width = 0.7) +
    scale_fill_manual(values = group_colors(cfg), name = NULL) +
    labs(title = "Expression distribution per sample", x = NULL, y = "log2(CPM + 1)") +
    theme_bio() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  f1 <- register_plot(ctx, "11a_density", p1, 7, 4.5)
  f2 <- register_plot(ctx, "11b_boxplot_samples", p2,
                      max(6, 0.45 * ncol(L) + 2.5), 4.5)
  med <- data.frame(sample = colnames(L), group = ctx$group,
                    median_logcpm = apply(L, 2, median),
                    stringsAsFactors = FALSE)
  add_section(ctx, 11, "Post-normalization expression distribution",
    "After normalization, density curves and boxplots across samples should line up.",
    figs = c(f1, f2), tables = list(list(caption = "Median expression per sample", df = med)))
}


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
    contrast = c("group", cfg$case_level, cfg$control_level),
    alpha = cfg$fdr_cutoff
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


#### STEP 13 ####
step13 <- function(ctx) {
  cfg <- ctx$cfg
  g <- as.character(cfg$gene_of_interest)

  required <- c("gene", "p_value", "log2FC")
  missing_cols <- setdiff(required, names(ctx$res))
  if (length(missing_cols)) {
    stop("step13: missing result columns: ", paste(missing_cols, collapse = ", "))
  }
  if (length(g) != 1L || is.na(g) || !nzchar(trimws(g))) {
    stop("step13: gene_of_interest must be one non-empty identifier.")
  }

  hits <- which(!is.na(ctx$res$gene) & as.character(ctx$res$gene) == g)
  ctx$goi_ok <- FALSE
  ctx$goi_p <- NA_real_
  ctx$goi_padj <- NA_real_
  ctx$goi_fc <- NA_real_

  if (!length(hits)) {
    add_section(ctx, 13, "Gene-of-interest test",
      paste0("Gene ", g, " was not found in the differential-expression results."))
    return(invisible(ctx))
  }
  if (length(hits) > 1L) {
    stop("step13: duplicated gene identifier in results: ", g)
  }

  r <- ctx$res[hits, , drop = FALSE]
  ctx$goi_p <- as.numeric(r$p_value[[1]])
  ctx$goi_padj <- if ("padj" %in% names(r)) as.numeric(r$padj[[1]]) else NA_real_
  ctx$goi_fc <- as.numeric(r$log2FC[[1]])
  ctx$goi_ok <- TRUE

  fmt_value <- function(x) {
    if (length(x) != 1L || is.na(x) || !is.finite(x)) "NA" else format(round(x, 4), nsmall = 4)
  }

  add_section(ctx, 13, "Gene-of-interest test",
    paste0("Gene ", g, ": log2FC = ", fmt_value(ctx$goi_fc),
           ", p = ", fmt_p(ctx$goi_p),
           ", FDR = ", fmt_p(ctx$goi_padj), "."),
    tables = list(list(caption = "Result for the gene of interest", df = r)))
  invisible(ctx)
}

step14 <- function(ctx) {
  cfg <- ctx$cfg
  res <- ctx$res

  required <- c("gene", "log2FC", "p_value", "padj")
  missing_cols <- setdiff(required, names(res))
  if (length(missing_cols)) {
    stop("step14: missing columns: ", paste(missing_cols, collapse = ", "))
  }
  if (!is.numeric(res$log2FC) || !is.numeric(res$p_value) || !is.numeric(res$padj)) {
    stop("step14: log2FC, p_value and padj must be numeric.")
  }
  if (nrow(res) == 0L) stop("step14: differential-expression results are empty.")
  if (anyDuplicated(res$gene)) stop("step14: duplicated gene identifiers detected.")
  if (any(!is.na(res$p_value) & (res$p_value < 0 | res$p_value > 1))) {
    stop("step14: p-values must be between 0 and 1.")
  }
  if (any(!is.na(res$padj) & (res$padj < 0 | res$padj > 1))) {
    stop("step14: adjusted p-values must be between 0 and 1.")
  }
  if (length(cfg$fdr_cutoff) != 1L || !is.finite(cfg$fdr_cutoff) ||
      cfg$fdr_cutoff <= 0 || cfg$fdr_cutoff >= 1) {
    stop("step14: fdr_cutoff must be between 0 and 1.")
  }
  if (length(cfg$lfc_cutoff) != 1L || !is.finite(cfg$lfc_cutoff) || cfg$lfc_cutoff < 0) {
    stop("step14: lfc_cutoff must be a non-negative finite number.")
  }

  res$direction <- ifelse(is.na(res$log2FC), NA_character_,
    ifelse(res$log2FC > 0, "Up", ifelse(res$log2FC < 0, "Down", "Flat")))

  significant <- !is.na(res$padj) & !is.na(res$log2FC) &
    res$padj < cfg$fdr_cutoff & abs(res$log2FC) >= cfg$lfc_cutoff

  res$status <- "NS"
  res$status[significant & res$log2FC > 0] <- "Up"
  res$status[significant & res$log2FC < 0] <- "Down"
  res$status[significant & res$log2FC == 0] <- "NS"

  ord <- order(is.na(res$padj), res$padj, is.na(res$p_value), res$p_value)
  res <- res[ord, , drop = FALSE]
  rownames(res) <- NULL
  ctx$res <- res

  cnt <- table(factor(res$status, levels = c("Up", "Down", "NS")))
  top <- head(res[, c("gene", "log2FC", "p_value", "padj", "status"), drop = FALSE], 10)

  add_section(ctx, 14, "Genome-wide statistical testing",
    c(paste0("**", nrow(res), "** genes were tested. Significant genes: **Up = ",
      cnt["Up"], "**, **Down = ", cnt["Down"], "** (FDR < ", cfg$fdr_cutoff,
      " and |log2FC| >= ", cfg$lfc_cutoff, ").")),
    tables = list(list(caption = "Top 10 genes by FDR", df = top)))
  invisible(ctx)
}

step15 <- function(ctx) {
  cfg <- ctx$cfg
  res <- ctx$res

  if (is.null(res) || !is.data.frame(res) || !"log2FC" %in% names(res)) {
    stop("step15: ctx$res must contain a log2FC column.")
  }
  if (!is.numeric(res$log2FC)) {
    stop("step15: log2FC must be numeric.")
  }
  if (length(cfg$lfc_cutoff) != 1L || !is.finite(cfg$lfc_cutoff) || cfg$lfc_cutoff < 0) {
    stop("step15: lfc_cutoff must be a non-negative finite number.")
  }

  valid_fc <- res$log2FC[is.finite(res$log2FC)]
  if (length(valid_fc) == 0L) {
    stop("step15: no finite log2FC values are available for plotting.")
  }

  p <- ggplot2::ggplot(data.frame(log2FC = valid_fc), ggplot2::aes(x = log2FC)) +
    ggplot2::geom_histogram(bins = 60, fill = "#8a8a8a", colour = "white", linewidth = 0.2) +
    ggplot2::geom_vline(xintercept = c(-cfg$lfc_cutoff, cfg$lfc_cutoff),
                        linetype = "dashed", colour = "#444444") +
    ggplot2::labs(title = "Distribution of log2 fold change",
      subtitle = paste0(cfg$case_level, " vs ", cfg$control_level),
      x = "log2 fold change", y = "Genes") + theme_bio()

  f <- register_plot(ctx, "15_log2fc_hist", p, 7, 4.2)
  add_section(ctx, 15, "Effect size and direction of change",
    c("log2FC = effect size; sign = direction. p-value alone is not enough; both are needed."),
    figs = f)
  invisible(ctx)
}

step16 <- function(ctx) {
  cfg <- ctx$cfg
  res <- ctx$res

  required <- c("gene", "log2FC", "p_value", "padj", "status")
  missing_cols <- setdiff(required, names(res))
  if (length(missing_cols)) {
    stop("step16: missing columns: ", paste(missing_cols, collapse = ", "))
  }
  if (!is.numeric(res$log2FC) || !is.numeric(res$p_value) || !is.numeric(res$padj)) {
    stop("step16: log2FC, p_value and padj must be numeric.")
  }
  if (length(cfg$fdr_cutoff) != 1L || !is.finite(cfg$fdr_cutoff) ||
      cfg$fdr_cutoff <= 0 || cfg$fdr_cutoff >= 1) {
    stop("step16: fdr_cutoff must be between 0 and 1.")
  }
  if (length(cfg$lfc_cutoff) != 1L || !is.finite(cfg$lfc_cutoff) || cfg$lfc_cutoff < 0) {
    stop("step16: lfc_cutoff must be a non-negative finite number.")
  }
  if (any(!is.na(res$p_value) & (res$p_value < 0 | res$p_value > 1))) {
    stop("step16: p-values must be between 0 and 1.")
  }
  if (any(!is.na(res$padj) & (res$padj < 0 | res$padj > 1))) {
    stop("step16: adjusted p-values must be between 0 and 1.")
  }
  if (any(!is.na(res$status) & !res$status %in% c("Up", "Down", "NS"))) {
    stop("step16: status contains unsupported values.")
  }

  d <- res[is.finite(res$log2FC) & is.finite(res$p_value), , drop = FALSE]
  if (nrow(d) == 0L) {
    stop("step16: no rows with finite log2FC and p_value are available.")
  }

  d$plot_p <- pmax(d$p_value, .Machine$double.xmin)
  d$plot_status <- factor(d$status, levels = c("Up", "Down", "NS"))
  cols <- c(Up = "#d62728", Down = "#1f77b4", NS = "#b5b5b5")

  label_data <- d[!is.na(d$padj), , drop = FALSE]
  label_data <- label_data[order(label_data$padj, label_data$p_value), , drop = FALSE]
  top10 <- utils::head(label_data, 10)

  p <- ggplot2::ggplot(d, ggplot2::aes(x = log2FC, y = -log10(plot_p), colour = plot_status)) +
    ggplot2::geom_point(size = 1.1, alpha = 0.75, na.rm = TRUE) +
    ggplot2::geom_vline(xintercept = c(-cfg$lfc_cutoff, cfg$lfc_cutoff),
      linetype = "dashed", colour = "#777777", linewidth = 0.3) +
    ggplot2::geom_hline(yintercept = -log10(cfg$fdr_cutoff),
      linetype = "dotted", colour = "#777777", linewidth = 0.3) +
    ggplot2::scale_colour_manual(values = cols, name = NULL, drop = FALSE) +
    ggplot2::labs(title = "Volcano plot",
      subtitle = paste0("FDR < ", cfg$fdr_cutoff,
        " and |log2FC| >= ", cfg$lfc_cutoff),
      x = "log2 fold change", y = "-log10(p-value)") + theme_bio()

  if (requireNamespace("ggrepel", quietly = TRUE) && nrow(top10) > 0L) {
    p <- p + ggrepel::geom_text_repel(data = top10,
      ggplot2::aes(x = log2FC, y = -log10(plot_p), label = gene),
      size = 3, max.overlaps = 20, show.legend = FALSE)
  }

  f <- register_plot(ctx, "16_volcano", p, 7, 5)
  add_section(ctx, 16, "Multiple testing correction",
    c("Benjamini-Hochberg (FDR) correction was applied.",
      "Top 10 genes by FDR are labeled; horizontal line marks the FDR cutoff."),
    figs = f)
  invisible(ctx)
}

step17 <- function(ctx) {
  cfg <- ctx$cfg
  res <- ctx$res

  if (is.null(res) || !is.data.frame(res) ||
      !all(c("gene", "padj") %in% names(res))) {
    stop("step17: results must contain gene and padj columns.")
  }
  if (is.null(ctx$logcpm) || !is.matrix(ctx$logcpm) ||
      !is.numeric(ctx$logcpm)) {
    stop("step17: ctx$logcpm must be a numeric matrix.")
  }
  if (is.null(rownames(ctx$logcpm)) || is.null(colnames(ctx$logcpm))) {
    stop("step17: expression matrix must have gene and sample names.")
  }
  if (anyDuplicated(rownames(ctx$logcpm)) || anyDuplicated(colnames(ctx$logcpm))) {
    stop("step17: duplicated gene or sample names detected in expression matrix.")
  }
  if (any(!is.finite(ctx$logcpm))) {
    stop("step17: expression matrix contains non-finite values.")
  }
  if (!is.numeric(res$padj)) {
    stop("step17: padj must be numeric.")
  }
  if (length(cfg$top_n_heatmap) != 1L || !is.finite(cfg$top_n_heatmap) ||
      cfg$top_n_heatmap < 2 || cfg$top_n_heatmap != as.integer(cfg$top_n_heatmap)) {
    stop("step17: top_n_heatmap must be an integer >= 2.")
  }

  ranked <- res$gene[!is.na(res$padj) & !is.na(res$gene)]
  ranked <- ranked[!duplicated(ranked)]
  available <- intersect(ranked, rownames(ctx$logcpm))
  genes <- utils::head(available, as.integer(cfg$top_n_heatmap))

  g <- cfg$gene_of_interest
  if (!is.null(g) && length(g) == 1L && !is.na(g) &&
      g %in% rownames(ctx$logcpm) && !g %in% genes) {
    if (length(genes) >= as.integer(cfg$top_n_heatmap)) {
      genes[length(genes)] <- g
    } else {
      genes <- c(genes, g)
    }
  }

  genes <- unique(genes)
  if (length(genes) < 2L) {
    stop("step17: at least 2 available genes are required for a heatmap.")
  }
  if (is.null(ctx$group) || length(ctx$group) != ncol(ctx$logcpm)) {
    stop("step17: group vector must match expression matrix columns.")
  }

  o <- order(ctx$group)
  sub <- ctx$logcpm[genes, o, drop = FALSE]
  z <- t(scale(t(sub)))
  z[!is.finite(z)] <- 0

  if (!identical(dim(z), dim(sub)) || any(!is.finite(z))) {
    stop("step17: Z-score matrix validation failed.")
  }

  ctx$heat_genes <- genes
  ctx$heat_log <- sub
  ctx$z <- z

  add_section(ctx, 17, "Heatmap and Z-score preparation",
    c(paste0("**", length(genes), "** top genes were selected. Z-score was computed per gene."),
      "Z-scores put low- and high-expressed genes on the same scale."))
  invisible(ctx)
}

step18 <- function(ctx) {
  cfg <- ctx$cfg
  z <- ctx$z

  if (is.null(z) || !is.matrix(z) || !is.numeric(z)) {
    stop("step18: ctx$z must be a numeric matrix.")
  }
  if (nrow(z) < 2L || ncol(z) < 2L) {
    stop("step18: at least 2 genes and 2 samples are required.")
  }
  if (is.null(rownames(z)) || is.null(colnames(z)) ||
      anyDuplicated(rownames(z)) || anyDuplicated(colnames(z))) {
    stop("step18: unique gene and sample names are required.")
  }
  if (any(!is.finite(z))) {
    stop("step18: Z-score matrix contains non-finite values.")
  }
  if (is.null(ctx$meta) || !is.data.frame(ctx$meta) ||
      !all(c("sample", "group") %in% names(ctx$meta))) {
    stop("step18: metadata must contain sample and group columns.")
  }
  if (is.null(ctx$group) || length(ctx$group) != nrow(ctx$meta) ||
      anyNA(ctx$meta$sample) || anyDuplicated(ctx$meta$sample) ||
      !setequal(as.character(ctx$meta$sample), colnames(z))) {
    stop("step18: metadata samples do not match heatmap samples.")
  }

  idx <- match(colnames(z), as.character(ctx$meta$sample))
  if (anyNA(idx)) stop("step18: sample metadata alignment failed.")
  group_values <- as.character(ctx$group[idx])
  if (anyNA(group_values) || any(!nzchar(group_values))) {
    stop("step18: missing or empty sample groups detected.")
  }

  clustering <- tryCatch(stats::hclust(stats::dist(z)),
    error = function(e) stop("step18: gene clustering failed: ", conditionMessage(e)))
  ord <- rownames(z)[clustering$order]

  d <- data.frame(
    gene = factor(rep(rownames(z), ncol(z)), levels = rev(ord)),
    sample = factor(rep(colnames(z), each = nrow(z)), levels = colnames(z)),
    z = as.vector(z),
    stringsAsFactors = FALSE
  )
  d$group <- factor(rep(group_values, each = nrow(z)))

  p <- ggplot2::ggplot(d, ggplot2::aes(x = sample, y = gene, fill = z)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
    ggplot2::facet_grid(~group, scales = "free_x", space = "free_x") +
    ggplot2::scale_fill_gradient2(
      low = COL_CTRL, mid = COL_MID, high = COL_CASE,
      midpoint = 0, limits = c(-2.5, 2.5),
      oob = scales::squish, name = "Z-score"
    ) +
    ggplot2::labs(
      title = paste0("Top ", nrow(z), " genes (row Z-score)"),
      x = NULL, y = NULL
    ) +
    theme_bio() + ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      axis.text.y = ggplot2::element_text(size = ifelse(nrow(z) > 40, 6, 8)),
      strip.text = ggplot2::element_text(face = "bold")
    )

  plot_width <- max(6, 0.4 * ncol(z) + 3)
  plot_height <- max(4, 0.2 * nrow(z) + 2)
  f <- register_plot(ctx, "18_heatmap", p, plot_width, plot_height)
  add_section(ctx, 18, "Heatmap rendering",
    "Rows are genes (hierarchically clustered), columns are samples, groups are faceted.",
    figs = f)
  invisible(ctx)
}

step19 <- function(ctx) {
  if (is.null(ctx$z) || is.null(ctx$heat_log))
    stop("Z-score or heatmap expression matrix is missing.")
  z <- ctx$z
  sub <- ctx$heat_log
  if (!is.matrix(z) || !is.matrix(sub) || !is.numeric(z) || !is.numeric(sub))
    stop("Z-score and heatmap expression data must be numeric matrices.")
  if (nrow(z) < 1L || ncol(z) < 1L || !identical(dim(z), dim(sub)))
    stop("Z-score and heatmap expression matrices must have matching non-empty dimensions.")
  if (is.null(rownames(z)) || is.null(colnames(z)) ||
      is.null(rownames(sub)) || is.null(colnames(sub)))
    stop("Both matrices must have row and column names.")
  if (anyDuplicated(rownames(z)) || anyDuplicated(colnames(z)) ||
      anyDuplicated(rownames(sub)) || anyDuplicated(colnames(sub)))
    stop("Matrix row and column names must be unique.")
  if (!identical(rownames(z), rownames(sub)) ||
      !identical(colnames(z), colnames(sub)))
    stop("Z-score and expression matrix names or order do not match.")
  if (any(!is.finite(z)) || any(!is.finite(sub)))
    stop("Matrices contain non-finite values.")
  if (is.null(ctx$meta) || is.null(ctx$meta$sample) || is.null(ctx$group))
    stop("Sample metadata or group information is missing.")
  if (length(ctx$group) != nrow(ctx$meta) || anyNA(ctx$meta$sample) ||
      anyDuplicated(as.character(ctx$meta$sample)) || anyNA(ctx$group))
    stop("Sample metadata or group information is invalid.")
  idx <- match(colnames(z), as.character(ctx$meta$sample))
  if (anyNA(idx)) stop("Some matrix samples are missing from metadata.")
  group_values <- as.character(ctx$group[idx])
  if (anyNA(group_values) || any(!nzchar(group_values)))
    stop("A sample has missing or empty group information.")
  long <- data.frame(
    gene = rep(rownames(z), times = ncol(z)),
    sample = rep(colnames(z), each = nrow(z)),
    logcpm = as.vector(sub),
    z_score = as.vector(z),
    group = rep(group_values, each = nrow(z)),
    stringsAsFactors = FALSE
  )
  if (nrow(long) != nrow(z) * ncol(z) || anyNA(long))
    stop("Long-format table validation failed.")
  ctx$long <- long
  add_section(ctx, 19, "Data reshaping to long format",
    paste0("Long table: **", nrow(long), "** rows = ",
           nrow(z), " genes x ", ncol(z), " samples."),
    tables = list(list(caption = "First six rows", df = head(long, 6))))
}

step20 <- function(ctx) {
  cfg <- ctx$cfg
  long <- ctx$long

  required_cfg <- c("gene_of_interest", "top_n_layered", "seed")
  if (!all(required_cfg %in% names(cfg))) stop("Missing step20 configuration.")

  if (is.null(long) || !is.data.frame(long) || nrow(long) == 0) stop("ctx$long must be a non-empty data frame.")
  required_cols <- c("gene", "sample", "group", "logcpm")
  if (!all(required_cols %in% names(long))) stop("ctx$long is missing required columns.")

  if (!is.numeric(long$logcpm) || any(!is.finite(long$logcpm))) stop("logcpm must contain only finite numeric values.")
  if (anyNA(long$gene) || anyNA(long$sample) || anyNA(long$group)) stop("Gene, sample, and group values cannot be missing.")

  top_n <- cfg$top_n_layered
  if (length(top_n) != 1 || !is.numeric(top_n) || !is.finite(top_n) || top_n < 1 || top_n != as.integer(top_n)) stop("top_n_layered must be a positive integer.")
  if (length(cfg$seed) != 1 || !is.numeric(cfg$seed) || !is.finite(cfg$seed)) stop("seed must be one finite numeric value.")

  if (is.null(ctx$res) || !is.data.frame(ctx$res) || !"gene" %in% names(ctx$res)) stop("ctx$res must contain a gene column.")
  if (is.null(ctx$heat_genes) || length(ctx$heat_genes) < 1 || anyNA(ctx$heat_genes)) stop("ctx$heat_genes must contain valid genes.")

  heat_genes <- unique(as.character(ctx$heat_genes))
  available <- unique(as.character(long$gene))
  if (!all(heat_genes %in% available)) stop("Some heat_genes are absent from ctx$long.")

  ranked <- as.character(ctx$res$gene)
  ranked <- ranked[!is.na(ranked) & ranked %in% heat_genes]
  genes <- head(unique(ranked), as.integer(top_n))

  goi <- as.character(cfg$gene_of_interest)
  if (length(goi) == 1 && !is.na(goi) && nzchar(goi) && goi %in% heat_genes && !goi %in% genes) {
    if (length(genes) == 0) genes <- goi else genes[length(genes)] <- goi
  }

  genes <- unique(genes)
  if (length(genes) == 0) stop("No ranked genes are available for the layered plot.")

  d <- long[as.character(long$gene) %in% genes, , drop = FALSE]
  d <- d[is.finite(d$logcpm), , drop = FALSE]
  if (nrow(d) == 0) stop("No finite expression values remain for selected genes.")
  if (!setequal(unique(as.character(d$gene)), genes)) stop("Some selected genes have no plottable expression values.")

  d$gene <- factor(as.character(d$gene), levels = genes)
  d$group <- factor(as.character(d$group))
  if (nlevels(droplevels(d$group)) < 2) stop("At least two groups are required for the layered plot.")

  sample_group <- unique(d[, c("sample", "group")])
  if (anyDuplicated(sample_group$sample)) stop("A sample maps to multiple groups.")

  set.seed(as.integer(cfg$seed))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = group, y = logcpm, colour = group, fill = group)) +
    ggplot2::geom_boxplot(alpha = 0.15, outlier.shape = NA, width = 0.5, linewidth = 0.4) +
    ggplot2::geom_jitter(width = 0.1, size = 1.8, alpha = 0.9) +
    ggplot2::stat_summary(fun = mean, geom = "point", shape = 23, size = 3, colour = "#191919", fill = "white") +
    ggplot2::facet_wrap(~gene, scales = "free_y") +
    ggplot2::scale_colour_manual(values = group_colors(cfg), name = NULL) +
    ggplot2::scale_fill_manual(values = group_colors(cfg), guide = "none") +
    ggplot2::labs(title = "Top genes: layered view", subtitle = "box + samples + mean (diamond)", x = NULL, y = "log2(CPM + 1)") +
    theme_bio() + ggplot2::theme(axis.text.x = ggplot2::element_blank(), strip.text = ggplot2::element_text(face = "bold"))

  f <- register_plot(ctx, "20_layered", p, 8, 5.5)
  add_section(ctx, 20, "Layered plot construction",
    paste0("Layers: box + sample points + mean diamond. Genes: ", paste(genes, collapse = ", "), "."),
    figs = f)
}
step21 <- function(ctx) {
  if (is.null(ctx$figdir) || length(ctx$figdir) != 1 || !nzchar(ctx$figdir)) {
    stop("A valid figure output directory is required.")
  }
  if (!dir.exists(ctx$figdir)) {
    stop("Figure output directory does not exist.")
  }
  if (file.access(ctx$figdir, 2) != 0) {
    stop("Figure output directory is not writable.")
  }
  if (is.null(ctx$plots) || !is.list(ctx$plots) || length(ctx$plots) == 0) {
    stop("No registered plots are available for export.")
  }

  plot_names <- names(ctx$plots)
  if (is.null(plot_names) || anyNA(plot_names) || any(!nzchar(plot_names)) || anyDuplicated(plot_names)) {
    stop("Registered plots must have unique, non-empty names.")
  }

  info <- data.frame(plot = character(), formats = character(),
                     width_in = numeric(), height_in = numeric(),
                     stringsAsFactors = FALSE)

  for (nm in plot_names) {
    pl <- ctx$plots[[nm]]
    if (!is.list(pl) || is.null(pl$plot) || !inherits(pl$plot, "ggplot")) {
      stop(paste0("Invalid ggplot registration: ", nm))
    }
    if (is.null(pl$w) || length(pl$w) != 1 || !is.numeric(pl$w) ||
        !is.finite(pl$w) || pl$w <= 0) {
      stop(paste0("Invalid plot width: ", nm))
    }
    if (is.null(pl$h) || length(pl$h) != 1 || !is.numeric(pl$h) ||
        !is.finite(pl$h) || pl$h <= 0) {
      stop(paste0("Invalid plot height: ", nm))
    }

    png_file <- file.path(ctx$figdir, paste0(nm, ".png"))
    pdf_file <- file.path(ctx$figdir, paste0(nm, ".pdf"))

    if (!file.exists(png_file) || is.na(file.info(png_file)$size) || file.info(png_file)$size <= 0) {
      stop(paste0("Expected PNG file is missing or empty: ", nm))
    }

    tryCatch(
      ggplot2::ggsave(filename = pdf_file, plot = pl$plot,
                      width = pl$w, height = pl$h, device = "pdf"),
      error = function(e) stop(paste0("PDF export failed for ", nm, ": ", conditionMessage(e)))
    )

    if (!file.exists(pdf_file) || is.na(file.info(pdf_file)$size) || file.info(pdf_file)$size <= 0) {
      stop(paste0("PDF export was not created correctly: ", nm))
    }

    info[nrow(info) + 1, ] <- list(nm, "PNG (150 dpi) + PDF", pl$w, pl$h)
  }

  add_section(ctx, 21, "Plot formatting and export",
    "Each plot was verified as PNG (150 dpi) and PDF (vector, print).",
    tables = list(list(caption = "Saved figures", df = info)))
}
step22 <- function(ctx) {
  td <- ctx$tabdir
  if (is.null(td) || length(td) != 1 || !nzchar(td)) stop("A valid table output directory is required.")
  if (!dir.exists(td)) stop("Table output directory does not exist.")
  if (file.access(td, 2) != 0) stop("Table output directory is not writable.")

  required <- c("qc", "res", "logcpm", "z", "long")
  missing <- required[!vapply(required, function(x) !is.null(ctx[[x]]), logical(1))]
  if (length(missing)) stop(paste("Missing export data:", paste(missing, collapse = ", ")))

  check_df <- function(x, nm) {
    if (!is.data.frame(x) || nrow(x) == 0 || ncol(x) == 0) stop(paste("Invalid or empty table:", nm))
    if (anyDuplicated(names(x)) || any(!nzchar(names(x)))) stop(paste("Invalid column names:", nm))
    x
  }

  wide <- function(m, nm) {
    if (!is.matrix(m) && !is.data.frame(m)) stop(paste("Expected matrix or data frame:", nm))
    m <- as.matrix(m)
    if (nrow(m) == 0 || ncol(m) == 0) stop(paste("Empty matrix:", nm))
    if (is.null(rownames(m)) || anyNA(rownames(m)) || any(!nzchar(rownames(m))) || anyDuplicated(rownames(m))) stop(paste("Invalid row names:", nm))
    if (is.null(colnames(m)) || anyNA(colnames(m)) || any(!nzchar(colnames(m))) || anyDuplicated(colnames(m))) stop(paste("Invalid column names:", nm))
    data.frame(gene = rownames(m), m, check.names = FALSE)
  }

  qc <- check_df(ctx$qc, "qc")
  res <- check_df(ctx$res, "res")
  long <- check_df(ctx$long, "long")
  if (!"gene" %in% names(res) || !"status" %in% names(res)) stop("DE results must contain gene and status columns.")
  if (anyNA(res$gene) || any(!nzchar(as.character(res$gene)))) stop("DE result gene identifiers are missing.")
  if (anyNA(res$status)) stop("DE result status values are missing.")

  tables <- list(
    qc_metrics.csv = qc,
    logcpm_filtered.csv = wide(ctx$logcpm, "logcpm"),
    de_results_all.csv = res,
    de_significant.csv = res[res$status != "NS", , drop = FALSE],
    heatmap_zscore.csv = wide(ctx$z, "z"),
    long_format.csv = long
  )

  out <- data.frame(file = character(), rows = integer(), cols = integer(),
                    stringsAsFactors = FALSE)
  for (nm in names(tables)) {
    df <- tables[[nm]]
    if (!is.data.frame(df) || ncol(df) == 0) stop(paste("Invalid export table:", nm))
    target <- file.path(td, nm)
    tryCatch(utils::write.csv(df, target, row.names = FALSE, na = ""),
      error = function(e) stop(paste("CSV export failed for", nm, ":", conditionMessage(e))))
    if (!file.exists(target) || is.na(file.info(target)$size) || file.info(target)$size <= 0) stop(paste("CSV file missing or empty:", nm))
    verified <- tryCatch(utils::read.csv(target, check.names = FALSE), error = function(e) NULL)
    if (is.null(verified) || nrow(verified) != nrow(df) || ncol(verified) != ncol(df)) stop(paste("CSV verification failed:", nm))
    out[nrow(out) + 1, ] <- list(nm, nrow(df), ncol(df))
  }

  ctx$files_written <- out
  add_section(ctx, 22, "Analysis table export",
    "All key tables were exported and verified as CSV files.",
    tables = list(list(caption = "Table files", df = out)))
}
step23 <- function(ctx) {
  if (is.null(ctx$outdir) || length(ctx$outdir) != 1 || !nzchar(ctx$outdir)) {
    stop("A valid report output directory is required.")
  }
  if (!dir.exists(ctx$outdir)) stop("Report output directory does not exist.")
  if (file.access(ctx$outdir, 2) != 0) stop("Report output directory is not writable.")
  if (is.null(ctx$figdir) || length(ctx$figdir) != 1 || !dir.exists(ctx$figdir)) {
    stop("A valid figure directory is required.")
  }

  png_files <- list.files(ctx$figdir, pattern = "\\.png$", full.names = TRUE, ignore.case = TRUE)
  nfig <- length(png_files)
  if (nfig > 0) {
    sizes <- file.info(png_files)$size
    if (anyNA(sizes) || any(sizes <= 0)) stop("One or more PNG figures are empty or unreadable.")
  }

  report_file <- file.path(ctx$outdir, "report.md")
  add_section(ctx, 23, "Final report generation",
    paste0("Markdown report: `", report_file, "` (", nfig, " PNG figures)."))

  if (!exists("render_report", mode = "function", inherits = TRUE)) {
    stop("render_report() is not available.")
  }
  tryCatch(render_report(ctx),
    error = function(e) stop(paste0("Report generation failed: ", conditionMessage(e))))

  if (!file.exists(report_file)) stop("Report file was not created.")
  size <- file.info(report_file)$size
  if (is.na(size) || size <= 0) stop("Generated report is empty.")
  report_text <- tryCatch(readLines(report_file, encoding = "UTF-8", warn = FALSE),
                          error = function(e) stop(paste("Cannot read generated report:", conditionMessage(e))))
  if (length(report_text) == 0 || !any(nzchar(trimws(report_text)))) {
    stop("Generated report contains no readable content.")
  }
  invisible(ctx)
}
step24 <- function(ctx) {
  cfg <- ctx$cfg
  res <- ctx$res
  checks <- data.frame(check = character(), status = character(),
                       stringsAsFactors = FALSE)

  add <- function(name, ok) {
    checks[nrow(checks) + 1, ] <<- list(
      check = name, status = if (isTRUE(ok)) "PASS" else "FAIL"
    )
  }

  safe_check <- function(expr) {
    tryCatch(isTRUE(force(expr)), error = function(e) FALSE)
  }

  status_values <- tryCatch(unlist(ctx$status, use.names = FALSE),
                            error = function(e) character())
  add("Stages 1-22 completed without error",
      length(status_values) >= 22 && all(status_values[1:22] == "OK"))

  sample_ok <- safe_check(
    is.matrix(ctx$logcpm) && !is.null(ctx$meta$sample) &&
    identical(colnames(ctx$logcpm), as.character(ctx$meta$sample))
  )
  add("Sample order matches between matrix and metadata", sample_ok)

  expression_ok <- safe_check(
    is.matrix(ctx$logcpm) && is.numeric(ctx$logcpm) &&
    length(ctx$logcpm) > 0 && all(is.finite(ctx$logcpm))
  )
  add("log2CPM contains no NA/Inf", expression_ok)

  library_ok <- safe_check(
    is.numeric(ctx$libs) && length(ctx$libs) > 0 &&
    all(is.finite(ctx$libs)) && all(ctx$libs > 0)
  )
  add("Library sizes are positive", library_ok)

  p_ok <- safe_check(
    is.data.frame(res) && "p_value" %in% names(res) &&
    is.numeric(res$p_value) && nrow(res) > 0 &&
    all(is.finite(res$p_value)) &&
    all(res$p_value >= 0 & res$p_value <= 1)
  )
  add("p-values are finite and in [0, 1]", p_ok)

  ctx$padj_na_count <- if (
    is.data.frame(res) && "padj" %in% names(res)
  ) sum(is.na(res$padj)) else NA_integer_

  valid_padj <- if (
    is.data.frame(res) && "padj" %in% names(res)
  ) !is.na(res$padj) else logical(0)

  fdr_ok <- safe_check(
    is.data.frame(res) &&
    all(c("p_value", "padj") %in% names(res)) &&
    is.numeric(res$p_value) && is.numeric(res$padj) &&
    all(is.finite(res$p_value)) &&
    any(valid_padj) &&
    all(is.finite(res$padj[valid_padj])) &&
    all(res$padj[valid_padj] >= res$p_value[valid_padj] - 1e-12) &&
    all(res$padj[valid_padj] >= 0 & res$padj[valid_padj] <= 1)
  )
  add("Non-NA adjusted p-values are valid and >= raw p-values", fdr_ok)

  figs_ok <- safe_check(
    is.list(ctx$plots) && length(ctx$plots) > 0 &&
    !is.null(names(ctx$plots)) && all(nzchar(names(ctx$plots))) &&
    all(file.exists(file.path(ctx$figdir, paste0(names(ctx$plots), ".png")))
    )
  )
  add("All registered figures exist on disk", figs_ok)

  tables_ok <- safe_check(
    is.data.frame(ctx$files_written) && "file" %in% names(ctx$files_written) &&
    nrow(ctx$files_written) > 0 &&
    all(!is.na(ctx$files_written$file)) &&
    all(nzchar(as.character(ctx$files_written$file))) &&
    all(file.exists(file.path(ctx$tabdir, ctx$files_written$file)))
  )
  add("All exported tables exist on disk", tables_ok)

  ctx$checks <- checks

  n_up <- if (is.data.frame(res) && "status" %in% names(res))
    sum(res$status == "Up", na.rm = TRUE) else NA_integer_
  n_dn <- if (is.data.frame(res) && "status" %in% names(res))
    sum(res$status == "Down", na.rm = TRUE) else NA_integer_

  n_initial <- if (is.matrix(ctx$counts) || is.data.frame(ctx$counts))
    nrow(ctx$counts) else NA_integer_
  n_tested <- if (is.matrix(ctx$counts_f) || is.data.frame(ctx$counts_f))
    nrow(ctx$counts_f) else NA_integer_

  case_level <- if (!is.null(cfg$case_level)) as.character(cfg$case_level) else "case"
  control_level <- if (!is.null(cfg$control_level)) as.character(cfg$control_level) else "control"
  fdr_cutoff <- if (is.numeric(cfg$fdr_cutoff) && length(cfg$fdr_cutoff) == 1)
    cfg$fdr_cutoff else NA_real_
  lfc_cutoff <- if (is.numeric(cfg$lfc_cutoff) && length(cfg$lfc_cutoff) == 1)
    cfg$lfc_cutoff else NA_real_

  concl <- paste0(
    "Of **", n_initial, "** initial genes, **", n_tested,
    "** were tested; **", n_up, "** up and **", n_dn,
    "** down in `", case_level, "` vs `", control_level,
    "` (FDR < ", fdr_cutoff, ", |log2FC| >= ", lfc_cutoff, ")."
  )

  g <- cfg$gene_of_interest
  if (!is.null(g) && length(g) == 1 && !is.na(g) && nzchar(as.character(g)) &&
      is.data.frame(res) && all(c("gene", "log2FC", "p_value", "padj") %in% names(res))) {
    hit <- which(as.character(res$gene) == as.character(g))
    if (length(hit) == 1) {
      r <- res[hit, , drop = FALSE]
      fmt <- if (exists("fmt_p", mode = "function", inherits = TRUE)) fmt_p else function(x) format(x, scientific = TRUE, digits = 3)
      concl <- c(concl, paste0("Gene **", g, "**: log2FC = ",
        if (is.finite(r$log2FC)) round(r$log2FC, 2) else "NA",
        ", p = ", fmt(r$p_value), ", FDR = ", fmt(r$padj), "."))
      ctx$kpi_goi <- r
    } else {
      concl <- c(concl, paste0("Gene **", g, "** was not found uniquely in the differential-expression results."))
    }
  }

  add_section(ctx, 24, "Final validation and conclusion", concl,
    tables = list(list(caption = "Final checklist", df = checks)))

  if (any(checks$status == "FAIL")) {
    warning("Some final checks failed.", call. = FALSE)
  }
  invisible(ctx)
}
