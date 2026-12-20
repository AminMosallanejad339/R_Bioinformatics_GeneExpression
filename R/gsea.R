# ======================================================================
# True Gene Set Enrichment Analysis (GO Biological Process)
# Ranked enrichment using DESeq2 Wald statistics
# ======================================================================

run_gsea <- function(ctx) {

  ctx$gsea <- NULL
  ctx$gsea_status <- "not_run"

  required <- c("clusterProfiler", "org.Hs.eg.db", "AnnotationDbi")

  missing <- required[
    !vapply(required, requireNamespace, logical(1), quietly = TRUE)
  ]

  if (length(missing) > 0) {
    ctx$gsea_status <- paste(
      "skipped: missing packages",
      paste(missing, collapse = ", ")
    )
    message(ctx$gsea_status)
    return(NULL)
  }

  res <- ctx$res

  required_cols <- c("gene", "statistic")

  if (!all(required_cols %in% names(res))) {
    ctx$gsea_status <- "failed: required DE result columns are missing"
    message(ctx$gsea_status)
    return(NULL)
  }

  rank_df <- data.frame(
    ENSEMBL = sub("\\\\.[0-9]+$", "", as.character(res$gene)),
    statistic = suppressWarnings(as.numeric(res$statistic)),
    stringsAsFactors = FALSE
  )

  rank_df <- rank_df[
    !is.na(rank_df$ENSEMBL) &
    nzchar(rank_df$ENSEMBL) &
    is.finite(rank_df$statistic),
    ,
    drop = FALSE
  ]

  rank_df <- rank_df[!duplicated(rank_df$ENSEMBL), , drop = FALSE]

  if (nrow(rank_df) < 100) {
    ctx$gsea_status <- "skipped: too few genes with valid statistics"
    message(ctx$gsea_status)
    return(NULL)
  }

  mapping <- tryCatch(
    clusterProfiler::bitr(
      unique(rank_df$ENSEMBL),
      fromType = "ENSEMBL",
      toType = "ENTREZID",
      OrgDb = org.Hs.eg.db::org.Hs.eg.db
    ),
    error = function(e) {
      ctx$gsea_status <<- paste("failed during ID mapping:", conditionMessage(e))
      NULL
    }
  )

  if (is.null(mapping) || nrow(mapping) == 0) {
    if (identical(ctx$gsea_status, "not_run")) {
      ctx$gsea_status <- "skipped: no Ensembl IDs mapped to Entrez IDs"
    }
    message(ctx$gsea_status)
    return(NULL)
  }

  mapped <- merge(
    mapping,
    rank_df,
    by = "ENSEMBL",
    all = FALSE
  )

  mapped <- mapped[
    !is.na(mapped$ENTREZID) &
    is.finite(mapped$statistic),
    ,
    drop = FALSE
  ]

  if (nrow(mapped) == 0) {
    ctx$gsea_status <- "skipped: no valid mapped genes"
    message(ctx$gsea_status)
    return(NULL)
  }

  # Resolve multiple Ensembl mappings to one Entrez ID:
  # retain the gene with the largest absolute statistic.
  mapped <- mapped[
    order(abs(mapped$statistic), decreasing = TRUE),
    ,
    drop = FALSE
  ]

  mapped <- mapped[
    !duplicated(mapped$ENTREZID),
    ,
    drop = FALSE
  ]

  gene_list <- stats::setNames(
    mapped$statistic,
    as.character(mapped$ENTREZID)
  )

  gene_list <- gene_list[
  order(-gene_list, names(gene_list), method = "radix")
]

  if (length(gene_list) < 100) {
    ctx$gsea_status <- "skipped: fewer than 100 uniquely mapped genes"
    message(ctx$gsea_status)
    return(NULL)
  }

  seed <- if (!is.null(ctx$cfg$seed)) ctx$cfg$seed else 42
  set.seed(seed)

  result <- tryCatch(
    clusterProfiler::gseGO(
      geneList = gene_list,
      OrgDb = org.Hs.eg.db::org.Hs.eg.db,
      keyType = "ENTREZID",
      ont = "BP",
      minGSSize = 10,
      maxGSSize = 500,
      pAdjustMethod = "BH",
      pvalueCutoff = 1,
      eps = 0,
      verbose = FALSE,
      seed = TRUE
    ),
    error = function(e) {
      ctx$gsea_status <<- paste("failed:", conditionMessage(e))
      NULL
    }
  )

  if (is.null(result)) {
    message(ctx$gsea_status)
    return(NULL)
  }

  ctx$gsea <- result
  ctx$gsea_metadata <- list(
    method = "clusterProfiler::gseGO",
    ontology = "GO Biological Process",
    organism = "Homo sapiens",
    input_genes = nrow(rank_df),
    mapped_gene_records = nrow(mapping),
    unique_entrez_genes = length(gene_list),
    ranking_metric = "DESeq2 Wald statistic",
    identifier_mapping = "ENSEMBL to ENTREZID",
    seed = seed
  )

  result_df <- as.data.frame(result)

  if (nrow(result_df) == 0) {
    ctx$gsea_status <- "completed: no GO terms returned"
  } else {
    ctx$gsea_status <- "completed"
  }

  message(
    "GSEA completed. Input genes: ", nrow(rank_df),
    "; uniquely mapped genes: ", length(gene_list),
    "; GO terms returned: ", nrow(result_df)
  )

  result
}


# ======================================================================
# Add GSEA results to the final report
# ======================================================================

add_gsea_section <- function(ctx) {

  status <- ctx$gsea_status

  if (is.null(status)) {
    status <- "not_run"
  }

  if (is.null(ctx$gsea)) {
    add_section(
      ctx,
      25,
      "GO Biological Process GSEA",
      paste(
        "GSEA was not completed.",
        paste0("Status: ", status),
        "No pathway enrichment conclusion can be drawn from this run."
      )
    )
    return(invisible(NULL))
  }

  df <- as.data.frame(ctx$gsea)

  if (nrow(df) == 0) {
    add_section(
      ctx,
      25,
      "GO Biological Process GSEA",
      c(
        "Ranked GO Biological Process GSEA completed.",
        "No GO terms were returned by the enrichment analysis.",
        "This does not establish that no biological pathways are involved."
      )
    )
    return(invisible(NULL))
  }

  output_file <- file.path(ctx$tabdir, "gsea_results.csv")

  utils::write.csv(
    df,
    output_file,
    row.names = FALSE
  )

  significant <- df[
    !is.na(df$p.adjust) & df$p.adjust < 0.05,
    ,
    drop = FALSE
  ]

  if (nrow(significant) == 0) {
    add_section(
      ctx,
      25,
      "GO Biological Process GSEA",
      c(
        paste0(
          "Ranked GSEA completed using ",
          ctx$gsea_metadata$unique_entrez_genes,
          " uniquely mapped genes."
        ),
        "No GO terms passed the BH-adjusted p-value threshold of 0.05.",
        "Full results are available in `tables/gsea_results.csv`."
      )
    )
    return(invisible(NULL))
  }

  significant <- significant[
    order(significant$p.adjust),
    ,
    drop = FALSE
  ]

  top <- head(significant, 15)

  plot_df <- top
  plot_df$direction <- ifelse(
    plot_df$NES >= 0,
    "Positive NES",
    "Negative NES"
  )

  plot_df$Description <- factor(
    plot_df$Description,
    levels = plot_df$Description[order(plot_df$NES)]
  )

  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(
      x = Description,
      y = NES,
      fill = direction
    )
  ) +
    ggplot2::geom_col() +
    ggplot2::coord_flip() +
    ggplot2::labs(
      title = "Significant GO Biological Process pathways",
      subtitle = "Ranked GSEA; BH-adjusted p-value < 0.05",
      x = NULL,
      y = "Normalized Enrichment Score (NES)",
      fill = "Enrichment direction"
    ) +
    theme_bio()

  f <- register_plot(ctx, "25_gsea_bar", p, 9, 6)

  display_cols <- intersect(
    c(
      "ID", "Description", "setSize", "NES",
      "pvalue", "p.adjust", "qvalue",
      "rank", "core_enrichment"
    ),
    names(top)
  )

  top_table <- top[, display_cols, drop = FALSE]

  add_section(
    ctx,
    25,
    "GO Biological Process GSEA",
    c(
      paste0(
        "Ranked GSEA was performed on ",
        ctx$gsea_metadata$unique_entrez_genes,
        " uniquely mapped genes using the DESeq2 Wald statistic."
      ),
      paste0(
        nrow(significant),
        " GO terms passed the BH-adjusted p-value threshold of 0.05."
      ),
      paste0(
        "Top enriched term: **",
        as.character(top$Description[1]),
        "** (NES = ",
        format(top$NES[1], digits = 3),
        "; adjusted p-value = ",
        format(top$p.adjust[1], digits = 3),
        ")."
      ),
      "Positive and negative NES indicate enrichment at opposite ends of the ranked gene list.",
      "Full results are available in `tables/gsea_results.csv`."
    ),
    figs = f,
    tables = list(
      list(
        caption = "Top 15 significant GO Biological Process pathways",
        df = top_table
      )
    )
  )

  invisible(NULL)
}
