path <- "R/steps.R"
src <- paste(readLines(path, encoding = "UTF-8", warn = FALSE), collapse = "\n")

new_step <- '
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
'

pattern <- "(?s)#### STEP 05 ####\\s*step05 <- function\\(ctx\\) \\{.*?(?=#### STEP 06 ####)"
if (!grepl(pattern, src, perl = TRUE))
  stop("Could not locate the complete STEP 05 function.")

updated <- sub(pattern, paste0(new_step, "\n\n"), src, perl = TRUE)
if (identical(updated, src))
  stop("STEP 05 replacement did not modify the file.")

writeLines(enc2utf8(updated), path, useBytes = TRUE)

parsed <- parse(path, encoding = "UTF-8")
step_expr <- NULL
for (e in parsed) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      identical(e[[2]], as.name("step05"))) {
    step_expr <- e
    break
  }
}
if (is.null(step_expr)) stop("step05 function not found after rewrite.")

test_env <- new.env(parent = globalenv())
test_env$add_section <- function(ctx, ...) invisible(NULL)
eval(step_expr, envir = test_env)

make_ctx <- function(paired = TRUE, incomplete = FALSE) {
  samples <- c("N1", "N2", "T1", "T2")
  meta <- data.frame(
    sample_id = samples,
    patient = c("P1", "P2", "P1", "P2"),
    group = c("Normal", "Normal", "Tumor", "Tumor"),
    stringsAsFactors = FALSE
  )
  if (incomplete) meta <- meta[-4, , drop = FALSE]
  if (!paired) meta$patient <- NULL

  counts <- data.frame(
    gene_id = c("ENSG1", "ENSG2", "ENSG3"),
    N1 = c(10, 20, 30), N2 = c(12, 22, 32),
    T1 = c(15, 25, 35), T2 = c(17, 27, 37),
    check.names = FALSE
  )

  cfg <- list(
    sample_col = "sample_id", group_col = "group",
    control_level = "Normal", case_level = "Tumor"
  )

  list(cfg = cfg, counts_raw = counts, meta_raw = meta)
}

# Test 1: valid paired data
ctx1 <- make_ctx()
test_env$step05(ctx1)
stopifnot(
  nrow(ctx1$meta) == 4,
  identical(ctx1$meta$patient, c("P1", "P2", "P1", "P2")),
  all(ctx1$chk$status == "PASS")
)

# Test 2: incomplete pair must fail
ctx2 <- make_ctx(incomplete = TRUE)
err <- tryCatch({
  test_env$step05(ctx2)
  NULL
}, error = function(e) conditionMessage(e))
stopifnot(!is.null(err), grepl("Common samples|Complete paired", err))

# Test 3: unpaired demo remains supported
ctx3 <- make_ctx(paired = FALSE)
test_env$step05(ctx3)
stopifnot(
  nrow(ctx3$meta) == 4,
  !any(names(ctx3$meta) == "patient"),
  all(ctx3$chk$status == "PASS")
)

cat("PASS: R syntax check\n")
cat("PASS: valid paired-data test\n")
cat("PASS: incomplete-pair rejection test\n")
cat("PASS: unpaired Demo compatibility test\n")
