meta <- read.csv(
  "data/GSE103001/processed/metadata.csv",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

cat("\n--- METADATA COLUMNS ---\n")
print(names(meta))

cat("\n--- FIRST ROWS ---\n")
print(head(meta, 4))

cat("\n--- GROUP COUNTS ---\n")
print(table(meta$group, useNA = "ifany"))

cat("\n--- PATIENT PAIR CHECK ---\n")
print(table(meta$patient, meta$group))

stopifnot(
  all(c("sample_id", "group", "patient") %in% names(meta)),
  nrow(meta) == 44,
  length(unique(meta$patient)) == 22,
  all(table(meta$patient, meta$group) == 1)
)

cat("\nPASS: GSE103001 metadata is ready for paired analysis\n")
