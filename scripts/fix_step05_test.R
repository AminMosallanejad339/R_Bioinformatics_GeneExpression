p <- "scripts/rewrite_step05_paired.R"
s <- paste(readLines(p, warn = FALSE), collapse = "\n")

old <- '  if (incomplete) meta <- meta[-4, , drop = FALSE]\n'
new <- paste0(
  old,
  '  if (!paired) meta$patient <- NULL\n'
)

if (!grepl(old, s, fixed = TRUE))
  stop("Could not locate make_ctx metadata setup.")

s <- sub(old, new, s, fixed = TRUE)
writeLines(enc2utf8(s), p, useBytes = TRUE)
