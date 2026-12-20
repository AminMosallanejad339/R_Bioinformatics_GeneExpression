s <- readLines("scripts/rewrite_step05_paired.R", warn = FALSE)
a <- grep("make_ctx <- function", s)
if (length(a) != 1) stop("make_ctx definition not found.")
cat(paste(sprintf("%03d: %s", a:min(length(s), a + 45),
                  s[a:min(length(s), a + 45)]),
          collapse = "\n"))
