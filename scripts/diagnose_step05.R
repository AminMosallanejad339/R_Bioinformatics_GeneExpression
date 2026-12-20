s <- readLines("scripts/rewrite_step05_paired.R", warn = FALSE)
cat(grep("paired <-|patient_col|aligned\\$patient|make_ctx\\(paired",
         s, value = TRUE), sep = "\n")

cat("\n--- STEP 05 IN PROJECT ---\n")
p <- parse("R/steps.R")
e <- Filter(function(x)
  is.call(x) &&
  identical(x[[1]], as.name("<-")) &&
  identical(x[[2]], as.name("step05")),
  as.list(p))
cat("step05 definitions:", length(e), "\n")
