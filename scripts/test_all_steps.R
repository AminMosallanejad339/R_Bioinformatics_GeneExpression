source("config.R")
source("R/helpers.R")
source("R/steps.R")
source("R/pipeline.R")
ctx <- new.env()
ctx$cfg <- cfg
for (i in 1:24) {
  cat(sprintf("--- step %02d ---\n", i))
  tryCatch({
    get(sprintf("step%02d", i))(ctx)
    cat("OK\n")
  }, error = function(e) {
    cat("ERROR:", conditionMessage(e), "\n")
    quit(status = 1)
  })
}
cat("\nAll 24 stages completed.\n")