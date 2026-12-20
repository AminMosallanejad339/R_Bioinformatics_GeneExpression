source("R/steps.R", encoding = "UTF-8")

set.seed(2026)
n <- 6
ng <- 300
patients <- paste0("P", 1:n)
samples <- c(paste0("N", 1:n), paste0("T", 1:n))

base <- matrix(rnbinom(ng*n, mu=100, size=10), ng)
tumor <- matrix(rnbinom(ng*n, mu=100, size=10), ng)
tumor[1:30,] <- matrix(rnbinom(30*n, mu=250, size=10), 30)

counts <- cbind(base, tumor)
rownames(counts) <- paste0("ENSG", 1:ng)
colnames(counts) <- samples

meta <- data.frame(
  sample=samples,
  group=factor(c(rep("Normal",n),rep("Tumor",n)),
               levels=c("Normal","Tumor")),
  patient=rep(patients,2)
)

logcpm <- log2(sweep(counts,2,colSums(counts),"/")*1e6+1)

ctx <- new.env()
ctx$cfg <- list(
  de_method="deseq2",
  control_level="Normal",
  case_level="Tumor",
  patient_col="patient"
)
ctx$counts_f <- counts
ctx$logcpm <- logcpm
ctx$meta <- meta
ctx$group <- meta$group
ctx$is_case <- meta$group=="Tumor"

add_section <- function(ctx, ...) invisible(NULL)

step12(ctx)

cat("\n--- ACTUAL MODEL DESIGN ---\n")
print(DESeq2::design(ctx$dds))

cat("\n--- STORED DESIGN LABEL ---\n")
print(ctx$de_design)

cat("\n--- RESULT DIMENSIONS ---\n")
print(dim(ctx$res))

stopifnot(
  paste(deparse(DESeq2::design(ctx$dds)), collapse="") == "~patient + group",
  nrow(ctx$res)==ng,
  all(c("gene","log2FC","p_value","padj") %in% names(ctx$res))
)

cat("\nPASS: paired DESeq2 model verified\n")
