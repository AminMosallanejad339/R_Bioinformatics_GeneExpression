# تولید داده «نمونه/ساختگی» برای تست پایپلاین (واقعی نیست!)
set.seed(1)
n_genes <- 2000; n_per <- 6
genes <- c("IL6","TNF","IL1B","CXCL8","CCL2","NFKBIA","PTGS2","ICAM1","GAPDH","ACTB",
           sprintf("GENE%04d", seq_len(n_genes - 10)))
samples <- c(sprintf("Ctrl_%d", 1:n_per), sprintf("Trt_%d", 1:n_per))
group   <- rep(c("Control","Treated"), each = n_per)
base_mu <- 2^rnorm(n_genes, mean = 5, sd = 2.2)
base_mu[genes == "GAPDH"] <- 5000; base_mu[genes == "ACTB"] <- 8000
lfc <- rep(0, n_genes)
up   <- c(1:8, sample(11:n_genes, 120)); down <- sample(11:n_genes, 120)
lfc[up] <- runif(length(up), 1, 3); lfc[down] <- -runif(length(down), 1, 2.5)
lfc[1] <- 3.2
depth <- c(runif(n_per, .8, 1.2), runif(n_per, .8, 1.2))
counts <- sapply(seq_along(samples), function(j) {
  mu <- base_mu * 2^(lfc * (group[j] == "Treated")) * depth[j]
  rnbinom(n_genes, mu = mu, size = 20)
})
dimnames(counts) <- list(genes, samples)
dir.create("data", showWarnings = FALSE)
write.csv(data.frame(gene = genes, counts, check.names = FALSE), "data/counts.csv", row.names = FALSE)
write.csv(data.frame(sample = samples, group = group, batch = rep(c("A","B"), n_per)),
          "data/metadata.csv", row.names = FALSE)
cat("Demo data written to data/\n")
