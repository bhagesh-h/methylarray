# Builds the test fixture in this folder: Rscript make_fixture.R <this folder>
# 60 simulated arrays that are mixtures of four cell types (Dirichlet fractions). Of 3,000 CpGs,
# 300 differ between the cell types; 500 follow the plate (a batch effect, which the
# control-probe PC tracks) and 20 follow sex. S1 to S5 are used alone in the test with few arrays.
suppressPackageStartupMessages({ library(SummarizedExperiment); library(HDF5Array) })
out <- commandArgs(TRUE)[1]
set.seed(7)
n <- 60; m <- 3000; types <- c("A", "B", "C", "D")
samples <- sprintf("S%02d", seq_len(n)); cpgs <- sprintf("cg%08d", seq_len(m))
g <- matrix(rgamma(n * 4, shape = rep(c(6, 3, 2, 1), each = n)), n); fractions <- g / rowSums(g)
colnames(fractions) <- paste0("lineage_", types)
means <- matrix(runif(m, 0.05, 0.95), m, 4)
means[1:300, ] <- pmin(pmax(0.5 + matrix(rnorm(1200, 0, 0.2), 300), 0.02), 0.98)
beta <- means %*% t(fractions)
plate <- rep(c(-1, 0, 1), length.out = n); sex <- rep(c("female", "male"), each = n / 2)
beta[301:800, ] <- beta[301:800, ] + outer(rnorm(500, 0, 0.03), plate)
beta[801:820, ] <- beta[801:820, ] + outer(rep(0.1, 20), as.numeric(sex == "male"))
beta <- pmin(pmax(beta + matrix(rnorm(m * n, 0, 0.02), m), 0.001), 0.999)
dimnames(beta) <- list(cpgs, samples)
beta[cbind(sample(m, 200), sample(n, 200, TRUE))] <- NA
se <- SummarizedExperiment(assays = list(beta = beta), rowData = DataFrame(chr = rep(c("chr1", "chr2", "chrX"), c(2000, 900, 100)), row.names = cpgs))
saveHDF5SummarizedExperiment(se, dir = file.path(out, "test_se"), replace = TRUE)
saveHDF5SummarizedExperiment(se[, 1:5], dir = file.path(out, "test_se_small"), replace = TRUE)
write <- function(x, file) write.table(x, file.path(out, file), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
write(data.frame(sample = samples, plate = c("P1", "P2", "P3")[plate + 2], batch = "", reported_age = sample(20:80, n, TRUE)), "samples.tsv")
write(data.frame(sample = samples, status = "PASS", predicted_sex_minfi = sex), "sample_qc.tsv")
write(data.frame(sample = samples, ctrl_PC1 = round(plate + rnorm(n, 0, 0.05), 4), ctrl_PC2 = round(rnorm(n), 4)), "ctrl_pcs.tsv")
write(data.frame(sample = samples, round(fractions, 4)), "cell_fractions.tsv")
