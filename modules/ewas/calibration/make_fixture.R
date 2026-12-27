# Simulated data for the statistical checks of the association step: 80 arrays x
# 4,000 CpGs whose M-values depend on the cell composition (half of the CpGs), the
# plate (a third) and noise with a different variance for every CpG.
#   null01 to null10  follow a cell fraction and noise, and no CpG directly: a model
#                     that holds the cell fractions must find nothing, a model
#                     without them finds the CpGs that differ between cell types
#   exposure          changes the 200 CpGs of planted.tsv by 0.02 to 0.05 in beta
#                     per standard deviation, half of them up and half down
# The values are random; they do not describe any study.
#   Rscript make_fixture.R <this folder>
suppressPackageStartupMessages({ library(SummarizedExperiment); library(HDF5Array) })
out <- commandArgs(TRUE)[1]
set.seed(2024)
n <- 80; p <- 4000
samples <- sprintf("S%02d", seq_len(n))
cpgs <- sprintf("cg%08d", seq_len(p))
write_tsv <- function(x, name) write.table(x, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "")

lineages <- c(Gran = 60, CD4T = 14, CD8T = 9, Mono = 7, B = 5, NK = 5)
cells <- sapply(lineages, function(a) rgamma(n, a / 2))
cells <- cells / rowSums(cells)
plate <- rep(sprintf("P%d", 1:4), length.out = n)
sex <- sample(rep(c("female", "male"), length.out = n))
age <- round(runif(n, 30, 75), 1)

baseline <- ifelse(runif(p) < 0.5, rnorm(p, -2.5, 0.8), rnorm(p, 2, 0.8))
noise_sd <- sqrt(0.06 * 6 / rchisq(p, 6))
by_cell <- matrix(rnorm(p * 6, 0, 2) * (runif(p) < 0.5), p)
by_plate <- matrix(rnorm(p * 4, 0, 0.15) * (runif(p) < 1 / 3), p)
mvalue <- baseline + by_cell %*% t(scale(cells, scale = FALSE)) + by_plate[, match(plate, sprintf("P%d", 1:4))] +
    matrix(rnorm(n * p), p) * noise_sd
beta <- 2^mvalue / (1 + 2^mvalue)

exposure <- as.numeric(scale(rnorm(n)))
planted <- sort(sample(which(rowMeans(beta) > 0.15 & rowMeans(beta) < 0.85), 200))
effect <- runif(200, 0.02, 0.05) * rep(c(1, -1), 100)
beta[planted, ] <- pmin(pmax(beta[planted, ] + outer(effect, exposure), 0.005), 0.995)
beta <- round(beta, 4)
beta[] <- pmin(pmax(beta, 0.001), 0.999)
mvalue <- round(log2(beta / (1 - beta)), 3)
dimnames(beta) <- dimnames(mvalue) <- list(cpgs, samples)

se <- SummarizedExperiment(
    assays = list(beta = beta, mvalue = mvalue),
    colData = DataFrame(sample = samples, row.names = samples),
    rowData = DataFrame(cpg_id = cpgs, chr = paste0("chr", rep(1:20, each = p / 20)), pos = rep(seq(1e5, by = 5000, length.out = p / 20), 20),
                        gene = NA_character_, gene_group = NA_character_, cgi_relation = NA_character_, row.names = cpgs)
)
saveHDF5SummarizedExperiment(se, dir = file.path(out, "test_se"), replace = TRUE, level = 9)

nulls <- sapply(1:10, function(i) round(0.6 * as.numeric(scale(cells[, 1 + (i - 1) %% 5])) + rnorm(n, 0, 0.8), 4))
colnames(nulls) <- sprintf("null%02d", 1:10)
write_tsv(data.frame(sample = samples, exposure = round(exposure, 4), nulls), "phenotypes.tsv")
write_tsv(data.frame(cpg_id = cpgs[planted], effect = round(effect, 4)), "planted.tsv")
write_tsv(data.frame(sample = samples, plate = plate, sentrix_row = rep(paste0("R0", 1:8), length.out = n), reported_age = age), "samples.tsv")
write_tsv(data.frame(sample = samples, status = "PASS", predicted_sex_minfi = sex), "sample_qc.tsv")
write_tsv(data.frame(sample = samples, setNames(as.data.frame(round(cells, 5)), paste0("lineage_", colnames(cells)))), "cell_fractions.tsv")

model <- function(name, trait, covariates) {
    writeLines(sprintf('{ "name": "%s", "trait": "%s", "trait_type": "continuous", "transform": "zscore", "covariates": [%s], "min_n": 20, "skip_dmr": true, "skip_enrichment": true }',
                       name, trait, paste0('"', covariates, '"', collapse = ", ")), file.path(out, paste0("model_", name, ".json")))
}
held <- c("reported_age", "@sex", "@cells", "plate")
for (trait in c("exposure", colnames(nulls))) model(trait, trait, held)
model("confounded", "null01", setdiff(held, "@cells"))
cat("fixture written\n")
