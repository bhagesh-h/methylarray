# Builds the simulated test fixture in this folder: beta values of 4,000 CpGs in 41
# arrays, cell fractions, the probe annotation, the probes removed by the probe
# filter and a table of signatures. All values are random and describe no study.
#   process   30 CpGs that follow one hidden process, half of them downwards
#   cells     30 CpGs that follow the B cell fraction
#   unrelated 30 CpGs that follow nothing
#   weighted  20 CpGs with weights: one under its 450K name, two not on the array
#   absent    CpGs that are not on the array
# S41 failed sample QC.
#   Rscript make_fixture.R <this folder>
suppressPackageStartupMessages({ library(SummarizedExperiment); library(HDF5Array); library(data.table) })
out <- commandArgs(TRUE)[1]
set.seed(19)
n <- 4000
arrays <- 41
samples <- paste0("S", seq_len(arrays))
ids <- sprintf("cg%08d", seq_len(n))
level <- runif(n, 0.05, 0.95)
b_cells <- runif(arrays, 0.02, 0.2)
hidden <- rnorm(arrays)
direction <- rep(c(1, -1), 15)
noise <- matrix(rnorm(n * arrays, 0, 0.02), n, arrays)
beta <- level + noise
beta[1:30, ] <- beta[1:30, ] + 0.02 * outer(direction, hidden)
beta[31:60, ] <- beta[31:60, ] + outer(rep(1, 30), 0.02 * as.vector(scale(b_cells)))
beta <- pmin(pmax(beta, 0.001), 0.999)
beta[sample(length(beta), 300)] <- NA
probes <- paste0(ids, "_TC11")
dimnames(beta) <- list(probes, samples)
se <- SummarizedExperiment(assays = list(beta = beta), colData = DataFrame(sample = samples, row.names = samples), rowData = DataFrame(probe_id = probes, row.names = probes))
saveHDF5SummarizedExperiment(se, dir = file.path(out, "test_se"), replace = TRUE)
writeLines(samples[-arrays], file.path(out, "retained.txt"))
gz <- function(table, file) { con <- gzfile(file.path(out, file), "w"); write.table(table, con, sep = "\t", quote = FALSE, row.names = FALSE, na = ""); close(con) }
gz(data.table(probe_id = probes, cpg_id = ids, epicv1_id = ifelse(ids == ids[91], NA, ids), hm450_id = ifelse(ids == ids[91], "cg90000091", ids)), "annotation.tsv.gz")
gz(data.table(probe_id = probes[c(1:3, 200:300)], first_reason = "snp", reasons = "snp"), "exclusions.tsv.gz")
others <- matrix(runif(arrays * 5, 0.02, 0.2), arrays, 5, dimnames = list(NULL, paste0("lineage_", c("NK", "CD4T", "CD8T", "Mono", "Eos"))))
fwrite(data.table(sample = samples, lineage_B = b_cells, others, lineage_Gran = 1 - b_cells - rowSums(others)), file.path(out, "cell_fractions.tsv"), sep = "\t")
fwrite(rbind(data.table(signature = "process", cpg = ids[1:30], weight = NA, direction = direction),
             data.table(signature = "cells", cpg = ids[31:60], weight = NA, direction = 1),
             data.table(signature = "unrelated", cpg = ids[61:90], weight = NA, direction = rep(c(1, -1), 15)),
             data.table(signature = "weighted", cpg = c("cg90000091", ids[92:108], "cg99999998", "cg99999999"), weight = seq(-2, 1.8, by = 0.2), direction = NA),
             data.table(signature = "absent", cpg = c("cg99999996", "cg99999997"), weight = NA, direction = 1)), file.path(out, "signatures.tsv"), sep = "\t", na = "")
fwrite(data.table(signature = "process", cpg = ids[c(1, 1, 2)], direction = c(1, -1, 1)), file.path(out, "signatures_conflict.tsv"), sep = "\t")
