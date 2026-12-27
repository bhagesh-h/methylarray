# Simulated results of three preprocessing methods for the tests of METHODS_CONCORDANCE.
# 13 arrays: S01 to S08 one array each, and the second arrays S01b to S05b of five people.
# S08 failed sample QC with sesame only, so no method analyses it.
#   minfi   true beta values with a little noise
#   sesame  0.03 higher everywhere, more noise between replicates, lacks the CpGs cg0001 to cg0100
#   enmix   like minfi, lacks the CpGs cg0051 to cg0150
# Clock A is 2 years higher with sesame; clock B is the same with every method.
suppressPackageStartupMessages({ library(SummarizedExperiment); library(HDF5Array) })
set.seed(11)
people <- sprintf("S%02d", 1:8)
arrays <- c(people, paste0(people[1:5], "b"))
person <- sub("b$", "", arrays)
n_cpg <- 1000
cpgs <- sprintf("cg%04d", seq_len(n_cpg))
centre <- runif(n_cpg, 0.15, 0.8)
spread <- rep(c(0.005, 0.03, 0.08), length.out = n_cpg)
truth <- centre + matrix(rnorm(n_cpg * 8), n_cpg) * spread
truth <- truth[, match(person, people)]
make <- function(shift, noise) {
    x <- truth + shift + matrix(rnorm(length(truth), sd = noise), n_cpg)
    x <- pmin(pmax(x, 0.001), 0.999)
    dimnames(x) <- list(cpgs, arrays)
    x
}
data <- list(minfi = make(0, 0.01), sesame = make(0.03, 0.03), enmix = make(0, 0.01))
absent <- list(minfi = character(), sesame = cpgs[1:100], enmix = cpgs[51:150])
data[["minfi"]][200, 1] <- NA
retained <- people[1:7]
save <- function(x, rows, dir) {
    saveHDF5SummarizedExperiment(SummarizedExperiment(list(beta = x), rowData = DataFrame(cpg_id = sub("_.*", "", rows), row.names = rows)), dir, replace = TRUE)
}
ages <- 30 + 4 * seq_along(people)
for (method in names(data)) {
    dir.create(method, showWarnings = FALSE)
    x <- data[[method]]
    probes <- x
    rownames(probes) <- paste0(cpgs, "_TC21")
    save(probes, rownames(probes), file.path(method, paste0(method, "_se")))
    kept <- setdiff(cpgs, absent[[method]])
    save(x[kept, retained], kept, file.path(method, paste0(method, "_filtered_se")))
    write.table(data.frame(step = c("start", "detection", "report_only_x"), removed = c(0, length(absent[[method]]), 0), remaining = c(n_cpg, length(kept), length(kept)), n_with_reason = c(0, length(absent[[method]]), 0)),
                file.path(method, paste0(method, "_filtered_attrition.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
    failed <- method == "sesame"
    qc <- data.frame(sample = arrays, status = ifelse(arrays == "S08", "FAIL", ifelse(arrays %in% retained, "PASS", "REPLICATE")), reasons = "", status_method = ifelse(arrays == "S08" & failed, "FAIL", "PASS"),
                     frac_detected = ifelse(arrays == "S08" & failed, 0.8, 0.99), inferred_donor = match(person, people), replicate_group = ifelse(person %in% people[1:5], paste0("D", person), ""))
    qc[[paste0("predicted_sex_", method)]] <- "female"
    write.table(qc, file.path(method, "sample_qc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    b <- 40 + seq_len(7) + 0.3 * c(1, -1, 0, 1, 0, -1, 0)
    a <- ages[1:7] + c(1, -2, 0, 2, -1, 1, 0) + (if (failed) 2 else 0) + rnorm(7, sd = 0.1)
    write.table(data.frame(sample = retained, age = ages[1:7], ClockA = round(a, 3), ClockB = b, eaa_ClockA = round(resid(lm(a ~ ages[1:7])), 4)), file.path(method, "clocks.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    neu <- 0.5 + 0.03 * c(1, 2, 3, 0, 1, 2, 4) + (if (failed) 0.02 else 0) + rnorm(7, sd = 0.002)
    write.table(data.frame(sample = retained, lineage_Gran = round(neu, 4), lineage_B = round(1 - neu, 4), sum_cent12 = 1), file.path(method, "cell_fractions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}
