#!/usr/bin/env Rscript
#
# The genotypes of the SNP probes of the array against the epigenetic clocks (as
# age acceleration) and DNA methylation scores, on the arrays that passed sample
# QC. Exploratory: the array has about 60 of these SNPs, chosen to tell people
# apart and not for their biology.
#   - genotype: 0, 1 or 2 copies of the methylated allele (ewastools SNP betas),
#     an additive effect in a linear model of the measure in SD
#   - held: sex, reported age and, when they exist, the genetic ancestry components
#   - SNPs with fewer than --min_carriers carriers of the rarer allele (one or two
#     copies) among the arrays of a test are left out
#   - q: Benjamini-Hochberg over all SNPs and measures
#   - detectable: the smallest effect per allele (in SD of the measure) that the
#     test finds with a power of 80% at 0.05 / number of tests
# Only aggregates are written, never the genotypes of single arrays.
#

prefix <- "${prefix}"
values_file <- "${values}"
genotypes_file <- "${genotypes}"
ancestry_file <- "${ancestry_pcs}"

defaults <- list(min_carriers = "10", min_n = "20")
parse_args <- function(x, defaults) {
    tokens <- strsplit(trimws(x), "[[:space:]]+")[[1]]
    tokens <- tokens[nzchar(tokens)]
    if (length(tokens) %% 2 != 0) stop("ext.args must be pairs of '--name value': ", x)
    opts <- defaults
    for (i in seq_len(length(tokens) / 2) * 2 - 1) {
        name <- sub("^--", "", tokens[i])
        if (!name %in% names(defaults)) stop("Unknown option in ext.args: ", tokens[i])
        opts[[name]] <- tokens[i + 1]
    }
    opts
}
opts <- parse_args("${task.ext.args ?: ''}", defaults)
min_carriers <- as.integer(opts[["min_carriers"]])
min_n <- as.integer(opts[["min_n"]])
writeLines(c('"${task.process}":', paste0("    R: ", getRversion())), "versions.yml")

read_table <- function(file) read.delim(file, check.names = FALSE, na.strings = c("", "NA"), stringsAsFactors = FALSE)
values <- read_table(values_file)
genotypes <- read_table(genotypes_file)
genotypes <- genotypes[match(values[["sample"]], genotypes[["sample"]]), , drop = FALSE]
snps <- setdiff(names(genotypes), "sample")
measures <- grep("^measure:", names(values), value = TRUE)

# Covariates that vary and are known for most arrays; an unknown one would cost the arrays
held <- data.frame(sex = values[["men"]], age = as.numeric(values[["age"]]))
if (nzchar(ancestry_file)) {
    pcs <- read_table(ancestry_file)
    pcs <- pcs[match(values[["sample"]], pcs[["sample"]]), setdiff(names(pcs), "sample"), drop = FALSE]
    held <- cbind(held, pcs)
}
usable <- vapply(held, function(v) mean(!is.na(v)) >= 0.8 && length(unique(v[!is.na(v)])) > 1, logical(1))
held <- held[usable]

test_pair <- function(snp, measure) {
    d <- data.frame(y = as.numeric(values[[measure]]), dosage = as.numeric(genotypes[[snp]]))
    d <- cbind(d, held)
    d <- d[complete.cases(d), , drop = FALSE]
    allele <- mean(d[["dosage"]]) / 2
    carriers <- if (nrow(d) == 0) 0 else if (allele <= 0.5) sum(d[["dosage"]] > 0) else sum(d[["dosage"]] < 2)
    if (nrow(d) < max(min_n, ncol(d) + 5) || carriers < min_carriers || length(unique(d[["dosage"]])) < 2 || !isTRUE(sd(d[["y"]]) > 0)) return(NULL)
    d[["y"]] <- as.numeric(scale(d[["y"]]))
    fit <- lm(y ~ ., data = d)
    table <- summary(fit)[["coefficients"]]
    if (!"dosage" %in% rownames(table)) return(NULL)
    data.frame(snp = snp, measure = sub("^measure:", "", measure), n = nrow(d), carriers = carriers, allele_frequency = round(allele, 3),
               estimate = signif(table["dosage", "Estimate"], 4), se = signif(table["dosage", "Std. Error"], 4), p = signif(table["dosage", "Pr(>|t|)"], 4))
}
pairs <- expand.grid(snp = snps, measure = measures, stringsAsFactors = FALSE)
results <- do.call(rbind, Map(test_pair, pairs[["snp"]], pairs[["measure"]]))
if (is.null(results)) {
    results <- data.frame(snp = character(), measure = character(), n = integer(), carriers = integer(), allele_frequency = numeric(),
                          estimate = numeric(), se = numeric(), p = numeric())
}
results[["q"]] <- signif(p.adjust(results[["p"]], "BH"), 4)
results[["detectable"]] <- signif((qnorm(1 - 0.025 / max(1, nrow(results))) + qnorm(0.8)) * results[["se"]], 3)
results <- results[order(results[["p"]], results[["snp"]], results[["measure"]]), ]
write.table(results, paste0(prefix, "_genotypes.tsv"), sep = "\\t", quote = FALSE, row.names = FALSE, na = "")

write.table(data.frame(
    metric = c("snps", "snps_tested", "measures", "tests", "q_below_0.05", "median_detectable", "held"),
    value = c(length(snps), length(unique(results[["snp"]])), length(unique(results[["measure"]])), nrow(results), sum(results[["q"]] < 0.05),
              if (nrow(results) > 0) signif(median(results[["detectable"]]), 3) else NA, paste(names(held), collapse = ", "))
), paste0(prefix, "_genotypes_summary.tsv"), sep = "\\t", quote = FALSE, row.names = FALSE, na = "")
