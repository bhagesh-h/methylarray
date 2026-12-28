#!/usr/bin/env Rscript
#
# Variance partitioning (variancePartition; Hoffman and Schadt 2016) of the
# --variance_partition_cpgs most variable CpGs (M-values, complete in every
# array) of the filtered data: for each CpG, the share of its variance explained
# by each technical and biological variable, from one linear mixed model with
# the categorical variables as random effects (DNA plate, BeadChip, Sentrix row,
# batch, sex) and the continuous ones as fixed effects (age, five cell lineages
# with granulocytes as the reference), as the package recommends. lme4 fits the
# models and calcVarPart of the package gives the shares. A variable is
# used when it has at least two values; a categorical one also needs fewer
# levels than half the arrays. Arrays missing a used variable are left out, and
# a variable missing in more than 10% of the arrays is not used.
#

prefix <- "${prefix}"
se_dir <- "${se}"
samples_file <- "${samples}"
sample_qc_file <- "${sample_qc}"
cells_file <- "${cell_fractions}"

defaults <- list(n_cpgs = "20000", cores = "${task.cpus}")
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
n_cpgs <- as.integer(opts[["n_cpgs"]])
cores <- max(1L, as.integer(opts[["cores"]]))

Sys.setenv(HOME = getwd())
suppressPackageStartupMessages({
    library(SummarizedExperiment)
    library(HDF5Array)
    library(lme4)
    library(variancePartition)
    library(BiocParallel)
    library(data.table)
})
writeLines(c('"${task.process}":',
    paste0("    variancePartition: ", packageVersion("variancePartition")),
    paste0("    lme4: ", packageVersion("lme4")),
    paste0("    HDF5Array: ", packageVersion("HDF5Array"))), "versions.yml")
set.seed(1)

read_table <- function(file) {
    if (!nzchar(file) || !file.exists(file) || file.info(file)[["size"]] == 0) return(NULL)
    fread(file, na.strings = c("", "NA"), integer64 = "character")
}

se <- loadHDF5SummarizedExperiment(se_dir)
arrays <- colnames(se)
mvalue <- as.matrix(assay(se, "mvalue"))
mvalue <- mvalue[rowSums(is.na(mvalue)) == 0, , drop = FALSE]
variances <- matrixStats::rowVars(mvalue)
top <- order(-variances)[seq_len(min(n_cpgs, nrow(mvalue)))]
mvalue <- mvalue[top, , drop = FALSE]

# Variables of every array
samples <- read_table(samples_file)
samples <- samples[match(arrays, sample)]
info <- data.frame(row.names = arrays)
categorical <- character()
continuous <- character()
add <- function(name, values, type) {
    values[values %in% ""] <- NA
    if (mean(is.na(values)) > 0.1) return(invisible(NULL))
    ok <- values[!is.na(values)]
    if (type == "categorical") {
        levels <- length(unique(ok))
        if (levels < 2 || levels >= length(arrays) / 2) return(invisible(NULL))
        info[[name]] <<- factor(values)
        categorical <<- c(categorical, name)
    } else {
        values <- suppressWarnings(as.numeric(values))
        if (sum(!is.na(values)) < 3 || var(values, na.rm = TRUE) == 0) return(invisible(NULL))
        info[[name]] <<- values
        continuous <<- c(continuous, name)
    }
}
if ("plate" %in% names(samples)) add("plate", as.character(samples[["plate"]]), "categorical")
if ("sentrix_id" %in% names(samples)) add("beadchip", as.character(samples[["sentrix_id"]]), "categorical")
if ("sentrix_position" %in% names(samples)) add("sentrix_row", substr(samples[["sentrix_position"]], 1, 3), "categorical")
if ("batch" %in% names(samples)) add("batch", as.character(samples[["batch"]]), "categorical")
sex <- if ("reported_sex" %in% names(samples)) as.character(samples[["reported_sex"]]) else rep(NA_character_, length(arrays))
sample_qc <- read_table(sample_qc_file)
predicted_column <- if (is.null(sample_qc)) NA else grep("^predicted_sex_", names(sample_qc), value = TRUE)[1]
if (!is.na(predicted_column)) {
    predicted <- c(male = "M", female = "F")[sample_qc[[predicted_column]][match(arrays, sample_qc[["sample"]])]]
    sex <- ifelse(sex %in% c("M", "F"), sex, predicted)
}
add("sex", sex, "categorical")
if ("reported_age" %in% names(samples)) add("age", samples[["reported_age"]], "continuous")
cells <- read_table(cells_file)
if (!is.null(cells)) {
    for (lineage in setdiff(grep("^lineage_", names(cells), value = TRUE), "lineage_Gran")) {
        add(sub("^lineage_", "cells_", lineage), cells[[lineage]][match(arrays, cells[["sample"]])], "continuous")
    }
}
keep <- complete.cases(info)
info <- info[keep, , drop = FALSE]
mvalue <- mvalue[, keep, drop = FALSE]
# Variables that still vary in these arrays
varies <- function(name) length(unique(info[[name]])) > 1
categorical <- Filter(varies, categorical)
continuous <- Filter(varies, continuous)
used <- c(continuous, categorical)
if (length(used) == 0 || nrow(info) < 10 || nrow(info) <= length(used) + 5) {
    # Too few arrays for the mixed models: empty tables with a note
    # fwrite writes an incomplete gzip stream for a table without rows
    gz <- gzfile(paste0(prefix, ".tsv.gz"), "w")
    writeLines("cpg_id\\tresidual", gz)
    close(gz)
    fwrite(data.table(variable = NA_character_, type = NA_character_, median = NA_real_, mean = NA_real_, q90 = NA_real_,
                      cpgs_over_10 = NA_integer_, arrays = nrow(info), cpgs = 0L, formula = NA_character_,
                      note = sprintf("not run: %d arrays with complete variables (%s); at least 10, and 6 more than the variables, are needed",
                                     nrow(info), if (length(used) == 0) "none" else paste(used, collapse = ", "))),
           paste0(prefix, "_summary.tsv"), sep = "\\t", na = "")
    quit(save = "no")
}
# A continuous variable that follows from the others is left out
if (length(continuous) > 1) {
    independent <- qr(scale(as.matrix(info[continuous])))
    continuous <- continuous[sort(independent[["pivot"]][seq_len(independent[["rank"]])])]
}
# In SD units: the shares of variance stay the same, and the fits do not suffer from variables
# on very different scales (years of age, cell fractions)
info[continuous] <- lapply(info[continuous], function(x) as.numeric(scale(x)))
terms <- c(continuous, if (length(categorical) > 0) sprintf("(1|%s)", categorical))
form <- as.formula(paste("~", paste(terms, collapse = " + ")))
message("Formula: ", paste(deparse(form), collapse = ""), "; ", nrow(info), " arrays, ", nrow(mvalue), " CpGs")

# One model per CpG, fitted from several starting values of the random effects, and the fit with
# the highest likelihood is kept: with few arrays, or with variables that go together (sex and
# plate), the likelihood can have more than one maximum and a single start can end in the lower
# one. fitExtractVarPartModel starts every CpG from the fit of the first one.
model <- update(form, y ~ .)
info[["y"]] <- mvalue[1, ]
if (length(categorical) > 0) {
    n_random <- length(categorical)
    starts <- c(list(rep(1, n_random), rep(0.1, n_random)),
                if (n_random > 1) lapply(seq_len(n_random), function(i) replace(rep(0.05, n_random), i, 2)))
    parts <- lFormula(model, info, REML = FALSE)
    fit_cpg <- function(y) {
        parts[["fr"]][["y"]] <- y
        deviance_of <- do.call(mkLmerDevfun, parts)
        fits <- lapply(starts, function(start) optimizeLmer(deviance_of, start = start, calc.derivs = FALSE))
        best <- fits[[which.min(vapply(fits, function(fit) fit[["fval"]], numeric(1)))]]
        deviance_of(best[["par"]])
        mkMerMod(environment(deviance_of), best, parts[["reTrms"]], fr = parts[["fr"]])
    }
} else {
    fit_cpg <- function(y) {
        info[["y"]] <- y
        lm(model, info)
    }
}
param <- if (cores > 1) MulticoreParam(workers = cores, RNGseed = 1) else SerialParam()
shares <- c(sort(categorical), continuous, "Residuals")
varpart <- bplapply(seq_len(nrow(mvalue)), function(i) calcVarPart(fit_cpg(mvalue[i, ]))[shares], BPPARAM = param)
varpart <- as.data.frame(do.call(rbind, varpart))
table <- data.table(cpg_id = rownames(mvalue), round(100 * varpart, 3))
setnames(table, "Residuals", "residual", skip_absent = TRUE)
fwrite(table, paste0(prefix, ".tsv.gz"), sep = "\\t")

variables <- setdiff(names(table), "cpg_id")
summary <- data.table(variable = variables,
                      type = ifelse(variables %in% categorical, "random", ifelse(variables %in% continuous, "fixed", "residual")),
                      median = vapply(variables, function(v) median(table[[v]]), numeric(1)),
                      mean = vapply(variables, function(v) mean(table[[v]]), numeric(1)),
                      q90 = vapply(variables, function(v) unname(quantile(table[[v]], 0.9)), numeric(1)),
                      cpgs_over_10 = vapply(variables, function(v) sum(table[[v]] > 10), integer(1)))
summary[, c("median", "mean", "q90") := lapply(.SD, round, 3), .SDcols = c("median", "mean", "q90")]
summary[, `:=`(arrays = nrow(info), cpgs = nrow(table), formula = paste(deparse(form), collapse = ""))]
summary[, note := NA_character_]
fwrite(summary[order(-mean)], paste0(prefix, "_summary.tsv"), sep = "\\t", na = "")

# MultiQC: mean share of variance per variable
writeLines(c(
    "# id: 'variance_partition'",
    "# section_name: 'Variance partition'",
    paste0("# description: 'Mean percentage of the variance of the ", nrow(table), " most variable CpGs (M-values) explained by each variable, from one linear mixed model per CpG (variancePartition) on ",
           nrow(info), " arrays. Large technical shares (plate, BeadChip, row) call for these variables as model covariates.'"),
    "# plot_type: 'bargraph'",
    "# pconfig:",
    "#     id: 'variance_partition_plot'",
    "#     title: 'Variance partition: mean % of variance per variable'",
    "#     ylab: '% of variance'"
), paste0(prefix, "_mqc.tsv"))
fwrite(data.table(variable = "mean % of variance", t(setNames(summary[["mean"]], summary[["variable"]]))),
       paste0(prefix, "_mqc.tsv"), sep = "\\t", append = TRUE, col.names = TRUE)
