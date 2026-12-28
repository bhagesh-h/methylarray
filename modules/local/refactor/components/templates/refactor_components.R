#!/usr/bin/env Rscript
#
# Reference-free components of the cell composition with the ReFACTor algorithm
# (Rahmani et al. 2016), for tissues without a methylation reference of their cell
# types. The steps, on the beta values of the autosomal CpGs after the probe filter:
#   1. keep the CpGs with a mean beta of 0.2 to 0.8, as in the paper (CpGs that are
#      methylated or unmethylated in every cell type say nothing about the mixture)
#   2. remove the effect of predicted sex and of the control-probe PCs (linear
#      regression), so that the components do not follow the batches
#   3. PCA of the standardised CpGs; rank every CpG by how well the first
#      --n_components PCs reproduce it. The distance of the paper between a
#      standardised CpG and its low-rank copy depends only on the share of its
#      variance that these PCs explain, so the CpGs are ranked by this share
#   4. PCA of the --n_sites best CpGs: its first --n_components scores are the
#      components, covariates of the association models with @refactor
# The trait is not used, so one set of components serves every model. They are not
# cell fractions and have no cell-type name. At most one component per ten arrays.
#

prefix <- "${prefix}"
se_dir <- "${se}"
samples_file <- "${samples}"
sample_qc_file <- "${sample_qc}"
ctrl_file <- "${ctrl_pcs}"
cells_file <- "${cell_fractions}"

defaults <- list(n_components = "6", n_sites = "500")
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

Sys.setenv(HOME = getwd())
suppressPackageStartupMessages({
    library(SummarizedExperiment)
    library(HDF5Array)
    library(data.table)
})
writeLines(c('"${task.process}":',
    paste0("    SummarizedExperiment: ", packageVersion("SummarizedExperiment")),
    paste0("    HDF5Array: ", packageVersion("HDF5Array")),
    paste0("    data.table: ", packageVersion("data.table"))), "versions.yml")

read_table <- function(file) fread(file, na.strings = c("", "NA"))
se <- loadHDF5SummarizedExperiment(se_dir)
arrays <- colnames(se)
n <- length(arrays)
cells <- if (nzchar(cells_file)) read_table(cells_file)[match(arrays, sample)] else data.table(sample = arrays)

write_all <- function(components, sites, associations, summary) {
    fwrite(components, paste0(prefix, "_components.tsv"), sep = "\\t")
    # the cell fractions of the run, when there are any, with the components: the table the models read
    fwrite(cbind(cells, components[, !"sample"]), paste0(prefix, "_covariates.tsv"), sep = "\\t", na = "NA", quote = FALSE)
    fwrite(sites, paste0(prefix, "_sites.tsv"), sep = "\\t")
    fwrite(associations, paste0(prefix, "_associations.tsv"), sep = "\\t", na = "NA", quote = FALSE)
    fwrite(summary, paste0(prefix, "_summary.tsv"), sep = "\\t", quote = FALSE)
}
no_sites <- data.table(cpg_id = character(), variance_explained = numeric())
no_associations <- data.table(variable = character(), component = character(), n = integer(), r_squared = numeric(), adj_r_squared = numeric(), p_value = numeric())

k <- min(as.integer(opts[["n_components"]]), n %/% 10L)
if (k < 1) {
    write_all(data.table(sample = arrays), no_sites, no_associations,
              data.table(metric = "note", value = sprintf("No reference-free components: they need at least 10 arrays, the run has %d", n)))
    quit(save = "no", status = 0)
}

# Autosomal CpGs of intermediate methylation; missing values take the mean of the CpG
beta <- as.matrix(assay(se, "beta"))
usable <- rowMeans(beta, na.rm = TRUE)
usable <- which(!rowData(se)[["chr"]] %in% c("chrX", "chrY") & is.finite(usable) & usable >= 0.2 & usable <= 0.8 & rowMeans(is.na(beta)) <= 0.1)
if (length(usable) <= as.integer(opts[["n_sites"]])) stop("Only ", length(usable), " CpGs with a mean beta of 0.2 to 0.8, fewer than the ", opts[["n_sites"]], " to select")
beta <- beta[usable, , drop = FALSE]
missing <- which(is.na(beta), arr.ind = TRUE)
if (nrow(missing) > 0) beta[missing] <- rowMeans(beta, na.rm = TRUE)[missing[, 1]]

# Known effects: predicted sex and the control-probe PCs, at most one PC per ten arrays
sample_qc <- read_table(sample_qc_file)[match(arrays, sample)]
samples <- read_table(samples_file)[match(arrays, sample)]
sex_column <- grep("^predicted_sex_", names(sample_qc), value = TRUE)[1]
sex <- if (is.na(sex_column)) rep(NA_character_, n) else as.character(sample_qc[[sex_column]])
known <- matrix(1, n, 1)
removed <- character()
if (!anyNA(sex) && length(unique(sex)) == 2 && min(table(sex)) >= 2) {
    known <- cbind(known, as.numeric(sex == sex[1]))
    removed <- "predicted sex"
}
if (nzchar(ctrl_file)) {
    ctrl <- read_table(ctrl_file)[match(arrays, sample)]
    pcs <- head(grep("^ctrl_PC", names(ctrl), value = TRUE), n %/% 10L)
    if (length(pcs) > 0) {
        known <- cbind(known, as.matrix(ctrl[, ..pcs]))
        removed <- c(removed, sprintf("%d control-probe PC%s", length(pcs), if (length(pcs) > 1) "s" else ""))
    }
}
basis <- qr.Q(qr(known))
standardise <- function(x) {
    x <- x - (x %*% basis) %*% t(basis)
    spread <- sqrt(rowSums(x^2))
    x / ifelse(spread > 1e-8, spread, Inf)
}
z <- standardise(beta)
rm(beta)
invisible(gc())

# Sign of each component fixed by its largest value, so that a rerun gives the same table
components_of <- function(x) {
    decomposition <- eigen(crossprod(x), symmetric = TRUE)
    vectors <- decomposition[["vectors"]][, seq_len(k), drop = FALSE]
    signs <- sign(vectors[cbind(apply(abs(vectors), 2, which.max), seq_len(k))])
    list(vectors = sweep(vectors, 2, signs, "*"), values = pmax(decomposition[["values"]], 0))
}
first <- components_of(z)
explained <- rowSums((z %*% first[["vectors"]])^2)
selected <- order(-explained, rownames(z))[seq_len(as.integer(opts[["n_sites"]]))]
second <- components_of(z[selected, , drop = FALSE])
scores <- sweep(second[["vectors"]], 2, sqrt(second[["values"]][seq_len(k)]), "*")
colnames(scores) <- paste0("refactor_", seq_len(k))
components <- data.table(sample = arrays, round(scores, 6))
share <- function(values) sum(values[seq_len(k)]) / sum(values)

# What the components follow: each alone, and all of them together
variables <- list(age = suppressWarnings(as.numeric(samples[["reported_age"]])), batch = as.character(samples[["batch"]]), plate = as.character(samples[["plate"]]), `predicted sex` = sex)
for (column in grep("^lineage_", names(cells), value = TRUE)) variables[[column]] <- cells[[column]]
associations <- rbindlist(c(list(no_associations), lapply(names(variables), function(name) {
    values <- variables[[name]]
    present <- !is.na(values)
    if (length(values) != n || sum(present) < k + 3 || length(unique(values[present])) < 2 || (is.character(values) && length(unique(values[present])) > sum(present) / 3)) return(NULL)
    test <- function(response, predictor, component) {
        fit <- summary(lm(response ~ predictor))
        f <- fit[["fstatistic"]]
        data.table(variable = name, component = component, n = sum(present), r_squared = round(fit[["r.squared"]], 4), adj_r_squared = round(fit[["adj.r.squared"]], 4),
                   p_value = signif(pf(f[[1]], f[[2]], f[[3]], lower.tail = FALSE), 4))
    }
    single <- rbindlist(lapply(colnames(scores), function(component) test(scores[present, component], values[present], component)))
    if (is.character(values)) return(single)
    rbind(single, test(values[present], scores[present, , drop = FALSE], "all"))
})))

write_all(components, data.table(cpg_id = rownames(z)[selected], variance_explained = round(explained[selected], 4)), associations, data.table(
    metric = c("arrays", "cpgs_considered", "cpgs_selected", "components", "removed_effects", "variance_all_cpgs", "variance_selected_cpgs"),
    value = c(n, nrow(z), length(selected), k, if (length(removed) > 0) paste(removed, collapse = " and ") else "none",
              round(share(first[["values"]]), 4), round(share(second[["values"]]), 4))
))
