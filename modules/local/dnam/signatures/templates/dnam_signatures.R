#!/usr/bin/env Rscript
#
# Published CpG signatures (--cpg_signatures) as one score per array, on the
# arrays that passed sample QC, and a test whether the CpGs of a signature vary
# together in these arrays.
# Input: the detection-masked beta values of the preprocessing route, averaged
# per CpG, as for the DNA methylation scores. The summary also counts the CpGs
# that the probe filter keeps. Values that failed detection are set to the CpG's
# mean over the other arrays.
#   - score: with weights, the weighted sum of the beta values; with directions
#     (+1, -1), the mean of the standardised beta values times their direction
#   - coherence: the mean correlation of every pair of CpGs, each turned to its
#     direction. A signature that follows one process has a coherence above that
#     of other CpGs
#   - null: --sets random sets with as many CpGs, the same directions and the same
#     mean beta (bins of 0.1). CpGs of intermediate methylation follow the cell
#     composition and correlate more than others, so an unmatched null is too low
#   - arrays above the null: share of arrays whose mean signed z is above the
#     99th percentile of all random sets and arrays; 1% is expected by chance
#   - 'cells held': the same after the cell lineages other than granulocytes are
#     regressed out of every CpG
# Only the score table has values of single arrays.
#

prefix <- "${prefix}"
se_dir <- "${se}"
retained_file <- "${retained}"
annotation_file <- "${annotation}"
exclusions_file <- "${exclusions}"
cells_file <- "${cell_fractions}"
signatures_file <- "${signatures}"

defaults <- list(sets = "200", seed = "1")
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
n_sets <- as.integer(opts[["sets"]])
set.seed(as.integer(opts[["seed"]]))
min_arrays <- 10

Sys.setenv(HOME = getwd())
suppressPackageStartupMessages({
    library(SummarizedExperiment)
    library(HDF5Array)
    library(data.table)
})
writeLines(c('"${task.process}":',
    paste0("    SummarizedExperiment: ", packageVersion("SummarizedExperiment")),
    paste0("    data.table: ", packageVersion("data.table"))), "versions.yml")

# fread reads .gz files only with R.utils; base R decompresses instead
read_any <- function(file, ...) if (grepl("[.]gz\$", file)) fread(text = readLines(gzfile(file)), na.strings = c("", "NA"), ...) else fread(file, na.strings = c("", "NA"), ...)
drop_suffix <- function(x) sub("_[TB][CO][0-9]+\$", "", as.character(x))

# The signatures: signature, cpg, and weight or direction
signatures <- read_any(signatures_file)
setnames(signatures, tolower(names(signatures)))
if ("cpg_id" %in% names(signatures) && !"cpg" %in% names(signatures)) setnames(signatures, "cpg_id", "cpg")
absent <- setdiff(c("signature", "cpg"), names(signatures))
if (length(absent) > 0) stop("The table of --cpg_signatures needs the column(s) ", paste(absent, collapse = ", "), "; found: ", paste(names(signatures), collapse = ", "))
if (!any(c("weight", "direction") %in% names(signatures))) stop("The table of --cpg_signatures needs a column 'weight' or 'direction' (+1 or -1)")
for (column in c("weight", "direction")) {
    if (!column %in% names(signatures)) signatures[, (column) := NA_real_]
    values <- suppressWarnings(as.numeric(signatures[[column]]))
    if (any(is.na(values) & !is.na(signatures[[column]]))) stop("--cpg_signatures: the column '", column, "' has values that are not numbers")
    signatures[, (column) := values]
}
signatures <- signatures[!is.na(cpg) & !is.na(signature), .(signature = gsub("[^A-Za-z0-9_.-]+", "_", as.character(signature)), cpg = drop_suffix(cpg), weight, direction)]
if (nrow(signatures) == 0) stop("The table of --cpg_signatures has no CpG")
signatures <- unique(signatures)
if (anyDuplicated(signatures, by = c("signature", "cpg"))) {
    twice <- signatures[duplicated(signatures, by = c("signature", "cpg"))]
    stop("--cpg_signatures: ", nrow(twice), " CpG(s) have two different values in one signature, for example ", twice[["cpg"]][1], " in ", twice[["signature"]][1])
}
signatures[, weighted := all(!is.na(weight)), by = signature]
signatures[, value := ifelse(weighted, weight, direction)]
problem <- signatures[is.na(value) | (!weighted & value == 0)]
if (nrow(problem) > 0) stop("--cpg_signatures: every CpG of a signature needs a weight, or every CpG a direction of +1 or -1; not so in ", paste(unique(problem[["signature"]]), collapse = ", "))
signatures[weighted == FALSE, value := sign(value)]
signature_names <- unique(signatures[["signature"]])

# Detection-masked betas of the retained arrays, averaged per CpG
se <- loadHDF5SummarizedExperiment(se_dir)
se <- se[, colnames(se) %in% readLines(retained_file)]
if (ncol(se) == 0) stop("No array passed sample QC")
beta <- as.matrix(assay(se, "beta"))
probes <- rownames(beta)
cpg <- sub("_.*", "", probes)
present <- !is.na(beta)
beta <- rowsum(ifelse(present, beta, 0), cpg, reorder = FALSE) / rowsum(present * 1, cpg, reorder = FALSE)
beta[!is.finite(beta)] <- NA
rm(present, se)
invisible(gc())
excluded <- read_any(exclusions_file, select = "probe_id", colClasses = "character")[["probe_id"]]
# with --replicate_probe_strategy one probe of a CpG can be removed while the CpG stays
filtered_cpgs <- unique(cpg[!probes %in% excluded & !cpg %in% excluded])

# The CpG of the data that each name stands for: its own name first, then the
# EPIC v1 and 450K names of the annotation
annotation <- read_any(annotation_file, select = c("cpg_id", "epicv1_id", "hm450_id"), colClasses = "character")
aliases <- unique(rbind(annotation[!is.na(epicv1_id), .(alias = epicv1_id, cpg_id)], annotation[!is.na(hm450_id), .(alias = hm450_id, cpg_id)]))
aliases <- aliases[cpg_id %in% rownames(beta) & !alias %in% rownames(beta)][!duplicated(alias)]
signatures[, cpg_id := ifelse(cpg %in% rownames(beta), cpg, aliases[["cpg_id"]][match(cpg, aliases[["alias"]])])]
means <- rowMeans(beta, na.rm = TRUE)
means <- means[is.finite(means)]
signatures[!cpg_id %in% names(means), cpg_id := NA_character_]
# two old names of one CpG count once
found <- unique(signatures[!is.na(cpg_id)], by = c("signature", "cpg_id"))

# Random sets matched on the mean beta. CpGs of any signature are not drawn
bin <- function(x) pmin(floor(x * 10), 9)
pool <- setdiff(names(means), found[["cpg_id"]])
pool_bins <- split(pool, factor(bin(means[pool]), levels = 0:9))
draw_sets <- function(ids) {
    bins <- bin(means[ids])
    vapply(seq_len(n_sets), function(i) {
        out <- character(length(ids))
        for (b in unique(bins)) {
            here <- which(bins == b)
            candidates <- pool_bins[[as.character(b)]]
            if (length(candidates) < length(here)) candidates <- pool
            out[here] <- candidates[sample.int(length(candidates), length(here))]
        }
        out
    }, character(length(ids)))
}
testable <- vapply(signature_names, function(name) ncol(beta) >= min_arrays && sum(found[["signature"]] == name) >= 2 && length(pool) >= 10 * sum(found[["signature"]] == name), logical(1))
null_sets <- lapply(setNames(signature_names[testable], signature_names[testable]), function(name) matrix(draw_sets(found[signature == name, cpg_id]), ncol = n_sets))

# Only the rows that are needed, with failed values at the mean of the CpG
rows <- unique(c(found[["cpg_id"]], unlist(null_sets, use.names = FALSE)))
beta <- beta[rows, , drop = FALSE]
invisible(gc())
missing <- which(is.na(beta), arr.ind = TRUE)
if (nrow(missing) > 0) beta[missing] <- means[rownames(beta)[missing[, 1]]]

standardise <- function(x) {
    x <- x - rowMeans(x)
    sds <- sqrt(rowSums(x^2) / (ncol(x) - 1))
    x <- x / sds
    x[!is.finite(sds) | sds < 1e-8, ] <- NA
    x
}
versions <- list(all = if (ncol(beta) > 1) standardise(beta) else beta * NA)
if (nzchar(cells_file)) {
    cells <- read_any(cells_file)
    held <- setdiff(grep("^lineage_", names(cells), value = TRUE), "lineage_Gran")
    design <- if (length(held) > 0) as.matrix(cells[match(colnames(beta), cells[["sample"]]), held, with = FALSE])
    if (!is.null(design) && !anyNA(design) && ncol(beta) >= min_arrays + length(held)) {
        basis <- qr.Q(qr(cbind(1, design)))
        versions[["cells held"]] <- standardise(beta - (beta %*% basis) %*% t(basis))
    }
}

# Mean signed z per array and mean signed correlation of the pairs. The sum of the
# correlations of all pairs follows from the variance of the sum of the signed z
signed_mean <- function(z, ids, signs) {
    signed <- z[ids, , drop = FALSE] * signs
    signed <- signed[!is.na(signed[, 1]), , drop = FALSE]
    m <- nrow(signed)
    total <- colSums(signed)
    list(mean = if (m > 0) total / m else total * NA, cpgs = m, coherence = if (m > 1) (sum(total^2) / (length(total) - 1) - m) / (m * (m - 1)) else NA_real_)
}

scores <- data.table(sample = colnames(beta))
summary <- list()
cpg_tables <- list()
for (name in signature_names) {
    listed <- signatures[signature == name]
    s <- found[signature == name]
    weighted <- listed[["weighted"]][1]
    signs <- sign(s[["value"]])
    base <- data.table(signature = name, score = if (weighted) "weighted sum of beta" else "mean signed z", cpgs = nrow(listed), present = nrow(s),
                       present_by_legacy_id = sum(s[["cpg"]] != s[["cpg_id"]]), share_present = round(nrow(s) / nrow(listed), 4),
                       after_probe_filter = sum(s[["cpg_id"]] %in% filtered_cpgs))
    if (nrow(s) == 0) {
        summary[[name]] <- cbind(base, version = "all", note = "no CpG in the data")
        next
    }
    plain <- signed_mean(versions[["all"]], s[["cpg_id"]], signs)
    scores[, (paste0("sig_", name)) := round(if (weighted) colSums(beta[s[["cpg_id"]], , drop = FALSE] * s[["value"]]) else plain[["mean"]], 6)]
    # agreement of each CpG with the others of the signature
    z <- versions[["all"]][s[["cpg_id"]], , drop = FALSE] * signs
    rest <- if (nrow(s) > 2 && ncol(z) >= min_arrays) vapply(seq_len(nrow(z)), function(i) {
        others <- colMeans(z[-i, , drop = FALSE], na.rm = TRUE)
        if (anyNA(z[i, ]) || anyNA(others)) NA_real_ else cor(z[i, ], others)
    }, numeric(1)) else rep(NA_real_, nrow(s))
    cpg_tables[[name]] <- data.table(signature = name, cpg = s[["cpg"]], cpg_id = s[["cpg_id"]], value = s[["value"]], mean_beta = round(means[s[["cpg_id"]]], 4),
                                     after_probe_filter = s[["cpg_id"]] %in% filtered_cpgs, r_with_others = round(rest, 4))
    if (!name %in% names(null_sets)) {
        note <- if (ncol(beta) < min_arrays) sprintf("coherence not tested: fewer than %d arrays", min_arrays) else if (nrow(s) < 2) "coherence not tested: one CpG" else "coherence not tested: too few other CpGs"
        summary[[name]] <- cbind(base, version = "all", note = note)
        next
    }
    summary[[name]] <- rbindlist(lapply(names(versions), function(version) {
        observed <- signed_mean(versions[[version]], s[["cpg_id"]], signs)
        random <- lapply(seq_len(n_sets), function(i) signed_mean(versions[[version]], null_sets[[name]][, i], signs))
        coherence <- vapply(random, `[[`, numeric(1), "coherence")
        threshold <- quantile(unlist(lapply(random, `[[`, "mean")), 0.99, na.rm = TRUE, names = FALSE)
        cbind(base, version = version, coherence = round(observed[["coherence"]], 4), null_mean = round(mean(coherence, na.rm = TRUE), 4),
              null_low = round(quantile(coherence, 0.025, na.rm = TRUE, names = FALSE), 4), null_high = round(quantile(coherence, 0.975, na.rm = TRUE, names = FALSE), 4),
              p_value = if (is.na(observed[["coherence"]])) NA_real_ else signif((1 + sum(coherence >= observed[["coherence"]], na.rm = TRUE)) / (1 + sum(!is.na(coherence))), 4),
              null_sets = n_sets, arrays = ncol(beta), share_above_null = round(mean(observed[["mean"]] > threshold), 4))
    }))
}
setorder(scores, sample)
template <- data.table(signature = character(), score = character(), cpgs = integer(), present = integer(), present_by_legacy_id = integer(), share_present = numeric(),
                       after_probe_filter = integer(), version = character(), coherence = numeric(), null_mean = numeric(), null_low = numeric(), null_high = numeric(),
                       p_value = numeric(), null_sets = integer(), arrays = integer(), share_above_null = numeric(), note = character())
summary <- rbind(template, rbindlist(summary, fill = TRUE), fill = TRUE)
fwrite(scores, paste0(prefix, ".tsv"), sep = "\\t", na = "")
fwrite(summary, paste0(prefix, "_summary.tsv"), sep = "\\t", na = "")
fwrite(if (length(cpg_tables) > 0) rbindlist(cpg_tables) else data.table(signature = character(), cpg = character()), paste0(prefix, "_cpgs.tsv"), sep = "\\t", na = "")

writeLines(c(
    "# id: 'cpg_signatures'",
    "# section_name: 'CpG signatures'",
    "# description: 'Signatures of --cpg_signatures. Coherence is the mean correlation of the CpGs of a signature, turned to their direction; the random sets have the same mean methylation and directions. Arrays above random: share of arrays above the 99th percentile of the random sets (1% by chance).'",
    "# plot_type: 'table'"
), paste0(prefix, "_mqc.tsv"))
write.table(summary[, .(Signature = ifelse(version == "all", signature, paste0(signature, " (", version, ")")), CpGs = cpgs, Present = present, `After the probe filter` = after_probe_filter,
                        Coherence = coherence, `Random sets, 97.5%` = null_high, P = p_value, `Arrays above random` = share_above_null)],
            paste0(prefix, "_mqc.tsv"), sep = "\\t", quote = FALSE, row.names = FALSE, append = TRUE, na = "")
