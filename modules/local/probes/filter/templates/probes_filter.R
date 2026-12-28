#!/usr/bin/env Rscript
#
# Probe filtering on the arrays that passed sample QC (PASS or FLAG).
# Exclusions, applied in this order and each counted in the attrition table:
#   1. probe type: rs (genotyping), nv (somatic variant) and control probes
#   2. non-CG (ch) probes
#   3. no hg38 position
#   4. chrX and chrY (unless --keep_sex_chr true)
#   5. detection: detection p-value above --detection_pval in more than
#      --probe_fail_fraction of the arrays
#   6. other masked values (bead count, quality mask) in more than
#      --bead_fail_fraction of the arrays
#   7. SNP mask of --snp_mask
#   8. Zhou general mask
#   9. cross-hybridisation (--crosshyb_filter wgbs: WGBS evidence; blat: any
#      BLAT prediction; none)
#  10. with --illumina_filter true: Illumina's flagged probes and probes with
#      mapping inaccuracies, when their lists are in the annotation
#  11. probes of the exclusion list (probe IDs or CpG names), when one is given
#  12. with --replicate_probe_strategy best: the replicate probes of a CpG but
#      one: the best of Peters et al. 2024, then the best detected; with mean:
#      the replicates that Peters et al. 2024 call inferior or that titrate poorly
#      (Zhou), when the CpG has another replicate without these flags to average;
#      with legacy: first the replicates that are not the probe of EPIC v1, when
#      the CpG has a replicate that is (Illumina manifest), then as with mean
# CpGs that look like a genotype (after MethylToSNP, LaBarre et al. 2019) are
# counted as report-only, or removed after step 11 with --remove_snp_like true:
# of the autosomal probes that pass every step before, on at least 50 arrays,
# those whose betas span 0.5 or more and fall into three groups with clear gaps
# (low, middle and high methylation, as for the genotypes of a SNP). They find
# rare or population-specific variants that no SNP mask holds.
# --probe_filters applies only the named steps of 2 to 9 (all: every one, none:
# no one); probes of the other steps are kept and counted as report-only.
# Report-only flags (counted among the kept probes, never removed): manifest
# position mismatches (MismatchPos) and poor titration (Zhou).
# Remaining individual failures stay NA. Replicate probes are collapsed to the
# CpG (--replicate_probe_strategy mean or legacy; best keeps one, none keeps all) and M-values are computed from
# betas clipped to [1e-4, 1 - 1e-4].
# The uncollapsed output skips step 9, so that DMR callers can remap
# cross-hybridising probes to their off-target locus.
#

prefix <- "${prefix}"
se_dir <- "${se}"
retained_file <- "${retained}"
annotation_file <- "${annotation}"
exclude_file <- "${exclude_probes}"

defaults <- list(detection_pval = "0.05", probe_fail_fraction = "0.1", bead_fail_fraction = "0.05",
                 crosshyb_filter = "wgbs", snp_mask = "common_1pt", keep_sex_chr = "false",
                 replicate_probe_strategy = "mean", illumina_filter = "false", probe_filters = "all",
                 remove_snp_like = "false")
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
detection_pval <- as.numeric(opts[["detection_pval"]])
probe_fail_fraction <- as.numeric(opts[["probe_fail_fraction"]])
bead_fail_fraction <- as.numeric(opts[["bead_fail_fraction"]])
crosshyb_filter <- match.arg(opts[["crosshyb_filter"]], c("wgbs", "blat", "none"))
snp_mask <- match.arg(opts[["snp_mask"]], c("common_1pt", "common_5pt", "afr", "amr", "eas", "eur", "sas", "none"))
keep_sex_chr <- tolower(opts[["keep_sex_chr"]]) == "true"
illumina_filter <- tolower(opts[["illumina_filter"]]) == "true"
remove_snp_like <- tolower(opts[["remove_snp_like"]]) == "true"
replicate_strategy <- match.arg(opts[["replicate_probe_strategy"]], c("mean", "best", "legacy", "none"))
selectable <- c("non_cg", "no_position", "sex_chromosome", "detection", "bead_or_quality_mask", "snp", "zhou_general_mask", "cross_hybridisation")
probe_filters <- switch(opts[["probe_filters"]], all = selectable, none = character(), strsplit(opts[["probe_filters"]], ",", fixed = TRUE)[[1]])
unknown <- setdiff(probe_filters, selectable)
if (length(unknown) > 0) stop("Unknown step in --probe_filters: ", paste(unknown, collapse = ", "), " (known: ", paste(selectable, collapse = ", "), ")")

Sys.setenv(HOME = getwd())
suppressPackageStartupMessages({
    library(SummarizedExperiment)
    library(HDF5Array)
    library(data.table)
})

se <- loadHDF5SummarizedExperiment(se_dir)
retained <- readLines(retained_file)
se <- se[, colnames(se) %in% retained]
if (ncol(se) == 0) stop("No array passed sample QC")
probes <- rownames(se)

# fread reads .gz files only with R.utils; base R decompresses instead
anno <- fread(text = readLines(gzfile(annotation_file)), na.strings = "", colClasses = list(character = c("chr", "suggested_offtarget", "epicv1_id", "hm450_id")))
anno <- anno[match(probes, anno[["probe_id"]])]
anno[, probe_id := probes]
anno[is.na(cpg_id), cpg_id := sub("_.*", "", probe_id)]
anno[is.na(probe_type), probe_type := substr(probe_id, 1, 2)]
for (column in names(anno)[vapply(anno, is.logical, logical(1))]) set(anno, which(is.na(anno[[column]])), column, FALSE)

beta <- as.matrix(assay(se, "beta"))
beta_unmasked <- as.matrix(assay(se, "beta_unmasked"))
detp <- as.matrix(assay(se, "detp"))
undetected <- rowMeans(is.na(detp) | detp > detection_pval)
other_masked <- rowMeans(is.na(beta) & !(is.na(detp) | detp > detection_pval))

# Every reason that applies to a probe, in filter order
snp_column <- if (snp_mask == "none") NULL else paste0("snp_", snp_mask)
crosshyb <- switch(crosshyb_filter, wgbs = anno[["ch_wgbs"]], blat = anno[["ch_blat"]], none = rep(FALSE, nrow(anno)))
reasons <- list(
    probe_type = !anno[["probe_type"]] %in% c("cg", "ch"),
    non_cg = anno[["probe_type"]] %in% "ch",
    no_position = is.na(anno[["pos"]]),
    sex_chromosome = if (keep_sex_chr) rep(FALSE, nrow(anno)) else anno[["chr"]] %in% c("chrX", "chrY"),
    detection = undetected > probe_fail_fraction,
    bead_or_quality_mask = other_masked > bead_fail_fraction,
    snp = if (is.null(snp_column)) rep(FALSE, nrow(anno)) else anno[[snp_column]],
    zhou_general_mask = anno[["zhou_general"]],
    cross_hybridisation = crosshyb
)
# Steps that were not chosen: probes kept, counted as report-only
not_applied <- reasons[setdiff(selectable, probe_filters)]
reasons <- reasons[setdiff(names(reasons), names(not_applied))]
illumina_lists <- c("illumina_flagged", "illumina_mapping_inaccuracy")
illumina_lists <- illumina_lists[vapply(illumina_lists, function(flag) flag %in% names(anno) && any(anno[[flag]] %in% TRUE), logical(1))]
if (illumina_filter && length(illumina_lists) > 0) {
    for (flag in illumina_lists) reasons[[flag]] <- anno[[flag]] %in% TRUE
}
# Exclusion list: the first column of a text, CSV or TSV file (also gzipped)
if (nzchar(exclude_file)) {
    listed <- sub("[,;\\t ].*", "", gsub('"', "", readLines(gzfile(exclude_file), warn = FALSE)))
    listed <- unique(listed[grepl("^(cg|ch|rs|nv)", listed)])
    if (length(listed) == 0) stop("No probe or CpG name (cg, ch, rs, nv) in the first column of ", exclude_file)
    reasons[["exclusion_list"]] <- probes %in% listed | anno[["cpg_id"]] %in% listed
    if (!any(reasons[["exclusion_list"]])) warning("No probe of ", exclude_file, " is on the array")
}
report_only <- list(mismatch_pos = anno[["mismatch_pos"]], zhou_uncorr_titration = anno[["zhou_uncorr_titration"]])
# Illumina's flagged and mapping-inaccuracy probes, when their lists were supplied
if (!illumina_filter) {
    for (flag in illumina_lists) report_only[[flag]] <- anno[[flag]] %in% TRUE
}

report_only <- c(report_only, lapply(not_applied, function(flag) flag %in% TRUE))

# SNP-like CpGs: the rule of MethylToSNP with its default thresholds
snp_like_min_arrays <- 50
snp_like_columns <- c("probe_id", "cpg_id", "chr", "pos", "gene", "n", "n_low", "n_middle", "n_high", "gap_low", "gap_high", "allele_frequency", "hwe_p")
# The best split of n sorted values into three groups tries every pair of borders
splits <- list()
split_pairs <- function(n) {
    key <- as.character(n)
    if (is.null(splits[[key]])) {
        first <- rep(seq_len(n - 2), times = rev(seq_len(n - 2)))
        splits[[key]] <<- list(first = first, second = first + sequence(rev(seq_len(n - 2))))
    }
    splits[[key]]
}
snp_like_test <- function(x) {
    x <- sort(x[!is.na(x)])
    n <- length(x)
    if (n < snp_like_min_arrays || x[n] - x[1] < 0.5) return(NULL)
    # three-means, every value weighted by the inverse of the density around it, so that small groups count
    smooth <- density(x)
    w <- 1 / approx(smooth[["x"]], smooth[["y"]], xout = x)[["y"]]
    sw <- c(0, cumsum(w))
    sx <- c(0, cumsum(w * x))
    pairs <- split_pairs(n)
    between <- function(from, to) (sx[to + 1] - sx[from + 1])^2 / (sw[to + 1] - sw[from + 1])
    best <- which.max(between(0, pairs[["first"]]) + between(pairs[["first"]], pairs[["second"]]) + between(pairs[["second"]], n))
    groups <- split(x, rep(1:3, diff(c(0, pairs[["first"]][best], pairs[["second"]][best], n))))
    # values far from their group do not close the gap
    groups <- lapply(groups, function(g) if (length(g) > 1 && sd(g) > 0) g[abs(g - mean(g)) <= 3 * sd(g)] else g)
    gaps <- c(min(groups[[2]]) - max(groups[[1]]), min(groups[[3]]) - max(groups[[2]]))
    counts <- c(sum(x <= 0.25), sum(x > 0.25 & x < 0.75), sum(x >= 0.75))
    if (min(gaps) < 0.75 * max(gaps) || sum(gaps) < 0.5 * (x[n] - x[1]) || any(counts == 0)) return(NULL)
    # the share of the methylated allele, and the fit of the three groups to Hardy-Weinberg proportions
    allele <- (counts[3] + counts[2] / 2) / n
    expected <- n * c((1 - allele)^2, 2 * allele * (1 - allele), allele^2)
    data.table(n = n, n_low = counts[1], n_middle = counts[2], n_high = counts[3], gap_low = round(gaps[1], 4), gap_high = round(gaps[2], 4),
               allele_frequency = round(allele, 4), hwe_p = signif(pchisq(sum((counts - expected)^2 / expected), 1, lower.tail = FALSE), 4))
}
found_like <- data.table()
snp_like_tested <- ncol(se) >= snp_like_min_arrays
anno[, snp_like := if (snp_like_tested) FALSE else NA]
if (snp_like_tested) {
    candidates <- which(rowSums(do.call(cbind, reasons)) == 0 & !anno[["chr"]] %in% c("chrX", "chrY"))
    span <- rowMaxs(beta[candidates, , drop = FALSE], na.rm = TRUE) - rowMins(beta[candidates, , drop = FALSE], na.rm = TRUE)
    candidates <- candidates[is.finite(span) & span >= 0.5]
    found_like <- rbindlist(lapply(candidates, function(i) {
        found <- snp_like_test(beta[i, ])
        if (is.null(found)) NULL else cbind(anno[i, intersect(c("probe_id", "cpg_id", "chr", "pos", "gene"), names(anno)), with = FALSE], found)
    }))
    if (nrow(found_like) > 0) anno[probe_id %in% found_like[["probe_id"]], snp_like := TRUE]
    if (remove_snp_like) reasons[["snp_like"]] <- anno[["snp_like"]] else report_only[["snp_like"]] <- anno[["snp_like"]]
} else if (remove_snp_like) {
    warning("--remove_snp_like needs at least ", snp_like_min_arrays, " arrays, there are ", ncol(se), ": no CpG tested")
}
for (column in setdiff(snp_like_columns, names(found_like))) found_like[, (column) := if (nrow(found_like) > 0) NA else character()]
setcolorder(found_like, snp_like_columns)
# The most common variants first; groups that do not fit Hardy-Weinberg proportions, for example
# single outliers on both sides, last
if (nrow(found_like) > 0) found_like <- found_like[order(hwe_p < 1e-6, -pmin(allele_frequency, 1 - allele_frequency), probe_id)]
fwrite(found_like, paste0(prefix, "_snp_like.tsv"), sep = "\\t", na = "")
# Their distribution over the arrays, as counts in bins of 0.05
shown <- head(found_like[["probe_id"]], 6)
bins <- rbindlist(lapply(shown, function(probe) {
    counts <- hist(beta[probe, ], breaks = seq(0, 1, 0.05), plot = FALSE)[["counts"]]
    data.table(probe_id = probe, bin_start = seq(0, 0.95, 0.05), arrays = counts)
}))
if (length(shown) == 0) bins <- data.table(probe_id = character(), bin_start = numeric(), arrays = integer())
fwrite(bins, paste0(prefix, "_snp_like_histogram.tsv"), sep = "\\t")

# Replicate probes: of the probes that pass every other step, one per CpG (best),
# or those worth averaging (mean)
if (replicate_strategy == "best") {
    choice <- c(`Superior probe` = 1, `Superior by WGBS` = 1, `Best precision` = 2, `Best sensitivity` = 3, `Inferior probe` = 5, `Inferior by WGBS` = 5)
    rank <- if ("replicate_choice" %in% names(anno)) unname(choice[anno[["replicate_choice"]]]) else rep(NA_real_, nrow(anno))
    rank[is.na(rank)] <- 4
    passing <- which(rowSums(do.call(cbind, reasons)) == 0)
    passing <- passing[order(rank[passing], undetected[passing], rowMeans(detp[passing, , drop = FALSE], na.rm = TRUE), probes[passing])]
    reasons[["replicate_probe"]] <- seq_along(probes) %in% passing[duplicated(anno[["cpg_id"]][passing])]
} else if (replicate_strategy %in% c("mean", "legacy")) {
    if (replicate_strategy == "legacy") {
        if (!"epicv1_probe" %in% names(anno)) stop("The probe annotation has no column epicv1_probe, which --replicate_probe_strategy legacy needs: make it again without --probe_annotation")
        passing <- rowSums(do.call(cbind, reasons)) == 0
        reasons[["not_epicv1_probe"]] <- passing & !anno[["epicv1_probe"]] & anno[["cpg_id"]] %in% anno[["cpg_id"]][passing & anno[["epicv1_probe"]]]
    }
    inferior <- if ("replicate_choice" %in% names(anno)) startsWith(as.character(anno[["replicate_choice"]]), "Inferior") %in% TRUE else rep(FALSE, nrow(anno))
    poor <- inferior | anno[["zhou_uncorr_titration"]] %in% TRUE
    passing <- rowSums(do.call(cbind, reasons)) == 0
    reasons[["poor_replicate"]] <- passing & poor & anno[["cpg_id"]] %in% anno[["cpg_id"]][passing & !poor]
}

reason_matrix <- do.call(cbind, reasons)
excluded <- rowSums(reason_matrix) > 0
first_reason <- ifelse(excluded, colnames(reason_matrix)[max.col(reason_matrix, ties.method = "first")], NA_character_)

# Attrition: probes removed at each step, in order
remaining <- nrow(anno)
attrition <- data.table(step = "start", removed = 0L, remaining = remaining, n_with_reason = 0L)
for (step in names(reasons)) {
    removed <- sum(first_reason %in% step)
    remaining <- remaining - removed
    attrition <- rbind(attrition, data.table(step = step, removed = removed, remaining = remaining,
                                             n_with_reason = sum(reasons[[step]])))
}
kept <- !excluded
for (flag in names(report_only)) {
    attrition <- rbind(attrition, data.table(step = paste0("report_only_", flag), removed = 0L,
                                             remaining = remaining, n_with_reason = sum(report_only[[flag]] & kept)))
}
fwrite(attrition, paste0(prefix, "_attrition.tsv"), sep = "\\t")

exclusions <- data.table(
    probe_id = probes[excluded],
    first_reason = first_reason[excluded],
    reasons = apply(reason_matrix[excluded, , drop = FALSE], 1, function(row) paste(colnames(reason_matrix)[row], collapse = ";")),
    undetected_fraction = round(undetected[excluded], 4),
    other_masked_fraction = round(other_masked[excluded], 4)
)
fwrite(exclusions, paste0(prefix, "_exclusions.tsv.gz"), sep = "\\t")

col_data <- colData(se)
meta <- c(metadata(se), list(
    probe_filter = list(detection_pval = detection_pval, probe_fail_fraction = probe_fail_fraction,
                        bead_fail_fraction = bead_fail_fraction, crosshyb_filter = crosshyb_filter,
                        snp_mask = snp_mask, keep_sex_chr = keep_sex_chr,
                        replicate_probe_strategy = replicate_strategy, illumina_filter = illumina_filter,
                        probe_filters = paste(probe_filters, collapse = ","),
                        remove_snp_like = remove_snp_like,
                        exclude_probes = if (nzchar(exclude_file)) basename(exclude_file) else NA_character_)
))
row_columns <- c("probe_id", "cpg_id", "chr", "pos", "strand", "design_type", "replicate_group_size", "replicate_choice",
                 "ch_wgbs", "ch_blat", "suggested_offtarget", "mismatch_pos", "epicv1_id", "hm450_id", "gene", "gene_group", "cgi_relation", "snp_like")
row_columns <- intersect(row_columns, names(anno))

save_se <- function(assays, row_data, dir) {
    scratch <- paste0(dir, "_scratch.h5")
    on_disk <- lapply(names(assays), function(name) writeHDF5Array(assays[[name]], filepath = scratch, name = name))
    names(on_disk) <- names(assays)
    out <- SummarizedExperiment(assays = on_disk, colData = col_data, rowData = row_data, metadata = meta)
    saveHDF5SummarizedExperiment(out, dir = dir, replace = TRUE)
    unlink(scratch)
}

# Uncollapsed: every filter except cross-hybridisation, for DMR callers that remap those probes, and all replicate probes
keep_uncollapsed <- rowSums(reason_matrix[, setdiff(colnames(reason_matrix), c("cross_hybridisation", "replicate_probe", "poor_replicate", "not_epicv1_probe")), drop = FALSE]) == 0
save_se(
    list(beta = beta[keep_uncollapsed, , drop = FALSE], beta_unmasked = beta_unmasked[keep_uncollapsed, , drop = FALSE]),
    DataFrame(as.data.frame(anno[keep_uncollapsed, ..row_columns]), row.names = probes[keep_uncollapsed]),
    paste0(prefix, "_uncollapsed_se")
)

# Collapsed to the CpG: mean of the replicate probes
clip <- function(x) pmin(pmax(x, 1e-4), 1 - 1e-4)
group <- anno[["cpg_id"]][kept]
collapse_mean <- function(x) {
    present <- !is.na(x)
    sums <- rowsum(ifelse(present, x, 0), group, reorder = FALSE)
    counts <- rowsum(present * 1, group, reorder = FALSE)
    out <- sums / counts
    out[counts == 0] <- NA_real_
    out
}
if (replicate_strategy %in% c("mean", "legacy")) {
    beta_out <- collapse_mean(beta[kept, , drop = FALSE])
    unmasked_out <- collapse_mean(beta_unmasked[kept, , drop = FALSE])
    row_anno <- anno[kept][, .SD[1], by = cpg_id][, n_probes := anno[kept][, .N, by = cpg_id][["N"]]]
    row_anno <- row_anno[match(rownames(beta_out), cpg_id)]
    row_anno[, snp_like := if (snp_like_tested) cpg_id %in% anno[["cpg_id"]][kept & anno[["snp_like"]]] else NA]
    row_ids <- rownames(beta_out)
} else {
    beta_out <- beta[kept, , drop = FALSE]
    unmasked_out <- beta_unmasked[kept, , drop = FALSE]
    row_anno <- anno[kept][, n_probes := 1L]
    row_ids <- if (replicate_strategy == "best") anno[["cpg_id"]][kept] else probes[kept]
    rownames(beta_out) <- rownames(unmasked_out) <- row_ids
}
mvalue <- log2(clip(beta_out) / (1 - clip(beta_out)))
collapsed_columns <- c(setdiff(row_columns, c("probe_id", "replicate_choice")), "n_probes")
save_se(
    list(beta = beta_out, mvalue = mvalue, beta_unmasked = unmasked_out),
    DataFrame(as.data.frame(row_anno[, ..collapsed_columns]), row.names = row_ids),
    paste0(prefix, "_se")
)

# MultiQC: probe attrition as a bar plot
mqc <- attrition[step != "start" & !startsWith(step, "report_only_")]
writeLines(c(
    "# id: 'probe_attrition'",
    "# section_name: 'Probe filtering'",
    paste0("# description: 'Probes removed at each filter step, in order (", nrow(anno), " probes at the start, ",
           remaining, " kept; ", nrow(beta_out), switch(replicate_strategy, none = " rows, one per probe", best = " CpGs, one probe each", " CpGs after collapsing replicate probes"),
           "). Probes are counted at the first step that removes them.'"),
    "# plot_type: 'bargraph'",
    "# pconfig:",
    "#     id: 'probe_attrition_plot'",
    "#     title: 'Probe filtering: probes removed per step'",
    "#     ylab: 'Probes'"
), paste0(prefix, "_attrition_mqc.tsv"))
write.table(data.frame(step = mqc[["step"]], removed = mqc[["removed"]]), paste0(prefix, "_attrition_mqc.tsv"),
            sep = "\\t", quote = FALSE, row.names = FALSE, append = TRUE)

# Software versions
writeLines(c('"${task.process}":',
    paste0("    SummarizedExperiment: ", packageVersion("SummarizedExperiment")),
    paste0("    HDF5Array: ", packageVersion("HDF5Array")),
    paste0("    data.table: ", packageVersion("data.table"))), "versions.yml")
