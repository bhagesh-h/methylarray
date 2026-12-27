#!/usr/bin/env Rscript
#
# Agreement of the preprocessing methods that ran side by side (--preprocessing
# parallel). All methods have the same arrays, since the sample QC judges them
# together; the CpGs kept can differ.
#   overview         one row per method: arrays, probes, CpGs, agreement of replicates
#   pairs            one row per pair of methods: agreement over the arrays and the CpGs
#   arrays           per array and pair: Spearman correlation, root mean square and mean
#                    difference of the beta values over the CpGs all methods keep
#   cpgs             per CpG: mean and SD, lowest correlation over the arrays and largest
#                    mean absolute difference between any two methods
#   cpg_variability  the same per pair, by the SD of the CpGs: a CpG that hardly varies
#                    has a low correlation also when the methods agree
#   cpg_sets, probes CpGs by the methods that keep them, and the filter steps per method
#   replicates       per method and pair of arrays of one replicate_group (before one of
#                    them is set aside): agreement over the same probes
#   qc               the status of every array from each method alone
#   measures         per cell fraction, clock, acceleration and score, and pair: paired
#                    difference with limits of agreement (Bland and Altman 1986) and
#                    correlation; Bonferroni over all tests of the table
#   values           the values behind the measures, one column per method
# Beta values are detection-masked. An array is compared at the CpGs measured with
# every method, so that all pairs use the same values.
#

prefix <- "${prefix}"
entries <- strsplit(strsplit("${entries.join(',')}", ",", fixed = TRUE)[[1]], ":", fixed = TRUE)
method_of <- vapply(entries, `[`, character(1), 1)
kind_of <- vapply(entries, `[`, character(1), 2)
methods <- unique(method_of)
if (length(methods) < 2) stop("At least two preprocessing methods are needed for a comparison")

Sys.setenv(HOME = getwd())
suppressPackageStartupMessages({
    library(SummarizedExperiment)
    library(HDF5Array)
    library(data.table)
})
setDTthreads(${task.cpus})
writeLines(c('"${task.process}":',
    paste0("    SummarizedExperiment: ", packageVersion("SummarizedExperiment")),
    paste0("    data.table: ", packageVersion("data.table"))), "versions.yml")

result_file <- function(method, kind) {
    i <- which(method_of == method & kind_of == kind)
    if (length(i) == 0) return(NULL)
    if (length(i) > 1) stop("More than one result '", kind, "' of ", method)
    list.files(file.path("results", i), full.names = TRUE)[1]
}
read_result <- function(method, kind) {
    file <- result_file(method, kind)
    if (is.null(file)) NULL else fread(file, na.strings = c("", "NA"), colClasses = list(character = "sample"))
}
write_table <- function(x, name) fwrite(x, paste0(prefix, "_", name, ".tsv"), sep = "\\t", na = "", quote = FALSE)
pairs <- t(combn(methods, 2))
pair_name <- paste(pairs[, 1], pairs[, 2], sep = " / ")

# ---- Beta values of the filtered data, on the CpGs and arrays of every method
filtered <- lapply(setNames(methods, methods), function(method) loadHDF5SummarizedExperiment(result_file(method, "filtered")))
arrays <- sort(Reduce(intersect, lapply(filtered, colnames)))
cpgs <- lapply(filtered, rownames)
shared <- Reduce(intersect, cpgs)
if (length(arrays) == 0 || length(shared) == 0) stop("The methods have no array or no CpG in common")
beta <- lapply(filtered, function(se) {
    x <- as.matrix(assay(se, "beta")[match(shared, rownames(se)), match(arrays, colnames(se)), drop = FALSE])
    dimnames(x) <- list(shared, arrays)
    x
})
missing <- Reduce(`|`, lapply(beta, is.na))
for (method in methods) beta[[method]][missing] <- NA
rm(missing)

all_cpgs <- unique(unlist(cpgs))
kept_by <- do.call(cbind, lapply(cpgs, function(x) all_cpgs %in% x))
combination <- apply(unique(kept_by), 1, function(x) paste(methods[x], collapse = "&"))
code <- drop(kept_by %*% 2^(seq_along(methods) - 1))
counts <- table(factor(code, levels = drop(unique(kept_by) %*% 2^(seq_along(methods) - 1))))
cpg_sets <- data.table(methods = combination, n_methods = lengths(strsplit(combination, "&", fixed = TRUE)), cpgs = as.integer(counts))[order(-n_methods, -cpgs)]
write_table(cpg_sets, "cpg_sets")

attrition <- rbindlist(lapply(methods, function(method) {
    x <- fread(result_file(method, "attrition"))
    data.table(method = method, step = x[["step"]], removed = x[["removed"]], remaining = x[["remaining"]])
}))
write_table(attrition, "probes")

# ---- Per array
array_table <- rbindlist(lapply(arrays, function(array) {
    values <- lapply(beta, function(x) x[, array])
    measured <- !is.na(values[[1]])
    values <- lapply(values, function(x) x[measured])
    ranks <- lapply(values, frank)
    rbindlist(lapply(seq_len(nrow(pairs)), function(k) {
        a <- pairs[k, 1]
        b <- pairs[k, 2]
        d <- values[[b]] - values[[a]]
        data.table(sample = array, method1 = a, method2 = b, cpgs = sum(measured), spearman = cor(ranks[[a]], ranks[[b]]),
                   rmse = sqrt(mean(d^2)), mean_difference = mean(d))
    }))
}))
array_table[, c("spearman", "rmse", "mean_difference") := lapply(.SD, signif, 5), .SDcols = c("spearman", "rmse", "mean_difference")]
write_table(array_table, "arrays")

# ---- Per CpG, in blocks of rows
correlation <- difference <- matrix(NA_real_, length(shared), nrow(pairs))
average <- spread <- matrix(NA_real_, length(shared), length(methods))
for (rows in split(seq_along(shared), ceiling(seq_along(shared) / 50000))) {
    block <- lapply(beta, function(x) x[rows, , drop = FALSE])
    n <- rowSums(!is.na(block[[1]]))
    centre <- lapply(block, rowMeans, na.rm = TRUE)
    residual <- Map(function(x, m) x - m, block, centre)
    squares <- lapply(residual, function(x) rowSums(x^2, na.rm = TRUE))
    average[rows, ] <- do.call(cbind, centre)
    spread[rows, ] <- do.call(cbind, lapply(squares, function(s) sqrt(s / (n - 1))))
    for (k in seq_len(nrow(pairs))) {
        a <- pairs[k, 1]
        b <- pairs[k, 2]
        difference[rows, k] <- rowMeans(abs(block[[b]] - block[[a]]), na.rm = TRUE)
        r <- rowSums(residual[[a]] * residual[[b]], na.rm = TRUE) / sqrt(squares[[a]] * squares[[b]])
        # a correlation over fewer than five arrays says little
        correlation[rows, k] <- ifelse(n >= 5 & is.finite(r), r, NA)
    }
}
smallest <- function(x) { y <- suppressWarnings(apply(x, 1, min, na.rm = TRUE)); ifelse(is.finite(y), y, NA) }
largest <- function(x) { y <- suppressWarnings(apply(x, 1, max, na.rm = TRUE)); ifelse(is.finite(y), y, NA) }
sd_cpg <- rowMeans(spread)
cpg_table <- data.table(cpg_id = shared, mean_beta = round(rowMeans(average), 4), sd = round(sd_cpg, 4),
                        min_correlation = round(smallest(correlation), 4), max_mean_abs_difference = round(largest(difference), 4))
cpg_file <- gzfile(paste0(prefix, "_cpgs.tsv.gz"), "w")
write.table(cpg_table[order(cpg_id)], cpg_file, sep = "\\t", quote = FALSE, row.names = FALSE, na = "")
close(cpg_file)
bins <- cut(sd_cpg, c(0, 0.01, 0.02, 0.05, 0.1, Inf), labels = c("below 0.01", "0.01 to 0.02", "0.02 to 0.05", "0.05 to 0.1", "above 0.1"), right = FALSE)
variability <- rbindlist(lapply(seq_len(nrow(pairs)), function(k) {
    data.table(sd = bins, r = correlation[, k], d = difference[, k])[!is.na(sd), .(method1 = pairs[k, 1], method2 = pairs[k, 2], cpgs = .N,
        median_correlation = round(median(r, na.rm = TRUE), 4), median_abs_difference = round(median(d, na.rm = TRUE), 4)), keyby = sd]
}))
setcolorder(variability, c("method1", "method2"))
write_table(variability, "cpg_variability")

# ---- Replicates: the arrays of one replicate_group in the data of the route, at the
# probes that every method measured and whose CpG every method keeps
qc <- lapply(setNames(methods, methods), read_result, kind = "sample_qc")
first_qc <- qc[[1]]
group_table <- first_qc[status %in% c("PASS", "FLAG", "REPLICATE") & !is.na(replicate_group), .(sample, replicate_group = as.character(replicate_group),
                                                                                             donor = if ("inferred_donor" %in% names(first_qc)) as.character(inferred_donor) else NA_character_)]
# arrays with other genotypes than the first of their group are not replicates
group_table <- group_table[order(replicate_group, sample)][, same := is.na(donor) | is.na(donor[1]) | donor == donor[1], by = replicate_group][(same)]
group_table <- group_table[, if (.N > 1) .SD, by = replicate_group]
replicate_table <- data.table(method = character(), replicate_group = character(), array1 = character(), array2 = character(), probes = integer(),
                              spearman = numeric(), rmse = numeric(), mean_abs_difference = numeric())
reliability <- data.table(method = methods, icc_groups = NA_integer_, icc_median = NA_real_, icc_share_above_0.75 = NA_real_)
if (nrow(group_table) > 0) {
    route <- lapply(setNames(methods, methods), function(method) loadHDF5SummarizedExperiment(result_file(method, "route")))
    probes <- Reduce(intersect, lapply(route, rownames))
    probes <- probes[sub("_.*", "", probes) %in% shared]
    values <- lapply(route, function(se) {
        x <- as.matrix(assay(se, "beta")[match(probes, rownames(se)), match(group_table[["sample"]], colnames(se)), drop = FALSE])
        colnames(x) <- group_table[["sample"]]
        x
    })
    absent <- Reduce(`|`, lapply(values, is.na))
    values <- lapply(values, function(x) { x[absent] <- NA; x })
    group_of <- group_table[["replicate_group"]]
    replicate_table <- rbindlist(lapply(methods, function(method) {
        x <- values[[method]]
        rbindlist(lapply(split(group_table[["sample"]], group_of), function(members) {
            both <- t(combn(members, 2))
            rbindlist(lapply(seq_len(nrow(both)), function(i) {
                a <- x[, both[i, 1]]
                b <- x[, both[i, 2]]
                ok <- !is.na(a) & !is.na(b)
                data.table(array1 = both[i, 1], array2 = both[i, 2], probes = sum(ok), spearman = signif(cor(frank(a[ok]), frank(b[ok])), 5),
                           rmse = signif(sqrt(mean((a[ok] - b[ok])^2)), 5), mean_abs_difference = signif(mean(abs(a[ok] - b[ok])), 5))
            }))
        }), idcol = "replicate_group")[, method := method]
    }))
    setcolorder(replicate_table, c("method", "replicate_group"))
    # Intraclass correlation per probe, one-way random effects, single measurement
    # (ICC(1,1), Shrout and Fleiss 1979), from five or more groups
    n_groups <- uniqueN(group_of)
    if (n_groups >= 5) {
        complete <- rowSums(absent) == 0
        size <- as.vector(table(group_of))
        k0 <- (sum(size) - sum(size^2) / sum(size)) / (n_groups - 1)
        icc <- lapply(values, function(x) {
            x <- x[complete, , drop = FALSE]
            means <- t(rowsum(t(x), group_of)) / rep(size, each = nrow(x))
            within <- rowSums((x - means[, match(group_of, colnames(means))])^2) / (ncol(x) - n_groups)
            between <- drop(((means - rowMeans(x))^2) %*% size) / (n_groups - 1)
            pmax(0, (between - within) / (between + (k0 - 1) * within))
        })
        reliability <- data.table(method = methods, icc_groups = n_groups, icc_median = round(vapply(icc, median, numeric(1), na.rm = TRUE), 4),
                                  icc_share_above_0.75 = round(vapply(icc, function(x) mean(x > 0.75, na.rm = TRUE), numeric(1)), 4))
    }
}
write_table(replicate_table, "replicates")

# ---- Sample QC of each method alone
qc_table <- first_qc[, .(sample, status)]
for (method in methods) {
    own <- qc[[method]][match(qc_table[["sample"]], sample)]
    qc_table[, paste0("status_", method) := own[["status_method"]]]
    qc_table[, paste0("frac_detected_", method) := own[["frac_detected"]]]
    qc_table[, paste0("predicted_sex_", method) := own[[paste0("predicted_sex_", method)]]]
}
write_table(qc_table, "qc")

# ---- Cell fractions, clocks and scores
long <- function(method, kind) {
    x <- read_result(method, kind)
    if (is.null(x)) return(NULL)
    columns <- setdiff(names(x)[vapply(x, is.numeric, logical(1))], c("age", grep("^sum_", names(x), value = TRUE)))
    if (length(columns) == 0) return(NULL)
    melt(x[, c("sample", columns), with = FALSE], id.vars = "sample", variable.name = "measure", value.name = "value", variable.factor = FALSE)[
        , `:=`(method = method, kind = kind, value = as.numeric(value))]
}
values_long <- rbindlist(lapply(c("cells", "clocks", "scores", "signatures"), function(kind) rbindlist(lapply(methods, long, kind = kind))))
measures <- data.table()
if (nrow(values_long) > 0) {
    values_long[kind == "clocks" & grepl("^i?eaa_", measure), kind := "acceleration"]
    values_long[, order := match(measure, unique(measure))]
    values_wide <- dcast(values_long, order + kind + measure + sample ~ method, value.var = "value")[, order := NULL]
    setcolorder(values_wide, c("kind", "measure", "sample", methods))
    write_table(values_wide, "values")
    measures <- rbindlist(lapply(seq_len(nrow(pairs)), function(k) {
        x <- data.table(kind = values_wide[["kind"]], measure = values_wide[["measure"]], a = values_wide[[pairs[k, 1]]], b = values_wide[[pairs[k, 2]]])[!is.na(a) & !is.na(b)]
        x[, {
            d <- b - a
            varies <- .N >= 3 && sd(a) > 0 && sd(b) > 0
            s <- if (.N >= 2) sd(d) else NA_real_
            .(method1 = pairs[k, 1], method2 = pairs[k, 2], n = .N, mean1 = signif(mean(a), 5), mean2 = signif(mean(b), 5), mean_difference = signif(mean(d), 5),
              limit_low = signif(mean(d) - 1.96 * s, 5), limit_high = signif(mean(d) + 1.96 * s, 5),
              difference_in_sd = if (varies) signif(mean(d) / sqrt((var(a) + var(b)) / 2), 4) else NA_real_,
              pearson = if (varies) round(cor(a, b), 4) else NA_real_, spearman = if (varies) round(cor(a, b, method = "spearman"), 4) else NA_real_,
              p_value = if (.N >= 3 && s > 0) signif(2 * pt(-abs(mean(d) / (s / sqrt(.N))), .N - 1), 4) else NA_real_)
        }, by = .(kind, measure)]
    }))
    measures[, p_bonferroni := pmin(1, p_value * sum(!is.na(p_value)))]
} else {
    write_table(data.table(kind = character(), measure = character(), sample = character()), "values")
    measures <- data.table(kind = character(), measure = character(), method1 = character(), method2 = character())
}
write_table(measures, "measures")

# ---- Overview of the methods and of the pairs
# (split() and not a condition on `method`, which inside the brackets is the column)
attrition_by <- split(attrition[!startsWith(step, "report_only_")], by = "method")
replicates_by <- split(replicate_table, by = "method")
overview <- rbindlist(lapply(methods, function(method) {
    steps <- attrition_by[[method]]
    own <- if (is.null(replicates_by[[method]])) replicate_table[0] else replicates_by[[method]]
    data.table(method = method, arrays = length(arrays), arrays_failed_alone = sum(qc_table[[paste0("status_", method)]] == "FAIL", na.rm = TRUE),
               median_undetected = round(1 - median(qc_table[[paste0("frac_detected_", method)]], na.rm = TRUE), 4),
               probes_start = steps[step == "start", remaining][1], probes_kept = tail(steps[["remaining"]], 1),
               cpgs_kept = length(cpgs[[method]]), cpgs_shared = length(shared),
               replicate_pairs = nrow(own), replicate_rmse = if (nrow(own) > 0) signif(mean(own[["rmse"]]), 4) else NA_real_,
               replicate_spearman = if (nrow(own) > 0) signif(mean(own[["spearman"]]), 4) else NA_real_)
}))
overview <- merge(overview, reliability, by = "method", sort = FALSE)
write_table(overview, "overview")

pair_table <- rbindlist(lapply(seq_len(nrow(pairs)), function(k) {
    a <- pairs[k, 1]
    b <- pairs[k, 2]
    x <- array_table[method1 == a & method2 == b]
    alone <- c(paste0("status_", a), paste0("status_", b))
    judged <- qc_table[!is.na(get(alone[1])) & get(alone[1]) != "EXCLUDED"]
    varying <- sd_cpg >= 0.05
    data.table(method1 = a, method2 = b, arrays = length(arrays), cpgs = length(shared), median_spearman = signif(median(x[["spearman"]]), 5), min_spearman = signif(min(x[["spearman"]]), 5),
               median_rmse = signif(median(x[["rmse"]]), 4), median_mean_difference = signif(median(x[["mean_difference"]]), 4),
               cpg_median_correlation = round(median(correlation[, k], na.rm = TRUE), 4),
               variable_cpgs = sum(varying, na.rm = TRUE), variable_cpg_median_correlation = round(median(correlation[which(varying), k], na.rm = TRUE), 4),
               cpg_share_difference_above_0.05 = round(mean(difference[, k] > 0.05, na.rm = TRUE), 4),
               qc_same_status = sum(judged[[alone[1]]] == judged[[alone[2]]]), qc_arrays = nrow(judged))
}))
write_table(pair_table, "pairs")

# ---- MultiQC
section <- function(id, name, description, table) {
    file <- paste0(id, "_mqc.tsv")
    writeLines(c(paste0("# id: '", id, "'"), paste0("# section_name: '", name, "'"), paste0("# description: '", description, "'"), "# plot_type: 'table'"), file)
    fwrite(table, file, sep = "\\t", append = TRUE, col.names = TRUE, quote = FALSE, na = "")
}
section("methods_overview", "Preprocessing methods", "The methods that ran side by side on the same arrays. Replicate RMSE: root mean square difference of the beta values between arrays of one person, lower is better.",
        overview[, .(Method = method, Arrays = arrays, `Failed alone` = arrays_failed_alone, `Undetected (%)` = round(100 * median_undetected, 2), `Probes kept` = probes_kept, `CpGs kept` = cpgs_kept,
                     `CpGs of all methods` = cpgs_shared, `Replicate RMSE` = replicate_rmse, `Median ICC` = icc_median)])
section("methods_pairs", "Agreement of the preprocessing methods", "Median over the arrays of the Spearman correlation and of the root mean square difference of the beta values, and median correlation over the arrays of the CpGs with an SD of at least 0.05.",
        pair_table[, .(Pair = pair_name, Spearman = median_spearman, RMSE = median_rmse, `Mean difference` = median_mean_difference, `Correlation of variable CpGs` = variable_cpg_median_correlation,
                       `Same QC status` = paste(qc_same_status, "of", qc_arrays))])
if (nrow(measures) > 0) {
    wide <- dcast(measures[, .(Measure = factor(measure, unique(measure)), pair = factor(paste(method1, method2, sep = " / "), pair_name), pearson)], Measure ~ pair, value.var = "pearson")
    section("methods_measures", "Cell fractions, clocks and scores by method", "Pearson correlation over the arrays between the values from two methods.", wide)
}
