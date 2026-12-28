#!/usr/bin/env Rscript
#
# One association model fitted on the data of several preprocessing methods: do the
# methods find the same CpGs? The arrays and the model are the same, so differences
# come from the beta values and the probes kept.
#   methods  per contrast and method: CpGs tested, lambda, hits
#   pairs    per contrast and pair of methods: correlation of the effects (M-values) and
#            of the t-statistics over the shared CpGs, hits in both, hits with the same
#            direction and P < 0.05 in the other method, overlap of the 100 CpGs with the
#            smallest P
#   hits     per CpG that is a hit with any method: effect and P-value with each method
# Hits: FDR < 0.05 on the bacon-corrected P-values (--correction bacon) or on the
# uncorrected ones (none), like in every other step. The effects of the same arrays
# are not independent between the methods, so agreement is no replication.
#

prefix <- "${prefix}"
model <- "${meta.id}"
methods <- strsplit("${methods.join(',')}", ",", fixed = TRUE)[[1]]

defaults <- list(correction = "bacon", p_epigenome_wide = "9e-8")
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
if (!opts[["correction"]] %in% c("bacon", "none")) stop("Unknown --correction: ", opts[["correction"]])
p_column <- if (opts[["correction"]] == "bacon") "p_bacon" else "p_value"
fdr_column <- if (opts[["correction"]] == "bacon") "fdr_bacon" else "fdr"
p_epigenome_wide <- as.numeric(opts[["p_epigenome_wide"]])

suppressPackageStartupMessages(library(data.table))
setDTthreads(${task.cpus})
writeLines(c('"${task.process}":', paste0("    data.table: ", packageVersion("data.table"))), "versions.yml")

columns <- c("cpg_id", "chr", "pos", "gene", "contrast", "logfc_m", "delta_beta", "t", "p_value")
stats <- rbindlist(lapply(seq_along(methods), function(i) {
    file <- list.files(file.path("stats", i), full.names = TRUE)[1]
    # the file is empty when the model could not be fitted
    if (length(readLines(gzfile(file), n = 2)) < 2) return(NULL)
    # fread reads .gz files only with R.utils
    x <- fread(cmd = paste("gzip -dc", shQuote(file)), na.strings = c("", "NA"), colClasses = list(character = c("cpg_id", "chr", "gene", "contrast")))
    x <- x[!is.na(p_value)]
    x[, `:=`(p = get(p_column), q = get(fdr_column), method = methods[i])]
    x[, c(columns, "p", "q", "method"), with = FALSE]
}))
if (nrow(stats) == 0) {
    stats <- data.table(cpg_id = character(), chr = character(), pos = integer(), gene = character(), contrast = character(), logfc_m = numeric(), delta_beta = numeric(),
                        t = numeric(), p_value = numeric(), p = numeric(), q = numeric(), method = character())
}
stats[, hit := !is.na(q) & q < 0.05]
lambda <- function(p) qchisq(median(p, na.rm = TRUE), 1, lower.tail = FALSE) / qchisq(0.5, 1)

method_table <- stats[, .(cpgs = .N, lambda = round(lambda(p_value), 3), lambda_used = round(lambda(p), 3), hits = sum(hit),
                          hits_epigenome_wide = sum(p < p_epigenome_wide, na.rm = TRUE), smallest_p = signif(min(p, na.rm = TRUE), 3)), by = .(contrast, method)]
pair_table <- rbindlist(lapply(split(stats, by = "contrast", sorted = FALSE), function(s) {
    tested <- methods[methods %in% s[["method"]]]
    if (length(tested) < 2) return(NULL)
    rbindlist(lapply(combn(tested, 2, simplify = FALSE), function(pair) {
        x <- merge(s[method == pair[1]], s[method == pair[2]], by = "cpg_id", suffixes = c("1", "2"))
        same <- sign(x[["logfc_m1"]]) == sign(x[["logfc_m2"]])
        either <- x[["hit1"]] | x[["hit2"]]
        top <- lapply(1:2, function(i) x[["cpg_id"]][head(order(x[[paste0("p", i)]]), 100)])
        share <- function(hit, other_p) if (any(hit)) round(mean(same[hit] & other_p[hit] < 0.05), 4) else NA_real_
        data.table(contrast = s[["contrast"]][1], method1 = pair[1], method2 = pair[2], cpgs = nrow(x),
                   effect_correlation = round(cor(x[["logfc_m1"]], x[["logfc_m2"]]), 4), t_correlation = round(cor(x[["t1"]], x[["t2"]]), 4),
                   effect_correlation_hits = if (sum(either) >= 3) round(cor(x[["logfc_m1"]][either], x[["logfc_m2"]][either]), 4) else NA_real_,
                   hits1 = sum(x[["hit1"]]), hits2 = sum(x[["hit2"]]), hits_both = sum(x[["hit1"]] & x[["hit2"]]),
                   hits_both_same_direction = sum(x[["hit1"]] & x[["hit2"]] & same),
                   jaccard = if (any(either)) round(sum(x[["hit1"]] & x[["hit2"]]) / sum(either), 4) else NA_real_,
                   hits1_supported_by2 = share(x[["hit1"]], x[["p2"]]), hits2_supported_by1 = share(x[["hit2"]], x[["p1"]]),
                   top100_overlap = length(intersect(top[[1]], top[[2]])))
    }))
}))
if (nrow(pair_table) == 0) {
    pair_table <- data.table(contrast = character(), method1 = character(), method2 = character(), cpgs = integer(), effect_correlation = numeric(), hits1 = integer(), hits2 = integer(), hits_both = integer())
}

# Every CpG that is a hit with any method, with its result from all of them
hit_keys <- unique(stats[(hit), .(contrast, cpg_id)])
hits <- stats[hit_keys, on = c("contrast", "cpg_id")]
if (nrow(hits) > 0) {
    first <- hits[, .(chr = chr[1], pos = pos[1], gene = gene[1], methods_tested = .N, methods_hit = sum(hit), same_direction = uniqueN(sign(logfc_m)) == 1,
                      hit_with = paste(method[hit], collapse = ";"), smallest_p = min(p, na.rm = TRUE)), by = .(contrast, cpg_id)]
    hits[, `:=`(method = factor(method, methods), delta_beta = signif(delta_beta, 4), p = signif(p, 4))]
    wide <- dcast(hits, contrast + cpg_id ~ method, value.var = c("delta_beta", "p"))
    hits <- merge(first, wide, by = c("contrast", "cpg_id"))[order(contrast, -methods_hit, smallest_p)][, smallest_p := NULL]
} else {
    hits <- data.table(contrast = character(), cpg_id = character(), chr = character(), pos = integer(), gene = character(), methods_tested = integer(), methods_hit = integer(),
                       same_direction = logical(), hit_with = character())
}
fwrite(method_table, paste0(prefix, "_methods.tsv"), sep = "\\t", na = "", quote = FALSE)
fwrite(pair_table, paste0(prefix, "_pairs.tsv"), sep = "\\t", na = "", quote = FALSE)
hits_file <- gzfile(paste0(prefix, "_hits.tsv.gz"), "w")
write.table(hits, hits_file, sep = "\\t", quote = FALSE, row.names = FALSE, na = "")
close(hits_file)

# No MultiQC table when fewer than two methods could fit the model
if (nrow(pair_table) == 0) quit(save = "no")
id <- paste0("methods_ewas_", gsub("[^A-Za-z0-9_]+", "_", model))
file <- paste0(prefix, "_mqc.tsv")
writeLines(c(paste0("# id: '", id, "'"), paste0("# section_name: 'Methods: model ", model, "'"),
    "# description: 'The same association model on the data of two preprocessing methods, at the CpGs both keep. Hits: FDR below 0.05.'", "# plot_type: 'table'"), file)
shown <- pair_table[, .(Pair = paste0(contrast, ": ", method1, " / ", method2), CpGs = cpgs, `Effect correlation` = effect_correlation, `Hits, first` = hits1, `Hits, second` = hits2, `Hits, both` = hits_both)]
fwrite(shown, file, sep = "\\t", append = TRUE, col.names = TRUE, quote = FALSE, na = "")
