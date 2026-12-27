#!/usr/bin/env Rscript
#
# The hits of one association model against what is known about their CpGs:
#   1. CpG sets: the CpGs of every clock and DNA methylation score, and the sets
#      of --cpg_sets. Fisher's exact test of the hits among all tested CpGs, for
#      all hits and by direction; BH FDR within contrast and query
#   2. An external association study (--external_ewas): direction of the hits,
#      correlation of z, and replication of the external hits
#   3. CpG and gene expression pairs (--eqtm): genes of the hits, and the share of
#      pairs with a negative effect. The tested and the hit CpGs of every gene are
#      counted for the gene set enrichment (ENRICHMENT_EGENES)
#   4. Purified cell types (--cell_type_reference): the methylation of the hits in
#      every cell type, and whether the hits differ between cell types more often
#      than other CpGs with the same mean methylation. Such hits can come from the
#      cell composition instead of a change within a cell type
# Hits are the CpGs at FDR < 0.05 of the statistics chosen with --correction.
# CpG names of the supplied tables (450K, EPIC v1 or EPIC v2) are matched to the
# CpGs of the data through the legacy IDs of the probe annotation.
#

stats_file <- "${stats}"
annotation_file <- "${annotation}"
clocks_file <- "${clocks_weights}"
scores_file <- "${scores_weights}"
external_file <- "${external}"
sets_file <- "${cpg_sets}"
eqtm_file <- "${eqtm}"
celltypes_file <- "${celltypes}"
prefix <- "${prefix}"

defaults <- list(correction = "bacon", fdr = "0.05", external_p = "9e-8", eqtm_p = "1e-5", cell_type_difference = "0.2")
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
fdr_level <- as.numeric(opts[["fdr"]])
external_p <- as.numeric(opts[["external_p"]])
eqtm_p <- as.numeric(opts[["eqtm_p"]])
cell_type_difference <- as.numeric(opts[["cell_type_difference"]])

suppressPackageStartupMessages(library(data.table))
writeLines(c('"${task.process}":', paste0("    R: ", getRversion()), paste0("    data.table: ", packageVersion("data.table"))), "versions.yml")

# Compressed files are decompressed in R: the image has neither R.utils nor, in
# its Singularity version, gzip
plain <- function(file) {
    if (!grepl("[.]gz\$", file)) return(file)
    out <- tempfile(fileext = ".txt")
    input <- gzfile(file, "r")
    output <- file(out, "w")
    repeat {
        lines <- readLines(input, n = 1e6)
        if (length(lines) == 0) break
        writeLines(lines, output)
    }
    close(input)
    close(output)
    out
}
write_tsv <- function(table, suffix) fwrite(table, paste0(prefix, suffix), sep = "\\t", na = "")
read_table <- function(file, what, required, optional = character()) {
    path <- plain(file)
    header <- names(fread(path, nrows = 0))
    names(header) <- tolower(header)
    absent <- setdiff(required, names(header))
    if (length(absent) > 0) stop("The ", what, " needs the column(s) ", paste(absent, collapse = ", "), "; found: ", paste(header, collapse = ", "))
    columns <- header[intersect(c(required, optional), names(header))]
    table <- fread(path, select = unname(columns), na.strings = c("", "NA"))
    setnames(table, unname(columns), names(columns))
    table[]
}

# Every CpG name with the CpG of the data that it stands for
annotation <- unique(fread(plain(annotation_file), select = c("cpg_id", "epicv1_id", "hm450_id"), colClasses = "character", na.strings = ""))
names_map <- unique(rbind(
    data.table(name = annotation[["cpg_id"]], cpg_id = annotation[["cpg_id"]]),
    annotation[!is.na(epicv1_id), .(name = epicv1_id, cpg_id)],
    annotation[!is.na(hm450_id), .(name = hm450_id, cpg_id)]
))
to_cpg_id <- function(table) {
    table <- copy(table)[, name := sub("_[TB][CO][0-9]+\$", "", as.character(cpg))]
    merge(table, names_map, by = "name", allow.cartesian = TRUE)
}

stats_plain <- plain(stats_file)
stats <- if (file.size(stats_plain) > 1) fread(stats_plain, na.strings = "") else data.table()
if (nrow(stats) > 0) {
    p_column <- if (opts[["correction"]] == "bacon") "p_bacon" else "p_value"
    fdr_column <- if (opts[["correction"]] == "bacon") "fdr_bacon" else "fdr"
    stats <- stats[, .(cpg_id, gene = as.character(gene), contrast = as.character(contrast), t, delta_beta, mean_beta, p = get(p_column), fdr = get(fdr_column))][!is.na(p)]
    stats[, z := sign(t) * qnorm(log(pmax(p, 1e-300) / 2), lower.tail = FALSE, log.p = TRUE)]
    stats[, hit := !is.na(fdr) & fdr < fdr_level]
}
# with --replicate_probe_strategy none the rows are probe IDs: every probe of a CpG gets its names
if (nrow(stats) > 0 && any(grepl("_[TB][CO][0-9]+\$", stats[["cpg_id"]]))) {
    probes <- unique(stats[, .(row = cpg_id, cpg_id = sub("_[TB][CO][0-9]+\$", "", cpg_id))])
    names_map <- merge(names_map, probes, by = "cpg_id", allow.cartesian = TRUE)[, .(name, cpg_id = row)]
}
contrasts <- if (nrow(stats) > 0) unique(stats[["contrast"]]) else character()

# Odds ratio of a feature among the query CpGs against the other tested CpGs
fisher <- function(query, member) {
    counts <- c(sum(query & member), sum(query & !member), sum(!query & member), sum(!query & !member))
    test <- fisher.test(matrix(counts, 2))
    list(odds_ratio = signif(unname(test[["estimate"]]), 4), ci_low = signif(test[["conf.int"]][1], 4), ci_high = signif(test[["conf.int"]][2], 4),
         p_value = signif(test[["p.value"]], 4))
}

# 1. CpG sets
read_sets <- function(file) {
    if (!grepl("[.]gmt([.]gz)?\$", file)) return(read_table(file, "CpG set table (--cpg_sets)", c("set", "cpg"))[, .(set = as.character(set), cpg = as.character(cpg))])
    fields <- strsplit(readLines(plain(file)), "\\t", fixed = TRUE)
    fields <- fields[lengths(fields) > 2]
    if (length(fields) == 0) stop("The GMT file of --cpg_sets has no set: each line needs a name, a description and the CpGs, separated by tabs")
    rbindlist(lapply(fields, function(x) data.table(set = x[1], cpg = x[-(1:2)])))
}
sets <- rbind(
    data.table(source = character(), set = character(), cpg = character()),
    if (nzchar(clocks_file)) read_table(clocks_file, "clock weights table", c("clock", "cpg"))[, .(source = "clock", set = clock, cpg)],
    if (nzchar(scores_file)) read_table(scores_file, "score weights table", c("score", "cpg"))[, .(source = "score", set = score, cpg)],
    if (nzchar(sets_file)) read_sets(sets_file)[, .(source = "user", set, cpg)]
)
sets <- unique(to_cpg_id(sets)[, .(source, set, cpg_id)])
set_names <- unique(sets[, .(source, set)])
result <- data.table(contrast = character(), query = character(), source = character(), set = character(), tested = integer(), set_tested = integer(), hits = integer(),
                     hits_in_set = integer(), share_of_hits = numeric(), odds_ratio = numeric(), ci_low = numeric(), ci_high = numeric(), p_value = numeric(), fdr = numeric())
for (this_contrast in contrasts) {
    s <- stats[contrast == this_contrast]
    queries <- list(all = s[["hit"]], higher = s[["hit"]] & s[["delta_beta"]] > 0, lower = s[["hit"]] & s[["delta_beta"]] < 0)
    for (query_name in names(queries)) {
        query <- queries[[query_name]]
        if (sum(query) == 0 || nrow(set_names) == 0) next
        rows <- rbindlist(lapply(seq_len(nrow(set_names)), function(i) {
            one <- set_names[i]
            member <- s[["cpg_id"]] %in% sets[source == one[["source"]] & set == one[["set"]], cpg_id]
            if (!any(member)) return(NULL)
            c(list(contrast = this_contrast, query = query_name, source = one[["source"]], set = one[["set"]], tested = nrow(s), set_tested = sum(member),
                   hits = sum(query), hits_in_set = sum(query & member), share_of_hits = signif(sum(query & member) / sum(query), 4)), fisher(query, member))
        }))
        if (nrow(rows) == 0) next
        rows[, fdr := signif(p.adjust(p_value, "BH"), 4)]
        result <- rbind(result, rows)
    }
}
write_tsv(result, "_sets.tsv")

# 2. External association study
if (nzchar(external_file)) {
    external <- read_table(external_file, "external association table (--external_ewas)", "cpg", c("effect", "z", "p", "label"))
    if (!any(c("effect", "z") %in% names(external))) stop("The external association table (--external_ewas) needs a column 'effect' or 'z' with the direction of the association")
    if (!"label" %in% names(external)) external[, label := "external"]
    has_p <- "p" %in% names(external)
    if (!"z" %in% names(external)) external[, z := if (has_p) sign(effect) * qnorm(log(pmax(p, 1e-300) / 2), lower.tail = FALSE, log.p = TRUE) else NA_real_]
    if (!has_p) external[, p := if (all(is.na(z))) NA_real_ else 2 * pnorm(-abs(z))]
    external[, sign_external := if ("effect" %in% names(external)) sign(effect) else sign(z)]
    listed <- external[, .(external_cpgs = uniqueN(cpg)), by = label]
    # without any P or z the table is taken as a list of hits
    external[, external_hit := is.na(p) | p < external_p]
    # one row per CpG and study: the smallest P when several names stand for one CpG
    matched <- to_cpg_id(external)[!is.na(sign_external) & sign_external != 0][order(p)]
    matched <- unique(matched, by = c("label", "cpg_id"))[, .(label = as.character(label), cpg_id, z_external = z, p_external = p, sign_external, external_hit)]
    shared <- if (nrow(stats) > 0) merge(stats[, .(contrast, cpg_id, gene, z, delta_beta, p, fdr, hit)], matched, by = "cpg_id", allow.cartesian = TRUE)
              else data.table()
    summary <- data.table()
    if (nrow(shared) > 0) {
        shared[, same_direction := sign(delta_beta) == sign_external]
        # replication looks up only the external hits, so their number sets the correction
        shared[, fdr_lookup := NA_real_]
        shared[external_hit == TRUE, fdr_lookup := p.adjust(p, "BH"), by = .(contrast, label)]
        sign_p <- function(same) if (length(same) > 0) signif(binom.test(sum(same), length(same))[["p.value"]], 4) else NA_real_
        r_of <- function(a, b) {
            use <- is.finite(a) & is.finite(b)
            if (sum(use) >= 10) round(cor(a[use], b[use]), 4) else NA_real_
        }
        share <- function(x) if (length(x) > 0) round(mean(x), 4) else NA_real_
        summary <- shared[, .(
            shared_cpgs = .N,
            hits = sum(hit),
            hits_same_direction = sum(hit & same_direction),
            share_same_direction = share(same_direction[hit]),
            sign_test_p = sign_p(same_direction[hit]),
            r_z = r_of(z, z_external),
            r_z_hits = r_of(z[hit | external_hit], z_external[hit | external_hit]),
            external_hits = sum(external_hit),
            external_hits_same_direction = sum(external_hit & same_direction),
            external_share_same_direction = share(same_direction[external_hit]),
            external_sign_test_p = sign_p(same_direction[external_hit]),
            replicated_lookup = sum(external_hit & same_direction & fdr_lookup < fdr_level, na.rm = TRUE),
            replicated_epigenome_wide = sum(external_hit & same_direction & hit)
        ), by = .(contrast, label)]
        summary[, share_replicated_lookup := ifelse(external_hits > 0, round(replicated_lookup / external_hits, 4), NA_real_)]
        summary <- merge(listed[, .(label = as.character(label), external_cpgs)], summary, by = "label")
        setcolorder(summary, c("contrast", "label"))
        setorder(summary, contrast, label)
    }
    if (nrow(summary) == 0) summary <- data.table(contrast = character(), label = character(), external_cpgs = integer(), shared_cpgs = integer())
    write_tsv(summary, "_external.tsv")
    cpgs <- if (nrow(shared) > 0) shared[order(contrast, label, p), .(contrast, label, cpg_id, gene, delta_beta = signif(delta_beta, 5), z = signif(z, 5), p_value = p, fdr,
                                             z_external = signif(z_external, 5), p_external = signif(p_external, 5), sign_external, external_hit, same_direction,
                                             fdr_lookup = signif(fdr_lookup, 5))]
            else data.table(contrast = character(), label = character(), cpg_id = character())
    connection <- gzfile(paste0(prefix, "_external_cpgs.tsv.gz"), "w")
    write.table(cpgs, connection, sep = "\\t", quote = FALSE, row.names = FALSE, na = "")
    close(connection)
}

# 3. CpG and gene expression pairs
if (nzchar(eqtm_file)) {
    eqtm <- read_table(eqtm_file, "eQTM table (--eqtm)", c("cpg", "gene"), c("effect", "p", "cistrans"))
    if ("cistrans" %in% names(eqtm)) eqtm <- eqtm[toupper(as.character(cistrans)) %in% c("TRUE", "CIS")]
    if ("p" %in% names(eqtm)) eqtm <- eqtm[!is.na(p) & p < eqtm_p] else eqtm[, p := NA_real_]
    if (!"effect" %in% names(eqtm)) eqtm[, effect := NA_real_]
    pairs <- to_cpg_id(eqtm)[order(p)]
    pairs <- unique(pairs, by = c("cpg_id", "gene"))[, .(cpg_id, eqtm_gene = as.character(gene), eqtm_effect = effect, eqtm_p = p)]
    rows <- list()
    summary <- list()
    gene_counts <- list()
    for (this_contrast in contrasts) {
        s <- stats[contrast == this_contrast]
        gene_counts[[this_contrast]] <- merge(pairs[, .(cpg_id, eqtm_gene)], s[, .(contrast, cpg_id, hit)], by = "cpg_id")[
            , .(cpgs = uniqueN(cpg_id), hits = uniqueN(cpg_id[hit])), by = .(contrast, eqtm_gene)][order(eqtm_gene)]
        member <- s[["cpg_id"]] %in% pairs[["cpg_id"]]
        found <- merge(s[hit == TRUE, .(contrast, cpg_id, gene, delta_beta, p_value = p, fdr)], pairs, by = "cpg_id")
        tested_pairs <- pairs[cpg_id %in% s[["cpg_id"]] & !is.na(eqtm_effect)]
        known <- found[!is.na(eqtm_effect)]
        negative <- if (nrow(known) > 0 && nrow(tested_pairs) > nrow(known)) {
            fisher.test(matrix(c(sum(known[["eqtm_effect"]] < 0), sum(known[["eqtm_effect"]] >= 0),
                                 sum(tested_pairs[["eqtm_effect"]] < 0) - sum(known[["eqtm_effect"]] < 0),
                                 sum(tested_pairs[["eqtm_effect"]] >= 0) - sum(known[["eqtm_effect"]] >= 0)), 2))[["p.value"]]
        } else NA_real_
        test <- if (any(s[["hit"]]) && any(member)) fisher(s[["hit"]], member) else list(odds_ratio = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p_value = NA_real_)
        summary[[this_contrast]] <- as.data.table(c(list(contrast = this_contrast, tested = nrow(s), tested_with_eqtm = sum(member), hits = sum(s[["hit"]]),
            hits_with_eqtm = sum(s[["hit"]] & member)), test, list(pairs = nrow(found), genes = uniqueN(found[["eqtm_gene"]]),
            share_negative_hits = if (nrow(known) > 0) round(mean(known[["eqtm_effect"]] < 0), 4) else NA_real_,
            share_negative_tested = if (nrow(tested_pairs) > 0) round(mean(tested_pairs[["eqtm_effect"]] < 0), 4) else NA_real_,
            negative_p = signif(negative, 4))))
        # the expression expected with the trait: the sign of both effects together
        found[, expected_expression := fifelse(is.na(eqtm_effect) | eqtm_effect == 0, NA_character_, fifelse(sign(delta_beta) * sign(eqtm_effect) > 0, "higher", "lower"))]
        rows[[this_contrast]] <- found[order(p_value), .(contrast, cpg_id, gene, delta_beta, p_value, fdr, eqtm_gene, eqtm_effect, eqtm_p, expected_expression)]
    }
    empty <- data.table(contrast = character(), cpg_id = character())
    write_tsv(if (length(rows) > 0) rbindlist(rows) else empty, "_eqtm.tsv")
    write_tsv(if (length(summary) > 0) rbindlist(summary) else empty[, .(contrast)], "_eqtm_summary.tsv")
    write_tsv(if (length(gene_counts) > 0) rbindlist(gene_counts) else data.table(contrast = character(), eqtm_gene = character(), cpgs = integer(), hits = integer()), "_eqtm_genes.tsv")
}

# 4. Purified cell types
if (nzchar(celltypes_file)) {
    reference <- fread(plain(celltypes_file))
    cell_types <- setdiff(names(reference), "cpg")
    # the reference has the names of its own array: the name of the CpG itself first
    reference <- to_cpg_id(reference)[order(cpg_id, name != sub("_[TB][CO][0-9]+\$", "", cpg_id))]
    reference <- unique(reference, by = "cpg_id")[, c("cpg_id", cell_types), with = FALSE]
    values <- as.matrix(reference[, cell_types, with = FALSE])
    # the largest difference between two cell types, and the type farthest from the mean of the others
    from_others <- values - (rowSums(values) - values) / (ncol(values) - 1)
    reference[, difference := round(do.call(pmax, as.data.frame(values)) - do.call(pmin, as.data.frame(values)), 4)]
    reference[, cell_type := cell_types[max.col(abs(from_others), ties.method = "first")]]
    rows <- list()
    levels <- list()
    cpgs <- list()
    for (this_contrast in contrasts) {
        s <- merge(stats[contrast == this_contrast & !is.na(mean_beta)], reference, by = "cpg_id")
        if (nrow(s) == 0) next
        s[, `:=`(differs = difference > cell_type_difference, level = pmin(floor(mean_beta * 10), 9))]
        # share of CpGs that differ between cell types at every level of methylation
        s[, share_at_level := mean(differs), by = level]
        total_hits <- stats[contrast == this_contrast, sum(hit)]
        queries <- list(tested = rep(TRUE, nrow(s)), all = s[["hit"]], higher = s[["hit"]] & s[["delta_beta"]] > 0, lower = s[["hit"]] & s[["delta_beta"]] < 0)
        for (query_name in names(queries)) {
            query <- queries[[query_name]]
            if (!any(query)) next
            q <- s[query]
            levels[[paste(this_contrast, query_name)]] <- rbindlist(lapply(cell_types, function(type) {
                at <- quantile(q[[type]], c(0.1, 0.25, 0.5, 0.75, 0.9), names = FALSE)
                data.table(contrast = this_contrast, query = query_name, cell_type = type, cpgs = nrow(q), q10 = round(at[1], 4), q25 = round(at[2], 4),
                           median = round(at[3], 4), q75 = round(at[4], 4), q90 = round(at[5], 4))
            }))
            if (query_name == "tested") next
            # odds of a difference between cell types, hits against the other CpGs of the same level
            usable <- s[, .(varies = uniqueN(differs) == 2, both = any(query[.I]) && !all(query[.I])), by = level][varies & both, level]
            inside <- s[["level"]] %in% usable
            test <- if (length(usable) > 1) {
                counts <- table(factor(query[inside], c(TRUE, FALSE)), factor(s[["differs"]][inside], c(TRUE, FALSE)), s[["level"]][inside])
                # the test multiplies the counts, which overflows integers with 850,000 CpGs
                storage.mode(counts) <- "double"
                fit <- mantelhaen.test(counts)
                list(odds_ratio = unname(fit[["estimate"]]), ci_low = fit[["conf.int"]][1], ci_high = fit[["conf.int"]][2], p_value = fit[["p.value"]])
            } else if (length(usable) == 1) {
                fisher(query[inside], s[["differs"]][inside])
            } else list(odds_ratio = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p_value = NA_real_)
            typical <- q[differs == TRUE, .N, by = cell_type][order(-N, cell_type)]
            rows[[paste(this_contrast, query_name)]] <- data.table(contrast = this_contrast, query = query_name, hits = if (query_name == "all") total_hits else stats[contrast == this_contrast, sum(hit & (delta_beta > 0) == (query_name == "higher"))],
                hits_in_reference = nrow(q), hits_that_differ = sum(q[["differs"]]), share_that_differ = round(mean(q[["differs"]]), 4),
                share_expected = round(mean(q[["share_at_level"]]), 4), share_tested = round(mean(s[["differs"]]), 4),
                odds_ratio = signif(test[["odds_ratio"]], 4), ci_low = signif(test[["ci_low"]], 4), ci_high = signif(test[["ci_high"]], 4), p_value = signif(test[["p_value"]], 4),
                main_cell_type = if (nrow(typical) > 0) typical[["cell_type"]][1] else NA_character_,
                share_main_cell_type = if (nrow(typical) > 0) round(typical[["N"]][1] / sum(typical[["N"]]), 4) else NA_real_)
        }
        cpgs[[this_contrast]] <- s[hit == TRUE][order(p), c("contrast", "cpg_id", "gene", "delta_beta", "p", "fdr", "mean_beta", cell_types, "difference", "cell_type"), with = FALSE]
    }
    write_tsv(if (length(rows) > 0) rbindlist(rows) else data.table(contrast = character(), query = character()), "_celltypes.tsv")
    write_tsv(if (length(levels) > 0) rbindlist(levels) else data.table(contrast = character(), query = character(), cell_type = character()), "_celltypes_levels.tsv")
    write_tsv(if (length(cpgs) > 0) setnames(rbindlist(cpgs), "p", "p_value") else data.table(contrast = character(), cpg_id = character()), "_celltypes_cpgs.tsv")
}
