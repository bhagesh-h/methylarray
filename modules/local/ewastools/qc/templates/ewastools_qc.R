#!/usr/bin/env Rscript
#
# Sample QC with ewastools on all arrays, following the package's recommended
# workflow:
#   - Illumina BeadArray Controls Reporter metrics against Illumina's thresholds
#     (raw intensities)
#   - normalised X and Y intensities and the predicted sex (dye-bias corrected
#     intensities before detection masking, so the Y probes are kept)
#   - SNP probe genotypes (detection-masked at p > 0.01, dye-bias corrected):
#     contamination score, inferred donors and conflicts with the expected donors
#     (replicate_group, otherwise the sample itself)
#   - with --genotypes: the array genotypes against those of a VCF file, to find
#     swapped samples
# Nothing is removed here: SAMPLEQC_SUMMARY applies the thresholds.
#

prefix <- "${prefix}"
samples_file <- "${samples}"
genotypes_file <- "${genotypes}"
snp_annotation_file <- "${snp_annotation}"

defaults <- list(platform = "EPICv2", snp_outlier_threshold = "-4")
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
snp_outlier_threshold <- as.numeric(opts[["snp_outlier_threshold"]])

# ewastools is not on conda or CRAN: install the staged source (pure R, a pinned
# GitHub commit) into the task directory
Sys.setenv(HOME = getwd())
library_dir <- file.path(getwd(), "rlib")
dir.create(library_dir, showWarnings = FALSE)
install.packages("${ewastools_source}", lib = library_dir, repos = NULL, type = "source", quiet = TRUE)
suppressPackageStartupMessages({
    library(ewastools, lib.loc = library_dir)
    library(data.table)
})

# Arrays, sorted by sample name for a stable row order
samples <- read.delim(samples_file, colClasses = "character", na.strings = c("", "NA"), check.names = FALSE)
samples <- samples[order(samples[["sample"]]), , drop = FALSE]
n <- nrow(samples)

raw <- read_idats(file.path("idat", samples[["idat_prefix"]]), quiet = TRUE)
if (raw[["platform"]] != opts[["platform"]]) {
    stop("The IDAT files are ", raw[["platform"]], " arrays, but the run is set to --platform ", opts[["platform"]])
}

# Control metrics: one column per metric, and the metrics below Illumina's threshold
metrics <- control_metrics(raw)
# control_metrics matches 'NP (C)' and 'NP (G)' as name prefixes, which on EPIC v2
# also selects the dark 'NP (G) 1' to 'NP (G) 5' controls and fails every array.
# Recompute both non-polymorphic metrics from the four classic controls, as the
# Illumina BeadArray Controls Reporter defines them.
controls <- raw[["controls"]]
np_cg <- controls[group == "NON-POLYMORPHIC" & name %in% c("NP (C)", "NP (G)"), index]
np_at <- controls[group == "NON-POLYMORPHIC" & name %in% c("NP (A)", "NP (T)"), index]
if (length(np_cg) == 2 && length(np_at) == 2) {
    green <- raw[["ctrlG"]]
    red <- raw[["ctrlR"]]
    metrics[["Non-polymorphic Green"]] <- structure(
        apply(green[np_cg, , drop = FALSE], 2, min) / apply(green[np_at, , drop = FALSE], 2, max), threshold = 5)
    metrics[["Non-polymorphic Red"]] <- structure(
        apply(red[np_at, , drop = FALSE], 2, min) / apply(red[np_cg, , drop = FALSE], 2, max), threshold = 5)
}
below <- do.call(cbind, lapply(metrics, function(metric) metric < attr(metric, "threshold")))
below[is.na(below)] <- FALSE
metric_names <- names(metrics)
failed_controls <- apply(below, 1, function(row) paste(metric_names[row], collapse = ";"))
metric_table <- as.data.frame(lapply(metrics, function(metric) signif(as.numeric(metric), 4)))
names(metric_table) <- paste0("ctrl_", gsub("[^a-z0-9]+", "_", tolower(metric_names)))

# Control-probe intensities of both channels, for the control-probe PCs (one row
# per probe and channel, one column per array)
control_info <- raw[["controls"]]
control_table <- data.table(
    channel = rep(c("green", "red"), each = nrow(control_info)),
    group = rep(control_info[["group"]], 2),
    name = rep(control_info[["name"]], 2),
    as.data.table(rbind(raw[["ctrlG"]], raw[["ctrlR"]]))
)
setnames(control_table, 4:ncol(control_table), samples[["sample"]])
fwrite(control_table, paste0(prefix, "_controls.tsv.gz"), sep = "\\t")

# Sex: normalised X and Y intensities; predict_sex needs reported males and females
xy <- check_sex(correct_dye_bias(raw))
male <- which(samples[["reported_sex"]] %in% "M")
female <- which(samples[["reported_sex"]] %in% "F")
predicted <- rep(NA_character_, n)
if (length(male) > 0 && length(female) > 0) {
    predicted <- c(m = "male", f = "female")[as.character(predict_sex(xy[["X"]], xy[["Y"]], male, female))]
}

# SNP genotypes
raw <- correct_dye_bias(mask(detectionP(raw), 0.01))
snp_rows <- raw[["manifest"]][probe_type == "rs", index]
snp_ids <- raw[["manifest"]][probe_type == "rs", probe_id]
snps <- beta_values(raw)[snp_rows, , drop = FALSE]
rm(raw)
invisible(gc())
genotypes <- call_genotypes(snps, learn = FALSE)
snp_outlier <- snp_outliers(genotypes)
inferred_donor <- enumerate_sample_donors(genotypes)

# Identity conflicts among the arrays below the contamination threshold
expected_donor <- ifelse(is.na(samples[["replicate_group"]]), samples[["sample"]], samples[["replicate_group"]])
keep <- which(snp_outlier <= snp_outlier_threshold)
conflicts <- NULL
if (length(keep) >= 2) {
    subset_genotypes <- genotypes
    subset_genotypes[["snps"]] <- genotypes[["snps"]][, keep, drop = FALSE]
    subset_genotypes[["outliers"]] <- genotypes[["outliers"]][, keep, drop = FALSE]
    subset_genotypes[["gamma"]] <- lapply(genotypes[["gamma"]], function(g) g[, keep, drop = FALSE])
    conflicts <- check_snp_agreement(subset_genotypes, expected_donor[keep], samples[["sample"]][keep])
}
conflict_table <- data.table(group = integer(), sample1 = character(), expected_donor1 = character(),
                             sample2 = character(), expected_donor2 = character(), agreement = numeric())
if (!is.null(conflicts)) {
    conflict_table <- rbindlist(conflicts, idcol = "group")
    setnames(conflict_table, c("donor1", "donor2"), c("expected_donor1", "expected_donor2"))
    setcolorder(conflict_table, names(conflict_table)[c(1, 3, 2, 5, 4, 6)])
    conflict_table[, agreement := round(agreement, 4)]
}
in_conflict <- samples[["sample"]] %in% c(conflict_table[["sample1"]], conflict_table[["sample2"]])

qc <- data.frame(
    sample = samples[["sample"]],
    platform = opts[["platform"]],
    control_failed = rowSums(below) > 0,
    failed_controls = failed_controls,
    sex_x = round(xy[["X"]], 4),
    sex_y = round(xy[["Y"]], 4),
    predicted_sex = unname(predicted),
    snp_outlier = round(snp_outlier, 3),
    num_snp_probes = colSums(!is.na(snps)),
    inferred_donor = inferred_donor,
    identity_conflict = in_conflict,
    metric_table,
    check.names = FALSE
)

# SNP summaries (aggregates only, no genotypes are published): genotypes called
# from the SNP probe betas (below 0.2, 0.2 to 0.8, above 0.8 = 0, 1, 2 B
# alleles). SNPs at which men are almost never heterozygous (below 2%) and
# women often are (above 10%) behave as X-chromosome SNPs; sex is the reported
# sex, or the predicted sex where none is reported. Per array: share of
# heterozygous calls at the autosomal and the X-like SNPs, and the highest share
# of identical autosomal genotypes with any other array. Histograms of the SNP
# betas and of the pairwise agreement.
geno <- ifelse(snps < 0.2, 0L, ifelse(snps > 0.8, 2L, 1L))
rs <- sub("_.*", "", snp_ids)
sex <- ifelse(samples[["reported_sex"]] %in% c("M", "F"), samples[["reported_sex"]], c(male = "M", female = "F")[predicted])
x_like <- rep(FALSE, nrow(geno))
if (sum(sex %in% "M") >= 5 && sum(sex %in% "F") >= 5) {
    het_men <- rowMeans(geno[, sex %in% "M", drop = FALSE] == 1L, na.rm = TRUE)
    het_women <- rowMeans(geno[, sex %in% "F", drop = FALSE] == 1L, na.rm = TRUE)
    x_like <- !is.na(het_men) & !is.na(het_women) & het_men < 0.02 & het_women > 0.10
}
# Some SNP probes of the array do not genotype and read as heterozygous in almost
# everyone. As kinship tools do (MethylGenotyper, Jiang et al. 2024: Hardy-Weinberg
# P < 1e-6), SNPs with more heterozygotes than possible are left out of the
# relatedness and of the genotype comparison: exact one-sided test (Wigginton et al.
# 2005) in one array per donor. Only an excess counts, since a mixture of ancestries
# gives a deficit at good SNPs. That P-value needs 24 donors, so from 10 donors on
# SNPs heterozygous in more than 90% of them are left out too.
excess_heterozygosity <- function(calls) {
    counts <- table(factor(calls, levels = 0:2))
    n_calls <- sum(counts)
    rare <- 2 * min(counts[c("0", "2")]) + counts[["1"]]
    het <- seq(rare %% 2, rare, by = 2)
    weight <- het * log(2) - lfactorial(het) - lfactorial((rare - het) / 2) - lfactorial(n_calls - het - (rare - het) / 2)
    weight <- exp(weight - max(weight))
    sum(weight[het >= counts[["1"]]]) / sum(weight)
}
donors <- which(snp_outlier <= snp_outlier_threshold & !duplicated(inferred_donor))
not_genotyping <- rep(FALSE, nrow(geno))
if (length(donors) >= 10) {
    not_genotyping <- apply(geno[, donors, drop = FALSE], 1, function(calls) {
        calls <- calls[!is.na(calls)]
        length(calls) >= 10 && (excess_heterozygosity(calls) < 1e-6 || mean(calls == 1L) > 0.9)
    }) & !x_like
}
autosomal <- !x_like & !not_genotyping & !duplicated(rs)
left_out <- sum(not_genotyping & !duplicated(rs))
g <- geno[autosomal, , drop = FALSE]
# For the SNP associations (--snp_associations): used by that step, not published
rownames(g) <- rs[autosomal]
write.table(data.frame(sample = samples[["sample"]], t(g), check.names = FALSE), paste0(prefix, ".genotypes.tsv"), sep = "\\t", quote = FALSE, row.names = FALSE, na = "")
g[is.na(g)] <- -1L
agreement <- (crossprod(g == 0L) + crossprod(g == 1L) + crossprod(g == 2L)) / max(1, nrow(g))
diag(agreement) <- NA
max_agreement <- if (n > 1) apply(agreement, 2, max, na.rm = TRUE) else rep(NA_real_, n)
x_rows <- x_like & !duplicated(rs)
snp_summary <- data.frame(
    sample = samples[["sample"]],
    sex_used = sex,
    snp_outlier = round(snp_outlier, 3),
    het_share_autosomal = round(colMeans(geno[autosomal, , drop = FALSE] == 1L, na.rm = TRUE), 4),
    het_share_x = if (any(x_rows)) round(colMeans(geno[x_rows, , drop = FALSE] == 1L, na.rm = TRUE), 4) else NA_real_,
    max_agreement = round(max_agreement, 4),
    snps_autosomal = sum(autosomal),
    snps_x_like = sum(x_rows),
    snps_left_out = left_out
)
write.table(snp_summary, paste0(prefix, "_snp_summary.tsv"), sep = "\\t", quote = FALSE, row.names = FALSE, na = "")
histogram <- function(x, breaks, kind) {
    h <- hist(x[is.finite(x)], breaks = breaks, plot = FALSE)
    data.frame(histogram = kind, bin_start = head(breaks, -1), bin_end = tail(breaks, -1), count = h[["counts"]])
}
write.table(rbind(histogram(c(snps[autosomal, ]), seq(0, 1, by = 0.02), "snp_beta"),
                  histogram(agreement[upper.tri(agreement)], seq(0, 1, by = 0.02), "pair_agreement")),
            paste0(prefix, "_snp_histograms.tsv"), sep = "\\t", quote = FALSE, row.names = FALSE)

# MultiQC: SNP summary per array
writeLines(c(
    "# id: 'snp_genotypes'",
    "# section_name: 'SNP genotypes'",
    "# description: 'From the SNP probes of the array (ewastools). Outlier: contamination score, higher (towards 0) is worse. Heterozygous: share of heterozygous calls at the autosomal SNPs and at the SNPs that behave as X-chromosome SNPs (near 0 in men). Max agreement: highest share of identical autosomal genotypes with any other array; values near 1 mean the same person.'",
    "# plot_type: 'table'"
), paste0(prefix, "_snp_mqc.tsv"))
write.table(data.frame(Sample = snp_summary[["sample"]], `SNP outlier` = snp_summary[["snp_outlier"]],
                       `Heterozygous (%)` = round(100 * snp_summary[["het_share_autosomal"]], 1),
                       `Heterozygous X (%)` = round(100 * snp_summary[["het_share_x"]], 1),
                       `Max agreement (%)` = round(100 * snp_summary[["max_agreement"]], 1), check.names = FALSE),
            paste0(prefix, "_snp_mqc.tsv"), sep = "\\t", quote = FALSE, row.names = FALSE, append = TRUE, na = "")
write.table(conflict_table, paste0(prefix, "_snp_conflicts.tsv"), sep = "\\t", quote = FALSE, row.names = FALSE)

# Relatedness of every pair of arrays below the contamination threshold, from
# the autosomal SNP genotypes above:
#   - identity by state (IBS, alleles shared at a SNP: 0, 1 or 2), its mean and
#     variance over the SNPs; plotted against each other this is the omicsPrint
#     plot (van Iterson et al. 2018): identical pairs at mean 2 and variance 0,
#     first-degree relatives between them and the unrelated pairs
#   - log10 likelihood ratios against unrelated (Thompson 1975) for identical,
#     parent-offspring and full-sibling pairs, from their IBD sharing
#     probabilities (k0, k1, k2), allele frequencies of these arrays (shrunk
#     towards 0.5) and a genotype call error of 2%
# A pair is related when its best likelihood ratio exceeds 60 times the number
# of pairs: each ratio has mean 1 for an unrelated pair, so the chance of any
# false call over all pairs and the three relations is at most 5% (Markov
# inequality). The expected log10 ratio of a true first-degree pair shows
# whether this SNP set can detect relatives at all; with the 60 or so SNPs of
# the array it usually cannot, while identical pairs are always detected.
relatedness_tables <- function(G, donors, eps = 0.02, shrink = 5) {
    m <- ncol(G)
    called <- rowSums(!is.na(G))
    p <- (rowSums(G, na.rm = TRUE) + shrink) / (2 * called + 2 * shrink)
    E <- matrix(eps / 2, 3, 3)
    diag(E) <- 1 - eps
    k <- list(identical = c(0, 0, 1), parent_offspring = c(0, 1, 0), siblings = c(0.25, 0.5, 0.25), unrelated = c(1, 0, 0))
    joint <- function(ps, kk) {
        q <- 1 - ps
        hw <- c(q^2, 2 * ps * q, ps^2)
        one <- matrix(c(q^3, ps * q^2, 0, ps * q^2, ps * q, ps^2 * q, 0, ps^2 * q, ps^3), 3, byrow = TRUE)
        E %*% (kk[1] * outer(hw, hw) + kk[2] * one + kk[3] * diag(hw)) %*% t(E)
    }
    ll <- lapply(k, function(kk) matrix(0, m, m))
    count <- ibs_sum <- ibs_sq <- matrix(0, m, m)
    expected <- c(parent_offspring = 0, siblings = 0)
    for (s in seq_len(nrow(G))) {
        i <- which(!is.na(G[s, ]))
        if (length(i) < 2) next
        g <- G[s, i] + 1L
        tables <- lapply(k, function(kk) joint(p[s], kk))
        for (r in names(k)) ll[[r]][i, i] <- ll[[r]][i, i] + log10(tables[[r]][g, g])
        for (r in names(expected)) expected[[r]] <- expected[[r]] + sum(tables[[r]] * log10(tables[[r]] / tables[["unrelated"]]))
        ibs <- 2 - abs(outer(g, g, "-"))
        count[i, i] <- count[i, i] + 1
        ibs_sum[i, i] <- ibs_sum[i, i] + ibs
        ibs_sq[i, i] <- ibs_sq[i, i] + ibs^2
    }
    upper <- which(upper.tri(count), arr.ind = TRUE)
    upper <- upper[order(upper[, 1], upper[, 2]), , drop = FALSE]
    n_pairs <- nrow(upper)
    threshold <- log10(60 * max(1, n_pairs))
    snps <- count[upper]
    lod_identical <- (ll[["identical"]] - ll[["unrelated"]])[upper]
    lod_first <- (pmax(ll[["parent_offspring"]], ll[["siblings"]]) - ll[["unrelated"]])[upper]
    relation <- ifelse(snps < 20, "too few SNPs",
                ifelse(pmax(lod_identical, lod_first) < threshold, "unrelated",
                ifelse(lod_identical >= lod_first, "identical", "first-degree")))
    pairs <- data.frame(
        sample1 = colnames(G)[upper[, 1]],
        sample2 = colnames(G)[upper[, 2]],
        snps = snps,
        ibs_mean = round(ibs_sum[upper] / pmax(snps, 1), 4),
        ibs_var = round(ifelse(snps > 1, (ibs_sq[upper] - ibs_sum[upper]^2 / snps) / (snps - 1), NA), 4),
        lod_identical = round(lod_identical, 2),
        lod_first_degree = round(lod_first, 2),
        relation = relation,
        expected_same_donor = donors[upper[, 1]] == donors[upper[, 2]]
    )
    list(pairs = pairs, threshold = threshold, expected_first_degree = min(expected), snps = sum(called >= 2))
}
G <- geno[autosomal, keep, drop = FALSE]
colnames(G) <- samples[["sample"]][keep]
relatedness <- if (length(keep) >= 2) relatedness_tables(G, expected_donor[keep]) else
    list(pairs = data.frame(sample1 = character(), sample2 = character(), snps = integer(), ibs_mean = numeric(), ibs_var = numeric(),
                            lod_identical = numeric(), lod_first_degree = numeric(), relation = character(), expected_same_donor = logical()),
         threshold = NA_real_, expected_first_degree = NA_real_, snps = sum(autosomal))
pairs <- relatedness[["pairs"]]
related <- pairs[pairs[["relation"]] %in% c("identical", "first-degree"), , drop = FALSE]
if (nrow(pairs) > 0) {
    fwrite(pairs, paste0(prefix, "_relatedness.tsv.gz"), sep = "\\t")
} else {
    # fwrite writes an incomplete gzip stream for a table without rows
    gz <- gzfile(paste0(prefix, "_relatedness.tsv.gz"), "w")
    writeLines(paste(names(pairs), collapse = "\\t"), gz)
    close(gz)
}
write.table(data.frame(
    metric = c("arrays", "snps", "pairs", "lod_threshold", "expected_lod_first_degree", "identical_pairs",
               "identical_pairs_unexpected", "first_degree_pairs", "replicate_pairs_not_identical"),
    value = c(length(keep), relatedness[["snps"]], nrow(pairs), round(relatedness[["threshold"]], 2),
              round(relatedness[["expected_first_degree"]], 2), sum(related[["relation"]] == "identical"),
              sum(related[["relation"]] == "identical" & !related[["expected_same_donor"]]), sum(related[["relation"]] == "first-degree"),
              sum(pairs[["expected_same_donor"]] & pairs[["relation"]] != "identical"))
), paste0(prefix, "_relatedness_summary.tsv"), sep = "\\t", quote = FALSE, row.names = FALSE, na = "")

# External genotypes (--genotypes, VCF): every array against every individual of
# the file, at the autosomal SNP probes with known alleles.
#   - The annotation gives for each probe the hg38 position, the alleles and which
#     of them reads as unmethylated, so the array calls become counts of the
#     alternative allele. A variant of the file is used when its rs number or its
#     hg38 position agrees and it has the same two alleles, in either order.
#   - SNPs with too many heterozygotes are left out, as for the relatedness.
#   - log10 likelihood ratio of the same person against an unrelated one, with the
#     allele frequencies of both sources (shrunk towards 0.5) and an error rate of
#     2%. An array matches above 60 times the number of comparisons, as for the
#     relatedness. Below that the result is unclear when the evidence still favours
#     the expected individual and no other one matches, otherwise a mismatch.
# Expected individual: genotype_id of the samplesheet, otherwise the individual
# named like the replicate_group or the sample.
read_vcf_snps <- function(file, sites) {
    con <- if (grepl("[.]b?gz\$", file)) gzfile(file, "r") else file(file, "r")
    on.exit(close(con))
    individuals <- NULL
    found <- list()
    repeat {
        lines <- readLines(con, n = 20000L)
        if (length(lines) == 0) break
        if (is.null(individuals)) {
            header <- grep("^#CHROM\\t", lines, value = TRUE)
            if (length(header) > 0) {
                individuals <- strsplit(header[1], "\\t", fixed = TRUE)[[1]][-(1:9)]
                if (length(individuals) == 0 || anyNA(individuals)) stop("--genotypes: the VCF file has no genotype columns")
            }
        }
        lines <- lines[!startsWith(lines, "#")]
        if (length(lines) == 0) next
        if (is.null(individuals)) stop("--genotypes: not a VCF file with a #CHROM header line")
        # Only the first columns are split for every variant; the genotypes of the few SNPs of the array
        start <- tstrsplit(substr(lines, 1, 400), "\\t", fixed = TRUE, keep = 1:3)
        position <- paste(sub("^chr", "", start[[1]]), start[[2]])
        rs <- sub("[;:_].*", "", start[[3]])
        row <- match(rs, sites[["rs"]])
        row[is.na(row)] <- match(rs[is.na(row)], sites[["rs_now"]])
        row[is.na(row)] <- match(position[is.na(row)], sites[["position"]])
        for (i in which(!is.na(row))) {
            f <- strsplit(lines[i], "\\t", fixed = TRUE)[[1]]
            site <- sites[row[i], ]
            alleles <- toupper(f[4:5])
            # files written by PLINK can have the two alleles in the other order
            swapped <- identical(alleles, c(site[["alt"]], site[["ref"]]))
            if (!swapped && !identical(alleles, c(site[["ref"]], site[["alt"]]))) next
            if (!"GT" %in% strsplit(f[9], ":", fixed = TRUE)[[1]][1]) next
            gt <- gsub("|", "/", sub(":.*", "", f[-(1:9)]), fixed = TRUE)
            copies <- unname(c("0/0" = 0L, "0/1" = 1L, "1/0" = 1L, "1/1" = 2L)[gt])
            found[[site[["rs"]]]] <- if (swapped) 2L - copies else copies
        }
    }
    if (is.null(individuals)) stop("--genotypes: not a VCF file with a #CHROM header line")
    if (length(found) == 0) return(matrix(integer(), 0, length(individuals), dimnames = list(NULL, individuals)))
    matrix(unlist(found), nrow = length(found), byrow = TRUE, dimnames = list(names(found), individuals))
}
same_person <- function(array, external, eps = 0.02, shrink = 5) {
    copies <- rowSums(array, na.rm = TRUE) + rowSums(external, na.rm = TRUE)
    called <- rowSums(!is.na(array)) + rowSums(!is.na(external))
    p <- (copies + shrink) / (2 * called + 2 * shrink)
    error <- matrix(eps / 2, 3, 3)
    diag(error) <- 1 - eps
    lod <- shared <- agree <- matrix(0, ncol(array), ncol(external), dimnames = list(colnames(array), colnames(external)))
    for (s in seq_len(nrow(array))) {
        a <- which(!is.na(array[s, ]))
        x <- which(!is.na(external[s, ]))
        if (length(a) == 0 || length(x) == 0) next
        hw <- c((1 - p[s])^2, 2 * p[s] * (1 - p[s]), p[s]^2)
        observed <- as.vector(error %*% hw)
        ratio <- log10((error %*% diag(hw) %*% t(error)) / outer(observed, observed))
        lod[a, x] <- lod[a, x] + ratio[array[s, a] + 1L, external[s, x] + 1L]
        shared[a, x] <- shared[a, x] + 1
        agree[a, x] <- agree[a, x] + outer(array[s, a], external[s, x], "==")
    }
    list(lod = lod, snps = shared, agreement = agree / pmax(shared, 1))
}
if (nzchar(genotypes_file)) {
    # the text connection reads the compressed file without the R.utils package
    sites <- fread(text = readLines(gzfile(snp_annotation_file)), na.strings = c("", "NA"), colClasses = "character")
    sites <- sites[grepl("^rs[0-9]+", Probe_ID) & chrm %in% paste0("chr", 1:22) & grepl("^rs[0-9]+[.][ACGT]>[ACGT]\$", sites[["rs"]])]
    # rs: name of the probe; rs_now: current rs number of the SNP, when the older one was merged into it
    sites <- data.frame(rs = sub("_.*", "", sites[["Probe_ID"]]), rs_now = sub("[.].*", "", sites[["rs"]]),
                        position = paste(sub("^chr", "", sites[["chrm"]]), sites[["end"]]),
                        ref = sub(".*[.](.)>.", "\\\\1", sites[["rs"]]), alt = sub(".*>", "", sites[["rs"]]), unmethylated = sites[["U"]])
    sites <- sites[!duplicated(sites[["rs"]]) & sites[["rs"]] %in% rs, , drop = FALSE]
    calls <- geno[match(sites[["rs"]], rs), , drop = FALSE]
    dimnames(calls) <- list(sites[["rs"]], samples[["sample"]])
    alternative_unmethylated <- sites[["unmethylated"]] == "ALT"
    calls[alternative_unmethylated, ] <- 2L - calls[alternative_unmethylated, ]
    genotyping <- !sites[["rs"]] %in% rs[not_genotyping]
    sites <- sites[genotyping, , drop = FALSE]
    calls <- calls[genotyping, , drop = FALSE]
    external <- read_vcf_snps(genotypes_file, sites)
    if (nrow(external) < 20) {
        stop("--genotypes: ", nrow(external), " of the ", nrow(sites), " usable SNPs of the array are in the VCF file, at least 20 are needed. ",
             "The SNPs are found by rs number (ID column) or by position (hg38), with single-letter REF and ALT alleles")
    }
    comparison <- same_person(calls[rownames(external), , drop = FALSE], external)
    threshold <- log10(60 * length(comparison[["lod"]]))
    given <- if ("genotype_id" %in% names(samples)) samples[["genotype_id"]] else rep(NA_character_, n)
    unknown <- setdiff(na.omit(given), colnames(external))
    if (length(unknown) > 0) stop("Samplesheet: genotype_id not among the individuals of --genotypes: ", paste(head(unknown, 5), collapse = ", "))
    named <- function(x) ifelse(x %in% colnames(external), x, NA_character_)
    expected <- fcoalesce(given, named(samples[["replicate_group"]]), named(samples[["sample"]]))
    best <- colnames(external)[apply(comparison[["lod"]], 1, which.max)]
    pick <- function(table, individual) ifelse(is.na(individual), NA_real_, table[cbind(seq_len(n), match(individual, colnames(external)))])
    lod_expected <- pick(comparison[["lod"]], expected)
    lod_best <- pick(comparison[["lod"]], best)
    snps_used <- pick(comparison[["snps"]], fcoalesce(expected, best))
    concordance <- data.frame(
        sample = samples[["sample"]],
        expected = expected,
        snps = snps_used,
        agreement = round(pick(comparison[["agreement"]], expected), 4),
        lod = round(lod_expected, 2),
        best_match = ifelse(lod_best > threshold, best, NA_character_),
        best_agreement = ifelse(lod_best > threshold, round(pick(comparison[["agreement"]], best), 4), NA_real_),
        best_lod = ifelse(lod_best > threshold, round(lod_best, 2), NA_real_),
        result = ifelse(snps_used < 20, "too_few_snps",
                 ifelse(!is.na(expected), ifelse(lod_expected > threshold, "match", ifelse(lod_expected > 0 & lod_best <= threshold, "unclear", "mismatch")),
                 ifelse(lod_best > threshold, "match_without_expectation", "not_in_genotypes")))
    )
    write.table(concordance, paste0(prefix, "_genotype_concordance.tsv"), sep = "\\t", quote = FALSE, row.names = FALSE, na = "")
    qc[["genotype_expected"]] <- concordance[["expected"]]
    qc[["genotype_best_match"]] <- concordance[["best_match"]]
    qc[["genotype_result"]] <- concordance[["result"]]
    writeLines(c(
        "# id: 'genotype_concordance'",
        "# section_name: 'Genotype concordance'",
        paste0("# description: 'The SNP probes of every array against the ", ncol(external), " individuals of --genotypes, at up to ", nrow(external),
               " SNPs. LOD: log10 likelihood ratio of the same person against an unrelated one; an array matches above ", round(threshold, 1),
               ". A mismatch with another best match points to swapped samples.'"),
        "# plot_type: 'table'"
    ), paste0(prefix, "_genotype_mqc.tsv"))
    write.table(data.frame(Sample = concordance[["sample"]], Result = gsub("_", " ", concordance[["result"]]), Expected = concordance[["expected"]],
                           `Best match` = concordance[["best_match"]], SNPs = concordance[["snps"]],
                           `Agreement (%)` = round(100 * concordance[["agreement"]], 1), LOD = concordance[["lod"]], check.names = FALSE),
                paste0(prefix, "_genotype_mqc.tsv"), sep = "\\t", quote = FALSE, row.names = FALSE, append = TRUE, na = "")
}

# Related arrays of each array, e.g. "B (identical); C (first-degree)"
qc[["relatives"]] <- vapply(qc[["sample"]], function(s) {
    mine <- related[related[["sample1"]] == s | related[["sample2"]] == s, , drop = FALSE]
    if (nrow(mine) == 0) return("")
    paste(sprintf("%s (%s)", ifelse(mine[["sample1"]] == s, mine[["sample2"]], mine[["sample1"]]), mine[["relation"]]), collapse = "; ")
}, character(1), USE.NAMES = FALSE)
write.table(qc, paste0(prefix, "_qc.tsv"), sep = "\\t", quote = FALSE, row.names = FALSE, na = "")

# MultiQC: related pairs and replicate pairs
shown <- pairs[pairs[["relation"]] %in% c("identical", "first-degree") | pairs[["expected_same_donor"]], , drop = FALSE]
if (nrow(shown) > 0) {
    writeLines(c(
        "# id: 'snp_relatedness'",
        "# section_name: 'SNP relatedness'",
        paste0("# description: 'Pairs of arrays called identical or first-degree relatives from ", relatedness[["snps"]],
               " autosomal SNPs", if (left_out > 0) paste0(" (", left_out, " more left out: heterozygous in almost everyone)"), ", and the pairs expected to be the same donor (replicate_group). LOD: log10 likelihood ratio against unrelated; a pair is related above ",
               round(relatedness[["threshold"]], 1), ". A true first-degree pair is expected to reach ", round(relatedness[["expected_first_degree"]], 1),
               ", so most relatives are missed when that is below the threshold.'"),
        "# plot_type: 'table'"
    ), paste0(prefix, "_relatedness_mqc.tsv"))
    write.table(data.frame(Pair = paste(shown[["sample1"]], shown[["sample2"]], sep = " / "), Relation = shown[["relation"]],
                           `Same donor expected` = ifelse(shown[["expected_same_donor"]], "yes", "no"), `IBS mean` = shown[["ibs_mean"]],
                           `LOD identical` = shown[["lod_identical"]], `LOD first-degree` = shown[["lod_first_degree"]], check.names = FALSE),
                paste0(prefix, "_relatedness_mqc.tsv"), sep = "\\t", quote = FALSE, row.names = FALSE, append = TRUE)
}

# Software versions
writeLines(c('"${task.process}":',
    paste0("    ewastools: ", packageVersion("ewastools", lib.loc = library_dir)),
    paste0("    illuminaio: ", packageVersion("illuminaio"))), "versions.yml")
