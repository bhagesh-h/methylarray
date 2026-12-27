#!/usr/bin/env Rscript
#
# Epigenetic clocks, DNA methylation scores (with the CpG signatures of
# --cpg_signatures) and blood cell fractions, related to
# each other, to the technical batches and to the phenotypes, on the arrays that
# passed sample QC. Only aggregates are written (correlations, test results,
# group medians), never values of single arrays.
#   - acceleration: a clock's residual on reported age (the EAA of the clock
#     table where it exists); with cells held: also adjusted for the six blood
#     lineages but granulocytes (the IEAA of the clock table where it exists)
#   - agreement: Spearman correlation of every pair of accelerations and scores
#   - cells: Spearman correlation of each cell lineage with each acceleration
#     and score; each lineage against age, sex and every phenotype, with age and
#     sex held (estimate in SD of the fraction). The neutrophil-to-lymphocyte
#     ratio (mdNLR, on the log scale) is tested with the lineages
#   - batch: each acceleration against DNA plate, BeadChip and Sentrix row
#     (adjusted R-squared and F-test)
#   - phenotypes: each acceleration and score against every phenotype, plain and
#     with cells held: difference in SD of acceleration between the two groups of
#     a binary phenotype (t-test), Spearman correlation for a continuous one
#   - contamination: Spearman correlation of the ewastools SNP outlier score with
#     each acceleration and score, and the phenotype associations again without
#     the arrays above the median plus three MADs of the score (borderline
#     contamination below the FAIL threshold), as the 'low contamination' version
#   - ancestry: Spearman correlation of each acceleration and score with each
#     genetic ancestry PC, and the phenotype associations again with the
#     measures residualised on the ancestry PCs ('ancestry held'). Clocks are
#     less accurate in admixed individuals (Cruz-Gonzalez et al. 2026), so a
#     difference in acceleration between ancestries can be calibration error
#   - genotype-robust clocks (with --meqtl): each acceleration against the one
#     from the same clock without the CpGs with a common SNP or cis-meQTL
#     (Spearman), and the phenotype associations with the robust accelerations
#     ('genotype-robust')
#   - covariates (--covariates): the phenotype associations again with chosen
#     covariates held ('covariates held'), from one model per test: a binary
#     phenotype and the covariates in a linear model of the measure (difference
#     in SD), a continuous one as a partial Spearman correlation. Age is always
#     held for accelerations; a covariate that is the tested phenotype or
#     measure is left out of that test. The heatmap shows this version
#   - sex: the same associations (with covariates held when there are any) and the
#     cell lineages against the phenotypes in all arrays, in men and in women, and
#     the difference between men and women. The measure is scaled in all arrays,
#     so the estimates of the sexes have the same unit. The difference is tested
#     from the two separate models, so the covariates can act differently in each
#     sex: Welch's t for estimates in SD, Fisher's z for rank correlations with
#     the variance of Bonett and Wright (2000). A second table gives the quantiles
#     of every measure by sex and group of the phenotype (thirds of a continuous
#     one), for groups of at least 10 arrays
#   - quartile groups: bottom quarter (decelerated), middle half (normal) and top
#     quarter (accelerated) of each acceleration, with the median (or percentage)
#     of every characteristic per group and a trend test across the ordered
#     groups, with the covariates held (partial correlation or linear model of
#     the group number; Kendall's tau without covariates)
# Without reported ages the clocks that estimate age, telomere length or cell
# divisions are left out: their raw values follow age, so every phenotype that
# goes with age would go with them. DunedinPACE and the scores are kept.
# P-values are adjusted with Benjamini-Hochberg within each table and version.
# Phenotypes: numeric columns with more than two values are continuous, columns
# with two values are binary (the reference is "no", "0", "false" or the first
# value in sort order); columns with more levels, or fewer than --min_n values,
# are left out. So are the columns of --not_traits (follow-up times).
#

prefix <- "${prefix}"
samples_file <- "${samples}"
sample_qc_file <- "${sample_qc}"
clocks_file <- "${clocks}"
cells_file <- "${cell_fractions}"
scores_file <- "${dnam_scores}"
phenotypes_file <- "${phenotypes}"
ancestry_file <- "${ancestry_pcs}"
robust_file <- "${clocks_robust}"
signatures_file <- "${signatures}"

defaults <- list(min_n = "20", covariates = "", not_traits = "")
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
min_n <- as.integer(opts[["min_n"]])
covariate_names <- strsplit(opts[["covariates"]], ",", fixed = TRUE)[[1]]

suppressPackageStartupMessages(library(jsonlite))
writeLines(c('"${task.process}":', paste0("    R: ", getRversion()), paste0("    jsonlite: ", packageVersion("jsonlite"))), "versions.yml")

read_table <- function(file) {
    if (!nzchar(file) || !file.exists(file) || file.info(file)[["size"]] == 0) return(NULL)
    sep <- if (grepl("[.]csv\$", file)) "," else "\\t"
    read.delim(file, sep = sep, check.names = FALSE, na.strings = c("", "NA"), stringsAsFactors = FALSE)
}

# Arrays that passed sample QC, with the samplesheet fields
sample_qc <- read_table(sample_qc_file)
retained <- sample_qc[["sample"]][sample_qc[["status"]] %in% c("PASS", "FLAG")]
data <- read_table(samples_file)
data <- data[data[["sample"]] %in% retained, , drop = FALSE]
data <- data[order(data[["sample"]]), , drop = FALSE]
merge_in <- function(table, columns = NULL) {
    if (is.null(table)) return(invisible(NULL))
    table <- table[match(data[["sample"]], table[["sample"]]), , drop = FALSE]
    keep <- setdiff(if (is.null(columns)) names(table) else intersect(columns, names(table)), names(data))
    for (column in keep) data[[column]] <<- table[[column]]
}
clocks <- read_table(clocks_file)
cells <- read_table(cells_file)
scores <- read_table(scores_file)
signatures <- read_table(signatures_file)
phenotypes <- read_table(phenotypes_file)
merge_in(clocks)
merge_in(cells, c(grep("^lineage_", names(cells), value = TRUE), "mdnlr"))
merge_in(scores)
merge_in(signatures)
phenotype_columns <- if (is.null(phenotypes)) character() else setdiff(names(phenotypes), c("sample", names(data)))
merge_in(phenotypes)

age <- suppressWarnings(as.numeric(data[["reported_age"]]))
men <- if ("reported_sex" %in% names(data)) ifelse(data[["reported_sex"]] %in% "M", 1, ifelse(data[["reported_sex"]] %in% "F", 0, NA)) else rep(NA_real_, nrow(data))
lineages <- grep("^lineage_", names(data), value = TRUE)
held_cells <- setdiff(lineages, "lineage_Gran")
# The cell values that are tested: the lineages and the log ratio
cell_values <- setNames(lapply(lineages, function(l) as.numeric(data[[l]])), sub("^lineage_", "", lineages))
if ("mdnlr" %in% names(data)) {
    ratio <- log(as.numeric(data[["mdnlr"]]))
    cell_values[["mdNLR"]] <- ifelse(is.finite(ratio), ratio, NA)
}

# Ageing measures: clocks (as acceleration when ages are known) and scores
clock_columns <- if (is.null(clocks)) character() else setdiff(names(clocks), c("sample", "age", grep("^i?eaa_", names(clocks), value = TRUE)))
score_columns <- c(grep("^dnam_", names(data), value = TRUE), intersect(grep("^sig_", names(signatures), value = TRUE), names(data)))
residual <- function(y, design) {
    d <- data.frame(y = y, design)
    ok <- complete.cases(d)
    out <- rep(NA_real_, length(y))
    if (sum(ok) - ncol(d) < 5) return(out)
    out[ok] <- residuals(lm(y ~ ., data = d[ok, , drop = FALSE]))
    out
}
measures <- list()
measures_cells <- list()
# Without reported ages there is no acceleration, and a DNAm age, telomere length
# or division count mostly shows how old a person is: only the pace clock is kept
if (sum(is.finite(age)) < min_n) clock_columns <- intersect(clock_columns, "DunedinPACE")
for (clock in clock_columns) {
    y <- suppressWarnings(as.numeric(data[[clock]]))
    if (sum(is.finite(y)) < min_n) next
    has_age <- sum(is.finite(age)) >= min_n
    name <- if (has_age) paste(clock, "acceleration") else clock
    measures[[name]] <- if (paste0("eaa_", clock) %in% names(data)) as.numeric(data[[paste0("eaa_", clock)]])
                        else if (has_age) residual(y, data.frame(age = age)) else y
    if (length(held_cells) > 0) {
        measures_cells[[name]] <- if (paste0("ieaa_", clock) %in% names(data)) as.numeric(data[[paste0("ieaa_", clock)]])
                                  else residual(y, cbind(data.frame(age = if (has_age) age else 0), data[, held_cells, drop = FALSE]))
    }
}
for (score in score_columns) {
    y <- as.numeric(data[[score]])
    if (sum(is.finite(y)) < min_n) next
    measures[[score]] <- y
    if (length(held_cells) > 0) measures_cells[[score]] <- residual(y, data[, held_cells, drop = FALSE])
}

# Phenotypes: continuous or binary (coded 0 and 1)
reference_level <- function(levels) {
    known <- levels[tolower(levels) %in% c("no", "0", "false", "f", "n", "never", "control", "none")]
    if (length(known) > 0) known[1] else sort(levels)[1]
}
traits <- list()
if (sum(is.finite(age)) >= min_n) traits[["Age"]] <- list(values = age, type = "continuous", column = "reported_age")
if (sum(!is.na(men)) >= min_n && length(unique(na.omit(men))) == 2) traits[["Men"]] <- list(values = men, type = "binary", column = "reported_sex")
for (column in setdiff(phenotype_columns, strsplit(opts[["not_traits"]], ",", fixed = TRUE)[[1]])) {
    x <- data[[column]]
    values <- unique(na.omit(x))
    if (sum(!is.na(x)) < min_n || length(values) < 2) next
    numeric <- suppressWarnings(as.numeric(as.character(x)))
    if (length(values) == 2) {
        reference <- reference_level(as.character(values))
        other <- setdiff(as.character(values), reference)
        traits[[paste0(column, " (", other, ")")]] <- list(values = ifelse(is.na(x), NA, as.numeric(as.character(x) == other)), type = "binary", column = column)
    } else if (all(is.na(numeric) == is.na(x))) {
        traits[[column]] <- list(values = numeric, type = "continuous", column = column)
    }
}
bh <- function(p) p.adjust(p, "BH")
spearman <- function(x, y) {
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < min_n) return(c(rho = NA, p = NA, n = sum(ok)))
    test <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
    c(rho = unname(test[["estimate"]]), p = test[["p.value"]], n = sum(ok))
}
write_tsv <- function(table, file) write.table(table, file, sep = "\\t", quote = FALSE, row.names = FALSE, na = "")
round_table <- function(table) {
    for (column in names(table)) if (is.numeric(table[[column]])) table[[column]] <- signif(table[[column]], 4)
    table
}
empty <- function(columns) as.data.frame(setNames(replicate(length(columns), character(), simplify = FALSE), columns))

# Aggregate of the missing phenotypes: arrays per combination of missing phenotypes (empty: none missing)
missing_table <- empty(c("missing", "arrays"))
if (length(phenotype_columns) > 0 && nrow(data) > 0) {
    patterns <- apply(is.na(data[, phenotype_columns, drop = FALSE]), 1, function(row) paste(phenotype_columns[row], collapse = ";"))
    counts <- table(patterns)
    missing_table <- data.frame(missing = names(counts), arrays = as.integer(counts))
    missing_table <- missing_table[order(-missing_table[["arrays"]], missing_table[["missing"]]), ]
}
write_tsv(missing_table, paste0(prefix, "_missing.tsv"))

# Agreement between the ageing measures
agreement <- empty(c("measure1", "measure2", "rho", "p", "n"))
if (length(measures) > 1) {
    pairs <- t(combn(names(measures), 2))
    agreement <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) {
        r <- spearman(measures[[pairs[i, 1]]], measures[[pairs[i, 2]]])
        data.frame(measure1 = pairs[i, 1], measure2 = pairs[i, 2], rho = r[["rho"]], p = r[["p"]], n = r[["n"]])
    }))
}
write_tsv(round_table(agreement), paste0(prefix, "_agreement.tsv"))

# Cell lineages against the ageing measures
cells_measures <- empty(c("cell", "measure", "rho", "p", "n", "q"))
if (length(cell_values) > 0 && length(measures) > 0) {
    cells_measures <- do.call(rbind, lapply(names(cell_values), function(cell) do.call(rbind, lapply(names(measures), function(m) {
        r <- spearman(cell_values[[cell]], measures[[m]])
        data.frame(cell = cell, measure = m, rho = r[["rho"]], p = r[["p"]], n = r[["n"]])
    }))))
    cells_measures[["q"]] <- bh(cells_measures[["p"]])
}
write_tsv(round_table(cells_measures), paste0(prefix, "_cells_measures.tsv"))

# Cell lineages against age, sex and the phenotypes, with age and sex held
cells_traits <- empty(c("cell", "trait", "type", "estimate", "p", "n", "q"))
scale_all <- function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)
cell_model <- function(cell, t, subset = rep(TRUE, nrow(data))) {
    x <- traits[[t]][["values"]]
    if (traits[[t]][["type"]] == "continuous") x <- scale_all(x)
    covariates <- data.frame(age = age, men = men)
    if (t == "Age") covariates[["age"]] <- NULL
    if (t == "Men") covariates[["men"]] <- NULL
    covariates <- covariates[, vapply(covariates, function(v) sum(!is.na(v[subset])) >= min_n && length(unique(na.omit(v[subset]))) > 1, logical(1)), drop = FALSE]
    d <- data.frame(y = scale_all(cell_values[[cell]]), x = x, covariates)
    d <- d[subset & complete.cases(d), , drop = FALSE]
    if (nrow(d) < min_n || length(unique(d[["x"]])) < 2) return(NULL)
    fit <- lm(y ~ ., data = d)
    table <- summary(fit)[["coefficients"]]
    if (!"x" %in% rownames(table)) return(NULL)
    c(estimate = table["x", 1], p = table["x", 4], n = nrow(d), se = table["x", 2], df = fit[["df.residual"]])
}
if (length(cell_values) > 0 && length(traits) > 0) {
    rows <- do.call(rbind, lapply(names(cell_values), function(cell) do.call(rbind, lapply(names(traits), function(t) {
        r <- cell_model(cell, t)
        if (is.null(r)) return(NULL)
        data.frame(cell = cell, trait = t, type = traits[[t]][["type"]], estimate = r[["estimate"]], p = r[["p"]], n = r[["n"]])
    }))))
    if (!is.null(rows)) cells_traits <- cbind(rows, q = bh(rows[["p"]]))
}
write_tsv(round_table(cells_traits), paste0(prefix, "_cells_phenotypes.tsv"))

# Accelerations against the technical batches
f_test <- function(y, g) {
    ok <- is.finite(y) & !is.na(g)
    g <- factor(g[ok])
    if (sum(ok) < min_n || nlevels(g) < 2 || nlevels(g) >= sum(ok) - 1) return(NULL)
    fit <- summary(lm(y[ok] ~ g))
    f <- fit[["fstatistic"]]
    c(adj_r2 = fit[["adj.r.squared"]], p = unname(pf(f[1], f[2], f[3], lower.tail = FALSE)), levels = nlevels(g), n = sum(ok))
}
batches <- list()
if ("plate" %in% names(data)) batches[["DNA plate"]] <- data[["plate"]]
if ("sentrix_id" %in% names(data)) batches[["BeadChip"]] <- data[["sentrix_id"]]
if ("sentrix_position" %in% names(data)) batches[["Sentrix row"]] <- substr(data[["sentrix_position"]], 1, 3)
batch <- empty(c("measure", "batch", "adj_r2", "p", "levels", "n"))
if (length(batches) > 0 && length(measures) > 0) {
    batch <- do.call(rbind, lapply(names(measures), function(m) do.call(rbind, lapply(names(batches), function(b) {
        r <- f_test(measures[[m]], batches[[b]])
        if (is.null(r)) return(NULL)
        data.frame(measure = m, batch = b, adj_r2 = r[["adj_r2"]], p = r[["p"]], levels = r[["levels"]], n = r[["n"]])
    }))))
    if (is.null(batch)) batch <- empty(c("measure", "batch", "adj_r2", "p", "levels", "n"))
}
write_tsv(round_table(batch), paste0(prefix, "_batch.tsv"))
if (nrow(batch) > 0) {
    # MultiQC: one row per measure, the F-test P of each batch variable
    wide <- reshape(batch[, c("measure", "batch", "p")], idvar = "measure", timevar = "batch", direction = "wide")
    names(wide) <- sub("^p[.]", "P ", names(wide))
    names(wide)[1] <- "Measure"
    writeLines(c(
        "# id: 'biomarker_batch'",
        "# section_name: 'Clocks and scores: technical batches'",
        "# description: 'F-test P of each acceleration and score against the DNA plate, BeadChip and Sentrix row. A small P means the batch explains part of the measure; then include it in the models.'",
        "# plot_type: 'table'"
    ), paste0(prefix, "_batch_mqc.tsv"))
    write.table(round_table(wide), paste0(prefix, "_batch_mqc.tsv"), sep = "\\t", quote = FALSE, row.names = FALSE, append = TRUE, na = "")
}

# Contamination: DNA from another person pulls beta values towards the middle
# and can bias clocks. The SNP outlier score against every measure, and the
# arrays above a robust cutoff among the analysed arrays
snp_outlier <- if ("snp_outlier" %in% names(sample_qc)) {
    suppressWarnings(as.numeric(sample_qc[["snp_outlier"]][match(data[["sample"]], sample_qc[["sample"]])]))
} else rep(NA_real_, nrow(data))
contamination <- empty(c("measure", "rho", "p", "n", "q", "cutoff", "arrays_above_cutoff"))
above_cutoff <- rep(FALSE, nrow(data))
if (sum(is.finite(snp_outlier)) >= min_n && length(measures) > 0) {
    spread <- mad(snp_outlier, na.rm = TRUE)
    cutoff <- median(snp_outlier, na.rm = TRUE) + 3 * spread
    above_cutoff <- spread > 0 & is.finite(snp_outlier) & snp_outlier > cutoff
    contamination <- do.call(rbind, lapply(names(measures), function(m) {
        r <- spearman(snp_outlier, measures[[m]])
        data.frame(measure = m, rho = r[["rho"]], p = r[["p"]], n = r[["n"]])
    }))
    contamination[["q"]] <- bh(contamination[["p"]])
    contamination[["cutoff"]] <- cutoff
    contamination[["arrays_above_cutoff"]] <- sum(above_cutoff)
}
write_tsv(round_table(contamination), paste0(prefix, "_contamination.tsv"))

# Ancestry: the genetic ancestry PCs against every measure
ancestry <- read_table(ancestry_file)
ancestry_pcs <- if (is.null(ancestry)) character() else grep("^ancestry_pc[0-9]+\$", names(ancestry), value = TRUE)
ancestry_table <- empty(c("measure", "pc", "rho", "p", "n", "q"))
measures_ancestry <- list()
if (length(ancestry_pcs) > 0 && length(measures) > 0) {
    pcs <- as.data.frame(ancestry[match(data[["sample"]], ancestry[["sample"]]), ancestry_pcs, drop = FALSE])
    ancestry_table <- do.call(rbind, lapply(names(measures), function(m) do.call(rbind, lapply(ancestry_pcs, function(pc) {
        r <- spearman(measures[[m]], pcs[[pc]])
        data.frame(measure = m, pc = pc, rho = r[["rho"]], p = r[["p"]], n = r[["n"]])
    }))))
    ancestry_table[["q"]] <- bh(ancestry_table[["p"]])
    measures_ancestry <- lapply(measures, function(a) residual(a, pcs))
}
write_tsv(round_table(ancestry_table), paste0(prefix, "_ancestry.tsv"))

# Genotype-robust clocks: the same measure from the clocks without the CpGs
# with a common SNP or a cis-meQTL
robust_clocks <- read_table(robust_file)
measures_robust <- list()
robust_table <- empty(c("measure", "rho", "n"))
if (!is.null(robust_clocks)) {
    robust_clocks <- robust_clocks[match(data[["sample"]], robust_clocks[["sample"]]), , drop = FALSE]
    has_age <- sum(is.finite(age)) >= min_n
    for (clock in intersect(clock_columns, names(robust_clocks))) {
        name <- if (has_age) paste(clock, "acceleration") else clock
        if (!name %in% names(measures)) next
        y <- suppressWarnings(as.numeric(robust_clocks[[clock]]))
        measures_robust[[name]] <- if (paste0("eaa_", clock) %in% names(robust_clocks)) as.numeric(robust_clocks[[paste0("eaa_", clock)]])
                                   else if (has_age) residual(y, data.frame(age = age)) else y
    }
    if (length(measures_robust) > 0) {
        robust_table <- do.call(rbind, lapply(names(measures_robust), function(m) {
            r <- spearman(measures[[m]], measures_robust[[m]])
            data.frame(measure = m, rho = r[["rho"]], n = r[["n"]])
        }))
    }
}
write_tsv(round_table(robust_table), paste0(prefix, "_robust.tsv"))

# Ageing measures against the phenotypes, plain, with cells held, with the
# ancestry PCs held and without the arrays above the contamination cutoff
association <- function(a, trait) {
    a <- a / sd(a, na.rm = TRUE)
    x <- trait[["values"]]
    if (trait[["type"]] == "binary") {
        ok <- is.finite(a) & !is.na(x)
        if (sum(ok) < min_n || min(table(x[ok])) < 3) return(NULL)
        test <- t.test(a[ok & x == 1], a[ok & x == 0], var.equal = TRUE)
        return(c(estimate = unname(diff(rev(test[["estimate"]]))), p = test[["p.value"]], n = sum(ok)))
    }
    r <- spearman(a, x)
    if (is.na(r[["p"]])) return(NULL)
    c(estimate = r[["rho"]], p = r[["p"]], n = r[["n"]])
}
# The same with the chosen covariates in the model. Residualising only the measure
# would shrink the estimate when the phenotype goes with a covariate
held <- list()
hold <- function(column, values) {
    if (is.null(values)) stop("--clock_covariates: '", column, "' has no data in this run")
    number <- suppressWarnings(as.numeric(as.character(values)))
    held[[column]] <<- if (all(is.na(number) == is.na(values))) number else factor(as.character(values))
}
for (covariate in covariate_names) {
    if (covariate == "@sex") {
        # the default: without reported sex the tests are run without it
        if (any(!is.na(data[["reported_sex"]]))) hold("reported_sex", data[["reported_sex"]])
    } else if (covariate == "@cells") {
        if (length(held_cells) == 0) stop("--clock_covariates: '@cells' needs the blood cell fractions")
        for (column in held_cells) hold(column, data[[column]])
    } else if (covariate == "@smoking") {
        hold("dnam_smoking", data[["dnam_smoking"]])
    } else if (covariate == "@ancestry") {
        if (length(ancestry_pcs) == 0) stop("--clock_covariates: '@ancestry' needs the ancestry components")
        for (column in ancestry_pcs) hold(column, ancestry[[column]][match(data[["sample"]], ancestry[["sample"]])])
    } else {
        hold(covariate, data[[covariate]])
    }
}
covariates_for <- function(trait, measure) {
    covariates <- held
    if (grepl("acceleration\$", measure)) covariates[["reported_age"]] <- age
    covariates[setdiff(names(covariates), c(trait[["column"]], measure))]
}
# One model per test, in the arrays of 'subset'. y: the measure in SD units
association_model <- function(y, trait, covariates, subset = rep(TRUE, length(y))) {
    d <- data.frame(y = y, x = trait[["values"]])
    d[paste0("covariate_", seq_along(covariates), recycle0 = TRUE)] <- covariates
    d <- droplevels(d[subset & complete.cases(d), , drop = FALSE])
    if (nrow(d) < min_n || length(unique(d[["x"]])) < 2) return(NULL)
    if (trait[["type"]] == "binary" && min(table(d[["x"]])) < 3) return(NULL)
    if (trait[["type"]] == "continuous") for (column in names(d)) if (is.numeric(d[[column]])) d[[column]] <- rank(d[[column]])
    # covariates with a single value among these arrays carry no information
    d <- d[, vapply(d, function(v) length(unique(v)) > 1, logical(1)), drop = FALSE]
    if (!"y" %in% names(d)) return(NULL)
    fit <- lm(y ~ ., data = d)
    table <- summary(fit)[["coefficients"]]
    df <- fit[["df.residual"]]
    if (df < 10 || !"x" %in% rownames(table)) return(NULL)
    t <- table["x", "t value"]
    estimate <- if (trait[["type"]] == "binary") table["x", "Estimate"] else t / sqrt(t^2 + df)
    # a rank correlation: standard error of its Fisher z
    se <- if (trait[["type"]] == "binary") table["x", "Std. Error"] else sqrt((1 + estimate^2 / 2) / (df - 1))
    c(estimate = estimate, p = table["x", "Pr(>|t|)"], n = nrow(d), se = se, df = df)
}
association_held <- function(a, trait, measure) association_model(a / sd(a, na.rm = TRUE), trait, covariates_for(trait, measure))
# The values of every array for the outcome and mediation models (used by those
# steps and not published): measures, cell values, covariates, age and sex
values_table <- data.frame(sample = data[["sample"]], age = age, men = men, check.names = FALSE)
values_table[paste0("measure:", names(measures), recycle0 = TRUE)] <- measures
values_table[paste0("cell:", names(cell_values), recycle0 = TRUE)] <- cell_values
values_table[paste0("covariate:", names(held), recycle0 = TRUE)] <- lapply(held, function(v) if (is.factor(v)) as.character(v) else v)
write_tsv(values_table, paste0(prefix, ".values.tsv"))
versions <- list(plain = measures, `cells held` = measures_cells)
if (length(held) > 0) versions[["covariates held"]] <- measures
if (length(measures_ancestry) > 0) versions[["ancestry held"]] <- measures_ancestry
if (length(measures_robust) > 0) versions[["genotype-robust"]] <- measures_robust
if (any(above_cutoff)) versions[["low contamination"]] <- lapply(measures, function(a) replace(a, above_cutoff, NA))
measure_traits <- empty(c("measure", "trait", "type", "version", "estimate", "p", "n", "q"))
rows <- list()
for (version in names(versions)) for (m in names(versions[[version]])) for (t in names(traits)) {
    if (t == "Age" && grepl("acceleration\$", m)) next
    r <- if (version == "covariates held") association_held(measures[[m]], traits[[t]], m) else association(versions[[version]][[m]], traits[[t]])
    if (is.null(r)) next
    rows[[length(rows) + 1]] <- data.frame(measure = m, trait = t, type = traits[[t]][["type"]], version = version,
                                           estimate = r[["estimate"]], p = r[["p"]], n = r[["n"]])
}
if (length(rows) > 0) {
    measure_traits <- do.call(rbind, rows)
    measure_traits[["q"]] <- ave(measure_traits[["p"]], measure_traits[["version"]], measure_traits[["trait"]], FUN = bh)
}
write_tsv(round_table(measure_traits), paste0(prefix, "_phenotypes.tsv"))

# The associations in men and in women, and the difference between them
sex_columns <- c("set", "measure", "trait", "type", "stratum", "estimate", "p", "n", "q")
sex_table <- empty(sex_columns)
sex_strata <- list(all = rep(TRUE, nrow(data)), men = men %in% 1, women = men %in% 0)
# r: the models of the strata; NULL where a stratum has too few arrays
sex_rows <- function(set, measure, trait, type, r, correlation) {
    if (is.null(r[["men"]]) || is.null(r[["women"]])) return(NULL)
    m <- r[["men"]]
    w <- r[["women"]]
    if (correlation) {
        p <- 2 * pnorm(-abs((atanh(m[["estimate"]]) - atanh(w[["estimate"]])) / sqrt(m[["se"]]^2 + w[["se"]]^2)))
    } else {
        v <- c(m[["se"]]^2, w[["se"]]^2)
        p <- 2 * pt(-abs((m[["estimate"]] - w[["estimate"]]) / sqrt(sum(v))), sum(v)^2 / sum(v^2 / c(m[["df"]], w[["df"]])))
    }
    r[["difference"]] <- c(estimate = m[["estimate"]] - w[["estimate"]], p = p, n = m[["n"]] + w[["n"]])
    do.call(rbind, lapply(names(r)[!vapply(r, is.null, logical(1))], function(stratum) {
        data.frame(set = set, measure = measure, trait = trait, type = type, stratum = stratum,
                   estimate = r[[stratum]][["estimate"]], p = r[[stratum]][["p"]], n = r[[stratum]][["n"]])
    }))
}
if (sum(sex_strata[["men"]]) >= min_n && sum(sex_strata[["women"]]) >= min_n) {
    rows <- list()
    for (t in setdiff(names(traits), "Men")) {
        trait <- traits[[t]]
        for (m in names(measures)) {
            if (t == "Age" && grepl("acceleration\$", m)) next
            y <- measures[[m]] / sd(measures[[m]], na.rm = TRUE)
            covariates <- if (length(held) > 0) covariates_for(trait, m) else list()
            r <- lapply(sex_strata, function(subset) association_model(y, trait, covariates, subset))
            rows[[length(rows) + 1]] <- sex_rows("measure", m, t, trait[["type"]], r, trait[["type"]] == "continuous")
        }
        for (cell in names(cell_values)) {
            r <- lapply(sex_strata, function(subset) cell_model(cell, t, subset))
            rows[[length(rows) + 1]] <- sex_rows("cell", cell, t, trait[["type"]], r, FALSE)
        }
    }
    rows <- do.call(rbind, rows)
    if (!is.null(rows)) {
        sex_table <- rows
        # as in the tables of all arrays: the measures within each trait, the cells over all traits
        family <- paste(sex_table[["set"]], sex_table[["stratum"]], ifelse(sex_table[["set"]] == "measure", sex_table[["trait"]], ""))
        sex_table[["q"]] <- ave(sex_table[["p"]], family, FUN = bh)
    }
}
write_tsv(round_table(sex_table), paste0(prefix, "_sex.tsv"))

# Quantiles by sex and group of the phenotype, for the pairs of the table above
quantile_columns <- c(p10 = 0.1, p25 = 0.25, median = 0.5, p75 = 0.75, p90 = 0.9)
sex_groups <- empty(c("set", "measure", "trait", "type", "sex", "group", "n", names(quantile_columns)))
if (nrow(sex_table) > 0) {
    pairs <- unique(sex_table[, c("set", "measure", "trait", "type")])
    rows <- lapply(seq_len(nrow(pairs)), function(i) {
        pair <- pairs[i, ]
        y <- scale_all(if (pair[["set"]] == "cell") cell_values[[pair[["measure"]]]] else measures[[pair[["measure"]]]])
        x <- traits[[pair[["trait"]]]][["values"]]
        if (pair[["type"]] == "binary") {
            group <- c("no", "yes")[x + 1]
        } else {
            cuts <- quantile(x, c(1, 2) / 3, na.rm = TRUE)
            group <- ifelse(x <= cuts[1], "low", ifelse(x <= cuts[2], "middle", "high"))
        }
        do.call(rbind, lapply(c("men", "women"), function(sex) do.call(rbind, lapply(intersect(c("no", "yes", "low", "middle", "high"), group), function(g) {
            v <- y[sex_strata[[sex]] & group %in% g & is.finite(y)]
            if (length(v) < 10) return(NULL)
            data.frame(pair, sex = sex, group = g, n = length(v), as.list(setNames(quantile(v, quantile_columns, names = FALSE), names(quantile_columns))))
        }))))
    })
    rows <- do.call(rbind, rows)
    if (!is.null(rows)) sex_groups <- rows
}
write_tsv(round_table(sex_groups), paste0(prefix, "_sex_groups.tsv"))

# Quartile groups of acceleration
group_names <- c("decelerated", "normal", "accelerated")
quartiles <- empty(c("measure", "trait", "type", "group", "value", "mean_z", "p_trend", "q"))
rows <- list()
for (m in grep("acceleration\$", names(measures), value = TRUE)) {
    a <- measures[[m]]
    if (sum(is.finite(a)) < 4 * min_n / 2) next
    cut_low <- quantile(a, 0.25, na.rm = TRUE)
    cut_high <- quantile(a, 0.75, na.rm = TRUE)
    group <- ifelse(is.na(a), NA, ifelse(a <= cut_low, 1L, ifelse(a >= cut_high, 3L, 2L)))
    for (t in names(traits)) {
        x <- traits[[t]][["values"]]
        ok <- !is.na(group) & is.finite(x)
        if (sum(ok) < min_n || length(unique(x[ok])) < 2) next
        # trend over the groups: with the covariates held, or Kendall's tau without covariates
        p_trend <- if (length(held) > 0) {
            r <- association_held(as.numeric(group), traits[[t]], m)
            if (is.null(r)) NA_real_ else r[["p"]]
        } else {
            suppressWarnings(cor.test(group[ok], x[ok], method = "kendall", exact = FALSE))[["p.value"]]
        }
        z <- (x - mean(x[ok])) / sd(x[ok])
        for (k in 1:3) {
            in_group <- ok & group == k
            value <- if (traits[[t]][["type"]] == "binary") 100 * mean(x[in_group]) else median(x[in_group])
            rows[[length(rows) + 1]] <- data.frame(measure = m, trait = t, type = traits[[t]][["type"]], group = group_names[k],
                                                   value = value, mean_z = mean(z[in_group]), p_trend = p_trend)
        }
    }
}
if (length(rows) > 0) {
    quartiles <- do.call(rbind, rows)
    first <- !duplicated(paste(quartiles[["measure"]], quartiles[["trait"]]))
    q <- ave(ifelse(first, quartiles[["p_trend"]], NA), quartiles[["measure"]], FUN = function(p) p.adjust(p, "BH"))
    quartiles[["q"]] <- ave(q, quartiles[["measure"]], quartiles[["trait"]], FUN = function(v) v[!is.na(v)][1])
}
write_tsv(round_table(quartiles), paste0(prefix, "_quartiles.tsv"))

# MultiQC heatmaps
heatmap_json <- function(id, section, description, title, rows, columns, values, file, min = -1, max = 1) {
    write_json(list(id = id, section_name = section, description = description, plot_type = "heatmap",
                    pconfig = list(id = paste0(id, "_plot"), title = title, min = min, max = max, square = FALSE, decimalPlaces = 2),
                    xcats = I(columns), ycats = I(rows), data = values),
               file, auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
}
if (nrow(agreement) > 0) {
    names_m <- names(measures)
    lookup <- function(a, b) {
        if (a == b) return(1)
        i <- which((agreement[["measure1"]] == a & agreement[["measure2"]] == b) | (agreement[["measure1"]] == b & agreement[["measure2"]] == a))
        if (length(i) == 0) NA else round(agreement[["rho"]][i[1]], 2)
    }
    values <- lapply(names_m, function(a) lapply(names_m, function(b) lookup(a, b)))
    heatmap_json("biomarker_agreement", "Agreement of the ageing measures",
                 "Spearman correlation between the accelerations of the clocks (residual on age) and the DNA methylation scores, on the arrays that passed QC.",
                 "Agreement of accelerations and scores (Spearman)", names_m, names_m, values, paste0(prefix, "_agreement_mqc.json"))
}
if (nrow(cells_measures) > 0) {
    cell_names <- unique(cells_measures[["cell"]])
    values <- lapply(cell_names, function(cell) lapply(names(measures), function(m) {
        v <- cells_measures[["rho"]][cells_measures[["cell"]] == cell & cells_measures[["measure"]] == m]
        if (length(v) == 0 || is.na(v)) NA else round(v, 2)
    }))
    heatmap_json("biomarker_cells", "Cell fractions and ageing measures",
                 "Spearman correlation between the EpiDISH cell lineage fractions and the accelerations and scores.",
                 "Cell fractions against accelerations and scores (Spearman)", cell_names, names(measures), values, paste0(prefix, "_cells_mqc.json"))
}
# The version with covariates held when there is one, else the plain one
main_version <- if ("covariates held" %in% measure_traits[["version"]]) "covariates held" else "plain"
main <- measure_traits[measure_traits[["version"]] == main_version, , drop = FALSE]
if (nrow(main) > 0) {
    trait_names <- unique(main[["trait"]])
    measure_names <- unique(main[["measure"]])
    values <- lapply(measure_names, function(m) lapply(trait_names, function(t) {
        i <- which(main[["measure"]] == m & main[["trait"]] == t)
        if (length(i) == 0) NA else round(main[["estimate"]][i[1]], 2)
    }))
    heatmap_json("biomarker_phenotypes", "Ageing measures and phenotypes",
                 paste0("Each acceleration and score against every phenotype: Spearman correlation for continuous phenotypes, difference in SD of acceleration between the groups for binary ones",
                        if (main_version == "plain") "" else paste0(", with covariates held (", paste(names(held), collapse = ", "), "; age for accelerations)"),
                        ". Tested values with q are in biomarkers_phenotypes.tsv."),
                 "Accelerations and scores against the phenotypes", measure_names, trait_names, values, paste0(prefix, "_phenotypes_mqc.json"))
}
if (nrow(contamination) > 0) {
    write_json(list(id = "biomarker_contamination", section_name = "Contamination and ageing measures",
                    description = paste0("Spearman correlation of the ewastools SNP outlier score (higher: more likely contaminated) with each acceleration and score, on the arrays that passed QC. ",
                                         contamination[["arrays_above_cutoff"]][1], " arrays lie above the robust cutoff of ", signif(contamination[["cutoff"]][1], 3),
                                         " (median plus three MADs); the phenotype associations without them are the 'low contamination' version in biomarkers_phenotypes.tsv."),
                    plot_type = "table", pconfig = list(id = "biomarker_contamination_table", title = "Contamination against accelerations and scores"),
                    data = setNames(lapply(seq_len(nrow(contamination)), function(i) list(rho = round(contamination[["rho"]][i], 3), q = signif(contamination[["q"]][i], 3),
                                                                                         n = contamination[["n"]][i])), contamination[["measure"]])),
               paste0(prefix, "_contamination_mqc.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
}
if (nrow(ancestry_table) > 0) {
    measure_names <- unique(ancestry_table[["measure"]])
    values <- lapply(measure_names, function(m) lapply(ancestry_pcs, function(pc) {
        v <- ancestry_table[["rho"]][ancestry_table[["measure"]] == m & ancestry_table[["pc"]] == pc]
        if (length(v) == 0 || is.na(v)) NA else round(v, 2)
    }))
    heatmap_json("biomarker_ancestry", "Ancestry and ageing measures",
                 "Spearman correlation of each acceleration and score with the genetic ancestry PCs. Clocks are less accurate in admixed individuals, so differences between ancestries can be calibration error rather than biology. The phenotype associations with the ancestry PCs held are the 'ancestry held' version in biomarkers_phenotypes.tsv.",
                 "Accelerations and scores against the ancestry PCs (Spearman)", measure_names, ancestry_pcs, values, paste0(prefix, "_ancestry_mqc.json"))
}
