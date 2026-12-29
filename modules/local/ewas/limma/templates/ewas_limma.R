#!/usr/bin/env Rscript
#
# One epigenome-wide association model on the filtered, CpG-level data:
#   1. Resolve the model: covariate tokens, subset, trait transform, complete
#      cases (min_n); every dropped array is recorded with its reason
#   2. Design check: trait against plate and Sentrix row, VIF of the covariates
#   3. limma on M-values: lmFit (+ duplicateCorrelation with a block, its
#      consensus correlation estimated on --block_cpgs random CpGs), then
#      eBayes(trend = TRUE, robust = TRUE); delta-beta from the same design on
#      beta values
#   4. Inflation: genomic lambda, bacon bias and inflation with corrected P/FDR
#   5. Thresholds: FDR < 0.05, P < 9e-8 (EPIC) and P < 1e-5
#   6. Cell-type-specific associations (--cell_ewas true, binary or continuous
#      trait, blood cell fractions available): the CellDMC design of EpiDISH
#      (Zheng et al. 2018), beta ~ lineages + trait:lineages + the other
#      covariates without an intercept, fitted for all CpGs at once with limma
#      lmFit (the same estimates as CellDMC's per-CpG lm) and an ordinary t-test
#      of each interaction; BH FDR within each lineage. A lineage is marked
#      unreliable when its median fraction is below --min_cell_fraction (5%)
#      or its genomic lambda is above --max_cell_lambda (1.3): with a small
#      fraction, the interaction estimate is unstable and can give thousands of
#      false hits, even for traits without a hit in the main model
#   7. Methylation of the top CpGs by trait group (quantiles only, no single array)
#   8. On request of the model:
#      sensitivity: the same arrays without the cell fractions (no_cells), or with
#        the twelve cent12CT cell types (cells12), against the main model
#      stratify_by: one fit per stratum and an inverse-variance fixed-effect
#        meta-analysis with Cochran's Q and I squared
#      dose: the hits against a continuous measure among the arrays outside the
#        reference group
# Token expansion: @cells = cc_CD4T, cc_CD8T, cc_B, cc_NK, cc_Mono (granulocytes
# as reference); @ctrlpcs = the kept control-probe PCs (ctrlpc1..k); @technical =
# plate, sentrix_row; @sex = predicted_sex; @smoking = dnam_smoking (McCartney et al. 2018);
# @ancestry = the genetic ancestry PCs (ancestry_pc1..k, --n_ancestry_pcs);
# @refactor = the reference-free cell composition components (refactor_1..k).
#

prefix <- "${prefix}"
model_file <- "${model}"
se_dir <- "${se}"
samples_file <- "${samples}"
sample_qc_file <- "${sample_qc}"
phenotypes_file <- "${phenotypes}"
cells_file <- "${cell_fractions}"
ctrl_file <- "${ctrl_pcs}"
ancestry_file <- "${ancestry_pcs}"
scores_file <- "${dnam_scores}"

defaults <- list(p_epigenome_wide = "9e-8", p_suggestive = "1e-5", fdr = "0.05", n_top = "1000", block_cpgs = "50000", cell_ewas = "true", min_cell_fraction = "0.05", max_cell_lambda = "1.3", cells = "cent12ct", outlier_iqr = "0", correction = "bacon", n_top_values = "8", min_stratum_n = "20")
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
p_ewide <- as.numeric(opts[["p_epigenome_wide"]])
p_suggestive <- as.numeric(opts[["p_suggestive"]])
fdr_level <- as.numeric(opts[["fdr"]])
n_top <- as.integer(opts[["n_top"]])

Sys.setenv(HOME = getwd())
suppressPackageStartupMessages({
    library(limma)
    library(bacon)
    library(SummarizedExperiment)
    library(HDF5Array)
    library(data.table)
    library(jsonlite)
})
set.seed(1)

# Software versions
writeLines(c('"${task.process}":',
    paste0("    limma: ", packageVersion("limma")),
    paste0("    bacon: ", packageVersion("bacon")),
    paste0("    SummarizedExperiment: ", packageVersion("SummarizedExperiment"))), "versions.yml")

model <- fromJSON(model_file, simplifyVector = TRUE)
read_table <- function(file) fread(file, na.strings = c("", "NA"))
se <- loadHDF5SummarizedExperiment(se_dir)
arrays <- colnames(se)

# One row per array with every column a model may use
covariates <- data.table(sample = arrays)
join <- function(table) {
    table <- table[match(arrays, table[["sample"]])]
    new <- setdiff(names(table), names(covariates))
    if (length(new) > 0) covariates[, (new) := table[, new, with = FALSE]]
}
join(read_table(samples_file))
sample_qc <- read_table(sample_qc_file)
sex_column <- grep("^predicted_sex_", names(sample_qc), value = TRUE)[1]
if (!is.na(sex_column)) join(data.table(sample = sample_qc[["sample"]], predicted_sex = sample_qc[[sex_column]]))
if (nzchar(cells_file)) {
    cells <- read_table(cells_file)
    if (match.arg(opts[["cells"]], c("cent12ct", "idol")) == "idol") {
        # the six IDOL fractions under the lineage names the models and the cell-type-specific test use
        idol <- c(B = "Bcell", CD4T = "CD4T", CD8T = "CD8T", NK = "NK", Mono = "Mono", Gran = "Neu")
        if (!all(paste0("idol_", idol) %in% names(cells))) stop("--ewas_cells idol needs the IDOL fractions (not with --skip_idol)")
        cells <- setnames(cells[, c("sample", paste0("idol_", idol)), with = FALSE], paste0("idol_", idol), paste0("lineage_", names(idol)))
    }
    lineages <- grep("^lineage_", names(cells), value = TRUE)
    join(setnames(cells[, c("sample", lineages), with = FALSE], lineages, sub("^lineage_", "cc_", lineages)))
    cent12 <- grep("^cent12_", names(cells), value = TRUE)
    if (length(cent12) > 0) join(cells[, c("sample", cent12), with = FALSE])
    components <- grep("^refactor_[0-9]+\$", names(cells), value = TRUE)
    if (length(components) > 0) join(cells[, c("sample", components), with = FALSE])
}
if (nzchar(ctrl_file)) {
    ctrl <- read_table(ctrl_file)
    pcs <- grep("^ctrl_PC", names(ctrl), value = TRUE)
    if (length(pcs) > 0) join(setnames(ctrl[, c("sample", pcs), with = FALSE], pcs, sub("^ctrl_PC", "ctrlpc", pcs)))
}
if (nzchar(ancestry_file)) {
    ancestry <- read_table(ancestry_file)
    join(ancestry[, c("sample", grep("^ancestry_pc[0-9]+\$", names(ancestry), value = TRUE)), with = FALSE])
}
if (nzchar(scores_file)) join(read_table(scores_file))
if (nzchar(phenotypes_file)) join(read_table(phenotypes_file))

# Covariate tokens
expand <- function(covariate) {
    switch(covariate,
        "@cells" = {
            cols <- c("cc_CD4T", "cc_CD8T", "cc_B", "cc_NK", "cc_Mono")
            if (!all(cols %in% names(covariates))) stop("Model '", model[["name"]], "' uses @cells, but no cell fractions are available (--tissue other; @refactor gives reference-free components)")
            cols
        },
        "@refactor" = {
            cols <- grep("^refactor_[0-9]+\$", names(covariates), value = TRUE)
            if (length(cols) == 0) stop("Model '", model[["name"]], "' uses @refactor, but there are no reference-free components (they need at least 10 arrays, and --refactor for blood)")
            cols
        },
        "@ctrlpcs" = {
            cols <- grep("^ctrlpc[0-9]+\$", names(covariates), value = TRUE)
            if (length(cols) == 0) stop("Model '", model[["name"]], "' uses @ctrlpcs, but no control-probe PCs are available (--skip_ewastools)")
            cols
        },
        "@ancestry" = {
            cols <- grep("^ancestry_pc[0-9]+\$", names(covariates), value = TRUE)
            if (length(cols) == 0) stop("Model '", model[["name"]], "' uses @ancestry, but no ancestry PCs are available (--skip_ancestry)")
            cols
        },
        "@technical" = c("plate", "sentrix_row"),
        "@sex" = "predicted_sex",
        "@smoking" = {
            if (!"dnam_smoking" %in% names(covariates)) stop("Model '", model[["name"]], "' uses @smoking, but no DNA methylation smoking score is available (--skip_dnam_scores, or smoking not in --dnam_scores)")
            "dnam_smoking"
        },
        covariate)
}
covariate_names <- unique(unlist(lapply(as.character(unlist(model[["covariates"]])), expand)))
trait <- model[["trait"]]
block <- if (is.null(model[["block"]])) NULL else model[["block"]]
needed <- unique(c(trait, covariate_names, block))
absent <- setdiff(c(needed, model[["stratify_by"]], model[["dose"]]), names(covariates))
if (length(absent) > 0) stop("Model '", model[["name"]], "' uses columns without data: ", paste(absent, collapse = ", "))

# Subset, then complete cases; record why arrays are dropped
dropped <- data.table(sample = character(), reason = character())
keep <- rep(TRUE, length(arrays))
if (!is.null(model[["subset"]])) {
    column <- model[["subset"]][["column"]]
    values <- as.character(covariates[[column]])
    allowed <- as.character(unlist(if (!is.null(model[["subset"]][["equals"]])) model[["subset"]][["equals"]] else model[["subset"]][["in"]]))
    outside <- keep & !(values %in% allowed)
    dropped <- rbind(dropped, data.table(sample = arrays[outside], reason = paste0("subset: ", column, " not in ", paste(allowed, collapse = ", "))))
    keep <- keep & !outside
}
# Aggregate of the missing values: arrays per combination of missing variables (empty: none missing)
missing_values <- is.na(as.matrix(covariates[, needed, with = FALSE]))[keep, , drop = FALSE]
missing_patterns <- apply(missing_values, 1, function(row) paste(needed[row], collapse = ";"))
missing_patterns <- as.data.table(table(missing = factor(missing_patterns)))[order(-N, missing)]
fwrite(setnames(missing_patterns, "N", "arrays"), paste0(prefix, "_missing.tsv"), sep = "\\t", quote = FALSE)
for (column in needed) {
    missing <- keep & is.na(covariates[[column]])
    if (any(missing)) dropped <- rbind(dropped, data.table(sample = arrays[missing], reason = paste0("missing ", column)))
    keep <- keep & !missing
}
n <- sum(keep)
data <- as.data.frame(covariates[keep])
rownames(data) <- data[["sample"]]

report <- list(model = model[["name"]], trait = trait, trait_type = model[["trait_type"]], n = n,
                n_dropped = sum(!keep), covariates = covariate_names, block = block)
characteristics <- data.table(variable = character(), level = character(), p_value = numeric())
top_values <- data.table(contrast = character(), cpg_id = character(), group = character())
empty_cells <- data.table(cpg_id = character(), chr = character(), pos = integer(), gene = character(), contrast = character(), cell = character(),
                          estimate = numeric(), se = numeric(), t = numeric(), p_value = numeric(), fdr = numeric(), lineage_status = character())
# fwrite leaves a header-only .gz without its gzip trailer: write those through a connection
write_gz <- function(table, file) {
    if (nrow(table) > 0) return(fwrite(table, file, sep = "\\t", na = ""))
    connection <- gzfile(file, "w")
    if (ncol(table) > 0) writeLines(paste(names(table), collapse = "\\t"), connection)
    close(connection)
}
write_outputs <- function(stats, top, design_check, status, cells = empty_cells) {
    report[["status"]] <<- status
    write_gz(stats, paste0(prefix, "_stats.tsv.gz"))
    write_gz(cells, paste0(prefix, "_cells.tsv.gz"))
    fwrite(top, paste0(prefix, "_top.tsv"), sep = "\\t", na = "")
    fwrite(design_check, paste0(prefix, "_design_check.tsv"), sep = "\\t", na = "")
    fwrite(characteristics, paste0(prefix, "_characteristics.tsv"), sep = "\\t", na = "")
    fwrite(top_values, paste0(prefix, "_top_values.tsv"), sep = "\\t", na = "")
    # bias and inflation of every contrast, for the region calling
    bacon_values <- lapply(report[["contrasts"]], function(x) list(bias = x[["bacon_bias"]], inflation = x[["bacon_inflation"]]))
    write_json(list(model = model, covariates = covariate_names, n = n, dropped = dropped, bacon = bacon_values),
               paste0(prefix, "_resolved.json"), auto_unbox = TRUE, pretty = TRUE, null = "null")
    write_json(report, paste0(prefix, "_summary.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
}
if (n < model[["min_n"]]) {
    message("Model '", model[["name"]], "': ", n, " complete cases, fewer than min_n = ", model[["min_n"]], "; not tested")
    write_outputs(data.table(), data.table(), data.table(), sprintf("not tested: %d complete cases, fewer than min_n %d", n, model[["min_n"]]))
    quit(save = "no", status = 0)
}

# Trait coding and transform
if (model[["trait_type"]] == "continuous") {
    y <- as.numeric(data[[trait]])
    transform <- model[["transform"]]
    y <- switch(transform,
        none = y, log = log(y), log2 = log2(y), log10 = log10(y), log1p = log1p(y),
        zscore = as.numeric(scale(y)),
        rint = qnorm((rank(y, ties.method = "average") - 0.5) / length(y)))
    if (any(!is.finite(y))) stop("Model '", model[["name"]], "': the ", transform, " transform gives non-finite values")
    data[[trait]] <- y
} else {
    levels_present <- unique(as.character(data[[trait]]))
    if (!as.character(model[["reference"]]) %in% levels_present) {
        stop("Model '", model[["name"]], "': reference level '", model[["reference"]], "' is not among the trait values (", paste(sort(levels_present), collapse = ", "), ")")
    }
    data[[trait]] <- relevel(factor(as.character(data[[trait]])), ref = as.character(model[["reference"]]))
    if (nlevels(data[[trait]]) < 2) stop("Model '", model[["name"]], "': the trait has a single level after complete cases")
    if (model[["trait_type"]] == "binary" && nlevels(data[[trait]]) != 2) stop("Model '", model[["name"]], "': a binary trait needs exactly two levels, found ", nlevels(data[[trait]]))
}
used_covariates <- character()
for (column in covariate_names) {
    values <- data[[column]]
    if (!is.numeric(values)) values <- factor(as.character(values))
    if (length(unique(values)) < 2) {
        message("Model '", model[["name"]], "': covariate ", column, " has a single value and is left out")
        next
    }
    data[[column]] <- values
    used_covariates <- c(used_covariates, column)
}
report[["covariates_used"]] <- used_covariates
formula <- as.formula(paste("~", paste(c(paste0("`", trait, "`"), paste0("`", used_covariates, "`")), collapse = " + ")))
design <- model.matrix(formula, data = data)
if (qr(design)[["rank"]] < ncol(design)) stop("Model '", model[["name"]], "': the design matrix is not of full rank (confounded covariates)")

# Design check: trait against plate and Sentrix row; VIF of the numeric design columns
design_check <- rbindlist(lapply(intersect(c("plate", "sentrix_row"), names(data)), function(batch) {
    groups <- factor(as.character(data[[batch]]))
    if (nlevels(groups) < 2) return(NULL)
    p <- if (model[["trait_type"]] == "continuous") kruskal.test(data[[trait]], groups)[["p.value"]]
         else suppressWarnings(fisher.test(table(data[[trait]], groups), simulate.p.value = TRUE, B = 10000)[["p.value"]])
    data.table(check = paste0("trait ~ ", batch), value = nlevels(groups), p_value = signif(p, 4),
               flag = if (p < 0.01) "confounded" else "")
}))
term_columns <- setdiff(colnames(design), "(Intercept)")
if (length(term_columns) > 1) {
    vif <- sapply(term_columns, function(column) {
        others <- setdiff(term_columns, column)
        r2 <- summary(lm(design[, column] ~ design[, others]))[["r.squared"]]
        1 / (1 - r2)
    })
    design_check <- rbind(design_check, data.table(check = paste0("VIF ", sub("^`|`\$", "", term_columns)), value = round(vif, 3),
                                                   p_value = NA_real_, flag = ifelse(vif > 10, "collinear", "")), fill = TRUE)
}
# Covariates that follow the trait (Uddin et al. 2022: adjusting for methylation
# axes that the trait itself drives can mask its association). Every numeric
# covariate is tested against the trait; methylation-derived axes (cell
# fractions, control-probe and ancestry PCs, DNA methylation scores and other
# PC-like columns) are flagged at P < 0.001.
derived <- function(column) grepl("^(cc_|refactor_[0-9]|ctrlpc[0-9]|ancestry_pc[0-9]|dnam_|PC[0-9]|pc[0-9])", column)
trait_checks <- rbindlist(lapply(used_covariates, function(column) {
    values <- data[[column]]
    if (!is.numeric(values)) return(NULL)
    test <- if (model[["trait_type"]] == "continuous") suppressWarnings(cor.test(values, data[[trait]], method = "spearman"))
            else kruskal.test(values, data[[trait]])
    p_cov <- test[["p.value"]]
    value <- if (model[["trait_type"]] == "continuous") unname(test[["estimate"]])
             else summary(lm(values ~ data[[trait]]))[["r.squared"]]
    data.table(check = paste0(column, " ~ trait"), value = round(value, 4), p_value = signif(p_cov, 4),
               flag = if (p_cov < 0.001 && derived(column)) "follows the trait" else "")
}))
if (nrow(trait_checks) > 0) design_check <- rbind(design_check, trait_checks, fill = TRUE)
flagged <- design_check[!is.na(flag) & nzchar(flag)]

# Baseline characteristics of the model's arrays (Table 1 of Uddin et al. 2022
# and Kirmani et al. 2025): by trait group for a binary or categorical trait,
# overall for a continuous one. Aggregates only; any count from 1 to 4 is shown
# as "<5", as are means of fewer than 5 arrays.
describe_columns <- c(if (model[["trait_type"]] == "continuous") trait, used_covariates[!grepl("^(ctrlpc|ancestry_pc|refactor_|PC|pc)[0-9]", used_covariates)])
group <- if (model[["trait_type"]] == "continuous") rep("All arrays", n) else as.character(data[[trait]])
group_levels <- if (model[["trait_type"]] == "continuous") "All arrays" else levels(data[[trait]])
count_text <- function(k, total) if (k == 0) "0" else if (k < 5) "<5" else sprintf("%d (%.1f%%)", k, 100 * k / total)
characteristics <- rbindlist(c(
    list(as.data.table(c(list(variable = "Arrays", level = ""), setNames(lapply(group_levels, function(g) {
        k <- sum(group == g)
        if (k < 5) "<5" else as.character(k)
    }), group_levels), list(p_value = NA_real_)))),
    lapply(describe_columns, function(column) {
        values <- data[[column]]
        compare <- model[["trait_type"]] != "continuous" && column != trait
        if (is.numeric(values)) {
            cells <- setNames(lapply(group_levels, function(g) {
                v <- values[group == g]
                if (length(v) < 5) "<5" else sprintf("%.3g (%.3g)", mean(v), sd(v))
            }), group_levels)
            p_cell <- if (compare) kruskal.test(values, factor(group))[["p.value"]] else NA_real_
            list(as.data.table(c(list(variable = column, level = "mean (SD)"), cells, list(p_value = signif(p_cell, 4)))))
        } else {
            values <- as.character(values)
            p_cell <- if (compare && length(unique(values)) > 1) suppressWarnings(fisher.test(table(values, group), simulate.p.value = TRUE, B = 2000)[["p.value"]]) else NA_real_
            lapply(sort(unique(values)), function(level) as.data.table(c(list(variable = column, level = level),
                setNames(lapply(group_levels, function(g) count_text(sum(values == level & group == g), sum(group == g))), group_levels),
                list(p_value = if (level == sort(unique(values))[1]) signif(p_cell, 4) else NA_real_))))
        }
    }) |> unlist(recursive = FALSE)
), fill = TRUE)
report[["design_flags"]] <- if (nrow(flagged) > 0) paste(paste0(flagged[["check"]], " (", flagged[["flag"]], ")"), collapse = "; ") else ""

# limma on M-values, with the coefficients or contrasts of the trait
mvalue <- as.matrix(assay(se, "mvalue")[, rownames(data), drop = FALSE])
beta <- as.matrix(assay(se, "beta")[, rownames(data), drop = FALSE])
# Outliers of each CpG (Tukey fences on the M-values) set to missing
outlier_iqr <- as.numeric(opts[["outlier_iqr"]])
if (outlier_iqr > 0) {
    quartiles <- matrixStats::rowQuantiles(mvalue, probs = c(0.25, 0.75), na.rm = TRUE)
    fence <- outlier_iqr * (quartiles[, 2] - quartiles[, 1])
    outliers <- which(mvalue < quartiles[, 1] - fence | mvalue > quartiles[, 2] + fence)
    report[["outlier_values"]] <- length(outliers)
    report[["outlier_cpgs"]] <- length(unique((outliers - 1) %% nrow(mvalue)))
    mvalue[outliers] <- NA
    beta[outliers] <- NA
    rm(quartiles, fence, outliers)
}
# CpGs with too few values for the model are left out: a filter without the detection
# step keeps probes that failed in most arrays, and eBayes stops on them. A CpG needs ten
# residual degrees of freedom, or half of those of the model in a small study.
values_needed <- function(design) ncol(design) + max(1, min(10, floor((nrow(design) - ncol(design)) / 2)))
sparse <- rowSums(!is.na(mvalue)) < values_needed(design)
report[["sparse_cpgs"]] <- sum(sparse)
if (all(sparse)) stop("Model '", model[["name"]], "': no CpG has values in the ", values_needed(design), " arrays that the model needs")
if (any(sparse)) {
    message(sum(sparse), " CpGs with values in fewer than ", values_needed(design), " arrays are left out of the model")
    se <- se[!sparse, ]
    mvalue <- mvalue[!sparse, , drop = FALSE]
    beta <- beta[!sparse, , drop = FALSE]
}
correlation <- NULL
if (!is.null(block)) {
    # The consensus correlation is one trimmed mean over CpGs, so a fixed random
    # subset gives the same estimate at a fraction of the cost (0 = every CpG)
    block_cpgs <- as.integer(opts[["block_cpgs"]])
    rows <- if (block_cpgs > 0 && nrow(mvalue) > block_cpgs) sort(sample.int(nrow(mvalue), block_cpgs)) else seq_len(nrow(mvalue))
    correlation <- duplicateCorrelation(mvalue[rows, , drop = FALSE], design, block = data[[block]])[["consensus.correlation"]]
    report[["block_correlation"]] <- correlation
    report[["block_correlation_cpgs"]] <- length(rows)
}
fit_m <- lmFit(mvalue, design, block = if (is.null(block)) NULL else data[[block]], correlation = correlation)
fit_b <- lmFit(beta, design, block = if (is.null(block)) NULL else data[[block]], correlation = correlation)
# One column per contrast of the trait, for any design of this model
contrasts_of <- function(design) {
    if (model[["trait_type"]] == "categorical" && !is.null(model[["contrasts"]])) {
        level_of <- function(level) {
            column <- paste0("`", trait, "`", level)
            if (column %in% colnames(design)) column else if (paste0(trait, level) %in% colnames(design)) paste0(trait, level) else NA
        }
        contrasts <- lapply(as.character(unlist(model[["contrasts"]])), function(contrast) {
            parts <- strsplit(contrast, "-", fixed = TRUE)[[1]]
            vector <- setNames(rep(0, ncol(design)), colnames(design))
            for (i in 1:2) {
                if (parts[i] == as.character(model[["reference"]])) next
                column <- level_of(parts[i])
                if (is.na(column)) stop("Model '", model[["name"]], "': contrast level ", parts[i], " is not a level of ", trait)
                vector[column] <- if (i == 1) 1 else -1
            }
            vector
        })
        contrast_matrix <- do.call(cbind, contrasts)
        colnames(contrast_matrix) <- as.character(unlist(model[["contrasts"]]))
    } else {
        trait_columns <- grep(paste0("^`?", trait, "`?"), colnames(design), value = TRUE)
        contrast_matrix <- diag(ncol(design))[, match(trait_columns, colnames(design)), drop = FALSE]
        rownames(contrast_matrix) <- colnames(design)
        colnames(contrast_matrix) <- if (model[["trait_type"]] == "continuous") trait
                                     else paste0(sub(paste0("^`?", trait, "`?"), "", trait_columns), "-", model[["reference"]])
    }
    contrast_matrix
}
contrast_matrix <- contrasts_of(design)
fit_m <- eBayes(contrasts.fit(fit_m, contrast_matrix), trend = TRUE, robust = TRUE)
fit_b <- contrasts.fit(fit_b, contrast_matrix)

genomic_lambda <- function(p) median(qchisq(p, 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, 1)
row_info <- as.data.frame(rowData(se))
annotation <- data.table(cpg_id = rownames(se),
                         chr = row_info[["chr"]], pos = row_info[["pos"]], gene = row_info[["gene"]],
                         gene_group = row_info[["gene_group"]], cgi_relation = row_info[["cgi_relation"]])
# Tested for SNP-like betas in the probe filter (from 50 arrays on)
if ("snp_like" %in% names(row_info) && !all(is.na(row_info[["snp_like"]]))) annotation[, snp_like := row_info[["snp_like"]]]
n_per_cpg <- rowSums(!is.na(mvalue))
mean_beta <- rowMeans(beta, na.rm = TRUE)
stats <- list()
tops <- list()
report[["contrasts"]] <- list()
for (k in seq_len(ncol(contrast_matrix))) {
    contrast <- colnames(contrast_matrix)[k]
    t_stat <- fit_m[["t"]][, k]
    p <- fit_m[["p.value"]][, k]
    df <- fit_m[["df.total"]]
    # log-scale lower tail of both signs: pt() of a large positive t rounds to 1 and its z to infinity
    z <- -sign(t_stat) * qnorm(pt(-abs(t_stat), df, log.p = TRUE), log.p = TRUE)
    bc <- bacon(teststatistics = z, na.exclude = TRUE)
    p_bacon <- as.numeric(pval(bc))
    table <- data.table(
        annotation,
        contrast = contrast,
        logfc_m = signif(fit_m[["coefficients"]][, k], 5),
        se_m = signif(fit_m[["stdev.unscaled"]][, k] * sqrt(fit_m[["s2.post"]]), 5),
        delta_beta = signif(fit_b[["coefficients"]][, k], 5),
        t = signif(t_stat, 5),
        p_value = signif(p, 5),
        fdr = signif(p.adjust(p, "BH"), 5),
        p_bacon = signif(p_bacon, 5),
        fdr_bacon = signif(p.adjust(p_bacon, "BH"), 5),
        mean_beta = round(mean_beta, 4),
        n = n_per_cpg
    )
    setorder(table, p_value)
    stats[[contrast]] <- table
    # the P and FDR that define the hits (--correction)
    p_used <- if (opts[["correction"]] == "bacon") "p_bacon" else "p_value"
    fdr_used <- if (opts[["correction"]] == "bacon") "fdr_bacon" else "fdr"
    ranked <- table[order(get(p_used))]
    tops[[contrast]] <- head(ranked, n_top)
    report[["contrasts"]][[contrast]] <- list(
        n_cpgs = sum(!is.na(p)),
        lambda = round(genomic_lambda(p), 4),
        lambda_bacon = round(genomic_lambda(p_bacon), 4),
        bacon_inflation = round(as.numeric(inflation(bc)), 4),
        bacon_bias = round(as.numeric(bias(bc)), 4),
        correction = opts[["correction"]],
        hits_fdr = sum(table[["fdr"]] < fdr_level, na.rm = TRUE),
        hits_higher = sum(table[[fdr_used]] < fdr_level & table[["delta_beta"]] > 0, na.rm = TRUE),
        hits_lower = sum(table[[fdr_used]] < fdr_level & table[["delta_beta"]] < 0, na.rm = TRUE),
        hits_epigenome_wide = sum(table[["p_value"]] < p_ewide, na.rm = TRUE),
        hits_suggestive = sum(table[["p_value"]] < p_suggestive, na.rm = TRUE),
        hits_fdr_bacon = sum(table[["fdr_bacon"]] < fdr_level, na.rm = TRUE),
        hits_epigenome_wide_bacon = sum(table[["p_bacon"]] < p_ewide, na.rm = TRUE),
        top_cpg = ranked[["cpg_id"]][1],
        top_p = ranked[[p_used]][1],
        top_delta_beta = ranked[["delta_beta"]][1]
    )
}
# Cell-type-specific associations (CellDMC design)
cells_table <- empty_cells
lineage_columns <- grep("^cc_", names(data), value = TRUE)
cell_note <- (if (opts[["cell_ewas"]] != "true") "skipped: --skip_cell_ewas"
              else if (length(lineage_columns) < 2) "not run: no cell fractions"
              else if (anyNA(data[, lineage_columns])) "not run: cell fractions missing for some arrays"
              else if (ncol(contrast_matrix) != 1 || !model[["trait_type"]] %in% c("continuous", "binary")) "not run: needs a binary or continuous trait"
              else "")
if (!nzchar(cell_note)) {
    fractions <- as.matrix(data[, lineage_columns])
    colnames(fractions) <- sub("^cc_", "", lineage_columns)
    pheno <- if (model[["trait_type"]] == "continuous") as.numeric(data[[trait]]) else as.numeric(data[[trait]] != as.character(model[["reference"]]))
    cell_design <- model.matrix(~ fractions + pheno:fractions)[, -1, drop = FALSE]
    others <- setdiff(used_covariates, lineage_columns)
    if (length(others) > 0) {
        cell_design <- cbind(cell_design, model.matrix(as.formula(paste("~", paste0("`", others, "`", collapse = " + "))), data = data)[, -1, drop = FALSE])
    }
    interaction_columns <- grep(":pheno\$", colnames(cell_design), value = TRUE)
    if (qr(cell_design)[["rank"]] < ncol(cell_design)) {
        cell_note <- "not run: the cell-type design is not of full rank (a lineage is constant or follows another)"
    } else if (n - ncol(cell_design) < 10) {
        cell_note <- sprintf("not run: %d arrays for %d design columns", n, ncol(cell_design))
    } else {
        fit_cells <- lmFit(beta, cell_design, block = if (is.null(block)) NULL else data[[block]], correlation = correlation)
        cells_table <- rbindlist(lapply(interaction_columns, function(column) {
            estimate <- fit_cells[["coefficients"]][, column]
            se_cell <- fit_cells[["stdev.unscaled"]][, column] * fit_cells[["sigma"]]
            t_cell <- estimate / se_cell
            p_cell <- 2 * pt(-abs(t_cell), fit_cells[["df.residual"]])
            table <- data.table(annotation[, .(cpg_id, chr, pos, gene)], contrast = colnames(contrast_matrix)[1],
                                cell = sub("^fractions", "", sub(":pheno\$", "", column)),
                                estimate = signif(estimate, 5), se = signif(se_cell, 5), t = signif(t_cell, 5),
                                p_value = signif(p_cell, 5), fdr = signif(p.adjust(p_cell, "BH"), 5))
            setorder(table, p_value)
            table
        }))
        # lineages too small, or too inflated, to trust
        median_fraction <- apply(fractions, 2, median)
        lineage_status <- vapply(names(median_fraction), function(l) {
            p <- cells_table[["p_value"]][cells_table[["cell"]] == l]
            lambda <- genomic_lambda(p)
            reasons <- c(if (median_fraction[[l]] < as.numeric(opts[["min_cell_fraction"]])) sprintf("median fraction %.1f%% below %.0f%%", 100 * median_fraction[[l]], 100 * as.numeric(opts[["min_cell_fraction"]])),
                         if (is.finite(lambda) && lambda > as.numeric(opts[["max_cell_lambda"]])) sprintf("lambda %.2f above %s", lambda, opts[["max_cell_lambda"]]))
            if (length(reasons)) paste0("unreliable: ", paste(reasons, collapse = "; ")) else "ok"
        }, character(1))
        cells_table[, lineage_status := lineage_status[cell]]
        cell_note <- "run"
    }
}
report[["cells"]] <- list(status = cell_note)
if (nrow(cells_table) > 0) {
    report[["cells"]][["lineages"]] <- lapply(split(cells_table, by = "cell"), function(x) list(
        hits_fdr = sum(x[["fdr"]] < fdr_level, na.rm = TRUE),
        hits_higher = sum(x[["fdr"]] < fdr_level & x[["estimate"]] > 0, na.rm = TRUE),
        hits_lower = sum(x[["fdr"]] < fdr_level & x[["estimate"]] < 0, na.rm = TRUE),
        lambda = round(genomic_lambda(x[["p_value"]]), 4),
        median_fraction = round(median_fraction[[x[["cell"]][1]]], 4),
        status = x[["lineage_status"]][1],
        top_cpg = x[["cpg_id"]][1], top_p = x[["p_value"]][1], top_estimate = x[["estimate"]][1]))
}
# Methylation of the top CpGs by group: quantiles of at least 10 arrays, so that no
# single array can be read from them. A continuous trait is cut into up to five
# groups of equal size.
if (model[["trait_type"]] == "continuous") {
    n_groups <- max(2, min(5, n %/% 10))
    value_group <- cut(rank(data[[trait]], ties.method = "average"), quantile(seq_len(n), seq(0, 1, length.out = n_groups + 1)), include.lowest = TRUE, labels = FALSE)
    value_labels <- paste("group", seq_len(n_groups), "of", n_groups)
} else {
    value_group <- as.integer(data[[trait]])
    value_labels <- levels(data[[trait]])
}
top_values <- rbindlist(lapply(names(tops), function(contrast) {
    rbindlist(lapply(head(tops[[contrast]][["cpg_id"]], as.integer(opts[["n_top_values"]])), function(cpg) {
        rbindlist(lapply(seq_along(value_labels), function(g) {
            use <- which(value_group == g & !is.na(beta[cpg, ]))
            if (length(use) < 10) return(NULL)
            q <- quantile(beta[cpg, use], c(0.1, 0.25, 0.5, 0.75, 0.9), names = FALSE)
            data.table(contrast = contrast, cpg_id = cpg, group = value_labels[g], group_order = g, n = length(use),
                       trait_mean = if (model[["trait_type"]] == "continuous") signif(mean(data[[trait]][use]), 4) else NA_real_,
                       q10 = round(q[1], 4), q25 = round(q[2], 4), median = round(q[3], 4), q75 = round(q[4], 4), q90 = round(q[5], 4))
        }))
    }))
}))

# A fit of the same trait on some of the arrays or with other covariates. Returns a
# note instead when the design cannot be fitted. P-values are corrected like those
# of the main model (--correction).
refit <- function(rows, covariate_columns) {
    part <- data[rows, , drop = FALSE]
    covariate_columns <- covariate_columns[vapply(covariate_columns, function(column) length(unique(part[[column]])) > 1, logical(1))]
    for (column in covariate_columns) if (is.factor(part[[column]])) part[[column]] <- droplevels(part[[column]])
    if (is.factor(part[[trait]])) {
        if (any(table(part[[trait]]) < 5)) return(list(note = "not tested: fewer than 5 arrays in a trait group"))
    } else if (length(unique(part[[trait]])) < 3) return(list(note = "not tested: the trait does not vary"))
    part_design <- model.matrix(as.formula(paste("~", paste0("`", c(trait, covariate_columns), "`", collapse = " + "))), data = part)
    if (qr(part_design)[["rank"]] < ncol(part_design)) return(list(note = "not tested: confounded covariates"))
    if (nrow(part) - ncol(part_design) < 10) return(list(note = sprintf("not tested: %d arrays for %d design columns", nrow(part), ncol(part_design))))
    # CpGs with too few values among these arrays get no result
    enough <- rowSums(!is.na(mvalue[, rows, drop = FALSE])) >= values_needed(part_design)
    if (!any(enough)) return(list(note = "not tested: too few values per CpG"))
    fit <- function(values) contrasts.fit(lmFit(values[enough, rows, drop = FALSE], part_design, block = if (is.null(block)) NULL else part[[block]], correlation = correlation),
                                          contrasts_of(part_design))
    every_cpg <- function(x) replace(rep(NA_real_, length(enough)), enough, x)
    m <- eBayes(fit(mvalue), trend = TRUE, robust = TRUE)
    b <- fit(beta)
    contrasts <- lapply(seq_len(ncol(m[["coefficients"]])), function(k) {
        t_stat <- m[["t"]][, k]
        z <- -sign(t_stat) * qnorm(pt(-abs(t_stat), m[["df.total"]], log.p = TRUE), log.p = TRUE)
        effect <- m[["coefficients"]][, k]
        # the standard error that gives this z: normal instead of t quantiles, for the meta-analysis
        se <- ifelse(abs(z) > 1e-6, effect / z, m[["stdev.unscaled"]][, k] * sqrt(m[["s2.post"]]))
        lambda <- genomic_lambda(2 * pnorm(-abs(z)))
        if (opts[["correction"]] == "bacon") {
            bc <- bacon(teststatistics = z, na.exclude = TRUE)
            effect <- effect - as.numeric(bias(bc)) * se
            se <- se * as.numeric(inflation(bc))
            z <- effect / se
        }
        p <- 2 * pnorm(-abs(z))
        c(lapply(list(t = t_stat, z = z, effect = effect, se = se, delta_beta = b[["coefficients"]][, k], p = p, fdr = p.adjust(p, "BH")), every_cpg), lambda = lambda)
    })
    names(contrasts) <- colnames(m[["coefficients"]])
    list(note = "tested", n = nrow(part), covariates = covariate_columns, contrasts = contrasts)
}
main_of <- function(contrast) {
    table <- stats[[contrast]][match(rownames(mvalue), cpg_id)]
    list(t = table[["t"]], fdr = table[[if (opts[["correction"]] == "bacon") "fdr_bacon" else "fdr"]], delta_beta = table[["delta_beta"]])
}

# Sensitivity to the cell composition
sensitivity_rows <- list()
sensitivity_cpgs <- list()
for (variant in as.character(unlist(model[["sensitivity"]]))) {
    without_cells <- setdiff(used_covariates, grep("^(cc|cent12)_", used_covariates, value = TRUE))
    cent12 <- setdiff(grep("^cent12_", names(data), value = TRUE), "cent12_Neu")
    variant_covariates <- if (variant == "no_cells") without_cells else c(without_cells, cent12)
    same <- setequal(variant_covariates, used_covariates)
    result <- if (same) list(note = "not tested: the model holds no cell fractions")
              else if (variant == "cells12" && (length(cent12) == 0 || anyNA(data[, cent12]))) list(note = "not tested: no cent12CT fractions")
              else refit(seq_len(n), variant_covariates)
    for (contrast in names(stats)) {
        main <- main_of(contrast)
        hits <- which(main[["fdr"]] < fdr_level)
        row <- data.table(contrast = contrast, variant = variant, note = result[["note"]], n = n, hits_main = length(hits))
        if (result[["note"]] == "tested") {
            other <- result[["contrasts"]][[contrast]]
            other_hit <- !is.na(other[["fdr"]]) & other[["fdr"]] < fdr_level
            agree <- sign(other[["effect"]]) == sign(main[["t"]])
            row[, `:=`(hits_variant = sum(other_hit), hits_kept = sum(other_hit[hits] & agree[hits]),
                       share_kept = if (length(hits) > 0) round(mean(other_hit[hits] & agree[hits]), 4) else NA_real_,
                       share_same_direction = if (length(hits) > 0) round(mean(agree[hits], na.rm = TRUE), 4) else NA_real_,
                       median_effect_ratio = if (length(hits) > 0) round(median(other[["delta_beta"]][hits] / main[["delta_beta"]][hits], na.rm = TRUE), 4) else NA_real_,
                       r_t = round(cor(main[["t"]], other[["t"]], use = "complete.obs"), 4),
                       lambda = round(other[["lambda"]], 4))]
            main_hit <- seq_along(other_hit) %in% hits
            shown <- which(main_hit | other_hit | seq_along(other_hit) %% 100 == 0)
            sensitivity_cpgs[[paste(variant, contrast)]] <- data.table(contrast = contrast, variant = variant, cpg_id = rownames(mvalue)[shown], t_main = signif(main[["t"]][shown], 4),
                t_variant = signif(other[["t"]][shown], 4),
                hit = fifelse(main_hit[shown], fifelse(other_hit[shown], "both", "main model only"), fifelse(other_hit[shown], "variant only", "neither")))
        }
        sensitivity_rows[[paste(variant, contrast)]] <- row
    }
}
if (length(sensitivity_rows) > 0) {
    fwrite(rbindlist(sensitivity_rows, fill = TRUE), paste0(prefix, "_sensitivity.tsv"), sep = "\\t", na = "")
    if (length(sensitivity_cpgs) > 0) write_gz(rbindlist(sensitivity_cpgs), paste0(prefix, "_sensitivity_cpgs.tsv.gz"))
}

# One fit per stratum, combined by an inverse-variance fixed-effect meta-analysis
if (!is.null(model[["stratify_by"]])) {
    strata_values <- as.character(data[[model[["stratify_by"]]]])
    strata <- sort(unique(strata_values[!is.na(strata_values)]))
    if (length(strata) > 10) stop("Model '", model[["name"]], "': stratify_by column ", model[["stratify_by"]], " has ", length(strata), " values; at most 10 strata are fitted")
    fits <- setNames(lapply(strata, function(stratum) {
        rows <- which(strata_values == stratum)
        if (length(rows) < as.integer(opts[["min_stratum_n"]])) return(list(note = sprintf("not tested: fewer than %s arrays", opts[["min_stratum_n"]])))
        refit(rows, setdiff(used_covariates, model[["stratify_by"]]))
    }), strata)
    fitted <- strata[vapply(fits, function(x) x[["note"]] == "tested", logical(1))]
    dir.create("strata", showWarnings = FALSE)
    for (stratum in fitted) for (contrast in names(stats)) {
        x <- fits[[stratum]][["contrasts"]][[contrast]]
        rows <- which(strata_values == stratum)
        file <- gsub("[^A-Za-z0-9_.-]+", "_", paste0(prefix, "_", stratum, if (length(stats) > 1) paste0("_", contrast)))
        write_gz(data.table(cpg_id = rownames(mvalue), effect = signif(x[["effect"]], 5), se = signif(x[["se"]], 5), p_value = signif(x[["p"]], 5),
                            delta_beta = signif(x[["delta_beta"]], 5), n = rowSums(!is.na(mvalue[, rows, drop = FALSE]))), file.path("strata", paste0(file, ".tsv.gz")))
    }
    strata_rows <- list()
    meta_rows <- list()
    forest_rows <- list()
    for (contrast in names(stats)) {
        for (stratum in strata) {
            x <- fits[[stratum]]
            k <- sum(strata_values == stratum, na.rm = TRUE)
            tested <- x[["note"]] == "tested"
            strata_rows[[paste(contrast, stratum)]] <- data.table(contrast = contrast, stratum = stratum, arrays = if (k < 5) "<5" else as.character(k), note = x[["note"]],
                lambda = if (tested) round(x[["contrasts"]][[contrast]][["lambda"]], 4) else NA_real_,
                hits = if (tested) sum(x[["contrasts"]][[contrast]][["fdr"]] < fdr_level, na.rm = TRUE) else NA_integer_)
        }
        if (length(fitted) < 2) next
        column <- function(name) vapply(fitted, function(s) fits[[s]][["contrasts"]][[contrast]][[name]], numeric(nrow(mvalue)))
        effect <- column("effect")
        se <- column("se")
        weight <- 1 / se^2
        weight[!is.finite(weight) | is.na(effect)] <- 0
        effect[weight == 0] <- 0
        k <- rowSums(weight > 0)
        total <- rowSums(weight)
        total[k == 0] <- NA
        combined <- rowSums(weight * effect) / total
        combined_se <- 1 / sqrt(total)
        q <- rowSums(weight * (effect - combined)^2)
        delta <- column("delta_beta")
        delta[weight == 0] <- 0
        p <- 2 * pnorm(-abs(combined / combined_se))
        p[k < 2] <- NA
        signs <- ifelse(weight == 0, "?", ifelse(effect > 0, "+", "-"))
        main <- main_of(contrast)
        meta <- data.table(annotation[, .(cpg_id, chr, pos, gene)], contrast = contrast, strata = k, effect = signif(combined, 5), se = signif(combined_se, 5),
                           delta_beta = signif(rowSums(weight * delta) / total, 5), p_value = signif(p, 5), fdr = signif(p.adjust(p, "BH"), 5),
                           q = signif(q, 5), heterogeneity_p = signif(ifelse(k > 1, pchisq(q, k - 1, lower.tail = FALSE), NA), 5),
                           i_squared = round(ifelse(k > 1 & q > 0, pmax(0, (q - (k - 1)) / q), 0), 4), direction = do.call(paste0, as.data.frame(signs)), fdr_main = main[["fdr"]])
        order_p <- order(meta[["p_value"]])
        top <- head(order_p, 12)
        forest_rows[[contrast]] <- rbindlist(c(
            lapply(fitted, function(s) {
                x <- fits[[s]][["contrasts"]][[contrast]]
                data.table(contrast = contrast, cpg_id = rownames(mvalue)[top], stratum = s, effect = signif(x[["effect"]][top], 5), se = signif(x[["se"]][top], 5))
            }),
            list(data.table(contrast = contrast, cpg_id = rownames(mvalue)[top], stratum = "all strata", effect = signif(combined[top], 5), se = signif(combined_se[top], 5)))))
        meta_rows[[contrast]] <- meta[order_p]
        strata_rows[[paste(contrast, "meta")]] <- data.table(contrast = contrast, stratum = "all strata", arrays = as.character(sum(vapply(fitted, function(s) fits[[s]][["n"]], numeric(1)))),
            note = "meta-analysis", lambda = round(genomic_lambda(p), 4), hits = sum(meta[["fdr"]] < fdr_level, na.rm = TRUE))
    }
    fwrite(rbindlist(strata_rows, fill = TRUE), paste0(prefix, "_strata.tsv"), sep = "\\t", na = "")
    if (length(meta_rows) > 0) {
        write_gz(rbindlist(meta_rows), paste0(prefix, "_meta.tsv.gz"))
        fwrite(rbindlist(forest_rows), paste0(prefix, "_strata_top.tsv"), sep = "\\t", na = "")
    }
}

# The hits against a continuous measure (per SD) among the arrays outside the reference group
if (!is.null(model[["dose"]])) {
    dose_values <- suppressWarnings(as.numeric(as.character(data[[model[["dose"]]]])))
    if (all(is.na(dose_values))) stop("Model '", model[["name"]], "': dose column ", model[["dose"]], " has no numeric value")
    dose_rows <- lapply(names(stats), function(contrast) {
        # of a contrast A-B, the arrays of A; the group itself when A is the reference
        level <- if (model[["trait_type"]] == "categorical" && !is.null(model[["contrasts"]])) strsplit(contrast, "-", fixed = TRUE)[[1]][1]
                 else sub(paste0("-", model[["reference"]], "\$"), "", contrast)
        rows <- which(as.character(data[[trait]]) == level & !is.na(dose_values))
        main <- main_of(contrast)
        hits <- which(main[["fdr"]] < fdr_level)
        note <- if (length(hits) == 0) "not tested: no hits"
                else if (length(rows) < as.integer(opts[["min_stratum_n"]])) sprintf("not tested: fewer than %s arrays with the measure", opts[["min_stratum_n"]])
                else if (length(unique(dose_values[rows])) < 3) "not tested: the measure does not vary" else "tested"
        report[["dose"]][[contrast]] <<- list(note = note, arrays = if (length(rows) < 5) "<5" else as.character(length(rows)), hits = length(hits))
        if (note != "tested") return(NULL)
        part <- data[rows, , drop = FALSE]
        part[["dose_sd"]] <- as.numeric(scale(dose_values[rows]))
        kept <- used_covariates[vapply(used_covariates, function(column) length(unique(part[[column]])) > 1, logical(1))]
        for (column in kept) if (is.factor(part[[column]])) part[[column]] <- droplevels(part[[column]])
        kept <- setdiff(kept, model[["dose"]])
        dose_design <- model.matrix(as.formula(paste("~", paste0("`", c("dose_sd", kept), "`", collapse = " + "))), data = part)
        if (qr(dose_design)[["rank"]] < ncol(dose_design) || nrow(part) - ncol(dose_design) < 10) {
            report[["dose"]][[contrast]][["note"]] <<- "not tested: too few arrays for the covariates"
            return(NULL)
        }
        fit_dose <- lmFit(mvalue[hits, rows, drop = FALSE], dose_design)
        fit_dose_beta <- lmFit(beta[hits, rows, drop = FALSE], dose_design)
        se <- fit_dose[["stdev.unscaled"]][, 2] * fit_dose[["sigma"]]
        p <- 2 * pt(-abs(fit_dose[["coefficients"]][, 2] / se), fit_dose[["df.residual"]])
        data.table(annotation[hits, .(cpg_id, gene)], contrast = contrast, n = length(rows), effect_per_sd = signif(fit_dose[["coefficients"]][, 2], 5), se = signif(se, 5),
                   delta_beta_per_sd = signif(fit_dose_beta[["coefficients"]][, 2], 5), p_value = signif(p, 5), fdr = signif(p.adjust(p, "BH"), 5),
                   delta_beta_trait = main[["delta_beta"]][hits], same_direction = sign(fit_dose[["coefficients"]][, 2]) == sign(main[["t"]][hits]))[order(p_value)]
    })
    dose_table <- rbindlist(dose_rows)
    if (nrow(dose_table) == 0) dose_table <- data.table(cpg_id = character(), gene = character(), contrast = character())
    fwrite(dose_table, paste0(prefix, "_dose.tsv"), sep = "\\t", na = "")
}

write_outputs(rbindlist(stats), rbindlist(tops), design_check, "tested", cells_table)
