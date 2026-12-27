#!/usr/bin/env Rscript
#
# Causal mediation analysis (R package mediation, Tingley et al. 2014) of the
# models the user names: does the exposure act on the outcome through the
# mediator? One row of the table per model: exposure, mediator, outcome, and
# optionally sex (all, men, women or each: all three).
#   - names are phenotype columns, clocks (the acceleration is used when there is
#     one), DNA methylation scores and cell values (B, CD4T, CD8T, NK, Mono, Gran, mdNLR)
#   - a mediator or outcome with two values gets a logistic model, and the effects
#     on an outcome with two values are differences in probability; others get a
#     linear model, with every continuous variable in SD
#   - effects: through the mediator (ACME), direct (ADE), total, and the share of
#     the total that is mediated, for one SD more of a continuous exposure or for
#     the second value of a binary one against the first
#   - age and the covariates of the clock tests are held in both models; percentile
#     confidence intervals and P-values from --sims bootstrap samples
#   - Benjamini-Hochberg over the models, within each stratum and effect
# The effects are causal only if nothing unmeasured links exposure, mediator and
# outcome, and the exposure comes before the mediator before the outcome; neither
# can be tested here, and cross-sectional data cannot show the order.
#

prefix <- "${prefix}"
values_file <- "${values}"
phenotypes_file <- "${phenotypes}"
mediation_file <- "${mediation}"

defaults <- list(min_n = "50", sims = "5000", seed = "42")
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

read_table <- function(file) {
    lines <- readLines(file)
    sep <- if (grepl("\\t", lines[1])) "\\t" else ","
    read.delim(text = lines, sep = sep, check.names = FALSE, na.strings = c("", "NA"), stringsAsFactors = FALSE)
}
write_tsv <- function(table, file) write.table(table, file, sep = "\\t", quote = FALSE, row.names = FALSE, na = "")
round_table <- function(table) {
    for (column in names(table)) if (is.numeric(table[[column]])) table[[column]] <- signif(table[[column]], 4)
    table
}
empty <- function(columns) as.data.frame(setNames(replicate(length(columns), character(), simplify = FALSE), columns))
values <- read_table(values_file)
phenotypes <- read_table(phenotypes_file)
phenotypes <- phenotypes[match(values[["sample"]], phenotypes[["sample"]]), , drop = FALSE]
covariates <- values[, startsWith(names(values), "covariate:"), drop = FALSE]
names(covariates) <- sub("^covariate:", "", names(covariates))
covariates[["reported_age"]] <- values[["age"]]
sims <- as.integer(opts[["sims"]])

suppressPackageStartupMessages(library(mediation))
writeLines(c('"${task.process}":', paste0("    R: ", getRversion()), paste0("    mediation: ", packageVersion("mediation"))), "versions.yml")

models <- read_table(mediation_file)
absent <- setdiff(c("exposure", "mediator", "outcome"), names(models))
if (length(absent) > 0) stop("--mediation: missing columns: ", paste(absent, collapse = ", "))
if (!"sex" %in% names(models)) models[["sex"]] <- "all"
models[["sex"]][is.na(models[["sex"]])] <- "all"
if (!all(models[["sex"]] %in% c("all", "men", "women", "each"))) stop("--mediation: sex must be all, men, women or each")

variable <- function(name) {
    for (column in paste0(c("measure:", "measure:", "cell:"), name, c(" acceleration", "", ""))) if (column %in% names(values)) return(values[[column]])
    if (name == "age") return(values[["age"]])
    x <- phenotypes[[name]]
    if (is.null(x)) stop("--mediation: '", name, "' is not a phenotype, clock, score or cell value of this run")
    v <- suppressWarnings(as.numeric(as.character(x)))
    if (all(is.na(v) == is.na(x)) && length(unique(na.omit(v))) > 2) return(v)
    levels <- unique(as.character(na.omit(x)))
    if (length(levels) != 2) stop("--mediation: '", name, "' has neither numbers nor two values")
    known <- levels[tolower(levels) %in% c("no", "0", "false", "f", "n", "never", "control", "none")]
    reference <- if (length(known) > 0) known[1] else sort(levels)[1]
    ifelse(is.na(x), NA, as.numeric(as.character(x) != reference))
}
is_binary <- function(v) length(unique(v)) == 2

columns <- c("exposure", "mediator", "outcome", "stratum", "effect", "estimate", "ci_low", "ci_high", "p", "q", "n", "sims", "note")
rows <- list()
for (i in seq_len(nrow(models))) {
    terms <- unlist(models[i, c("exposure", "mediator", "outcome")])
    if (anyNA(terms) || anyDuplicated(terms)) stop("--mediation: row ", i, " needs three different variables")
    full <- data.frame(exposure = variable(terms[["exposure"]]), mediator = variable(terms[["mediator"]]), outcome = variable(terms[["outcome"]]))
    held <- covariates[, setdiff(names(covariates), c(terms, if ("age" %in% terms) "reported_age")), drop = FALSE]
    held <- held[, vapply(held, function(v) sum(!is.na(v)) >= min_n, logical(1)), drop = FALSE]
    full[paste0("covariate_", seq_along(held), recycle0 = TRUE)] <- lapply(held, function(v) if (is.character(v)) factor(v) else v)
    for (stratum in if (models[["sex"]][i] == "each") c("all", "men", "women") else models[["sex"]][i]) {
        keep <- if (stratum == "all") TRUE else values[["men"]] %in% (stratum == "men")
        d <- full[keep & complete.cases(full), , drop = FALSE]
        d <- droplevels(d)
        base <- data.frame(exposure = terms[["exposure"]], mediator = terms[["mediator"]], outcome = terms[["outcome"]], stratum = stratum)
        skip <- function(note) rows[[length(rows) + 1]] <<- cbind(base, data.frame(effect = "mediated (ACME)", estimate = NA, ci_low = NA, ci_high = NA, p = NA, q = NA_real_, n = nrow(d), sims = 0, note = note))
        if (nrow(d) < min_n) { skip(paste("fewer than", min_n, "arrays")); next }
        if (any(vapply(d[1:3], function(v) length(unique(v)) < 2, logical(1)))) { skip("a variable has one value"); next }
        d <- d[, seq_along(d) <= 3 | vapply(d, function(v) length(unique(v)) > 1, logical(1)), drop = FALSE]
        for (column in names(d)[1:3]) {
            if (is_binary(d[[column]])) {
                d[[column]] <- as.numeric(d[[column]] == max(d[[column]]))
            } else {
                d[[column]] <- as.numeric(scale(d[[column]]))
            }
        }
        if (min(vapply(d[1:3], function(v) if (is_binary(v)) min(table(v)) else Inf, numeric(1))) < 10) { skip("fewer than 10 arrays in a group"); next }
        rest <- names(d)[-(1:3)]
        fit <- function(y, x) {
            f <- reformulate(c(x, rest), y)
            # the formula and data are written into the call, because mediate() refits the model from it
            if (is_binary(d[[y]])) eval(bquote(glm(.(f), data = d, family = binomial()))) else eval(bquote(lm(.(f), data = d)))
        }
        set.seed(as.integer(opts[["seed"]]))
        m <- tryCatch(suppressMessages(suppressWarnings(mediate(fit("mediator", "exposure"), fit("outcome", c("exposure", "mediator")), treat = "exposure", mediator = "mediator",
                                                                control.value = 0, treat.value = 1, boot = TRUE, sims = sims))),
                      error = function(e) conditionMessage(e))
        if (is.character(m)) { skip(gsub("[[:space:]]+", " ", m)); next }
        # without an interaction a linear outcome has one value for both arms; else the average over the arms
        pick <- function(average, single) if (!is.null(m[[average]])) m[[average]] else m[[single]]
        effects <- list(`mediated (ACME)` = list(pick("d.avg", "d0"), pick("d.avg.ci", "d0.ci"), pick("d.avg.p", "d0.p")),
                        `direct (ADE)` = list(pick("z.avg", "z0"), pick("z.avg.ci", "z0.ci"), pick("z.avg.p", "z0.p")),
                        total = list(m[["tau.coef"]], m[["tau.ci"]], m[["tau.p"]]),
                        `share mediated` = list(pick("n.avg", "n0"), pick("n.avg.ci", "n0.ci"), pick("n.avg.p", "n0.p")))
        for (effect in names(effects)) {
            e <- effects[[effect]]
            rows[[length(rows) + 1]] <- cbind(base, data.frame(effect = effect, estimate = e[[1]], ci_low = e[[2]][[1]], ci_high = e[[2]][[2]],
                                              # no bootstrap sample beyond zero means P below 1 / sims, not 0
                                              p = max(e[[3]], 1 / sims), q = NA_real_, n = nrow(d), sims = sims, note = ""))
        }
    }
}
table <- if (length(rows) > 0) do.call(rbind, rows) else empty(columns)
if (nrow(table) > 0) table[["q"]] <- ave(table[["p"]], table[["stratum"]], table[["effect"]], FUN = function(p) p.adjust(p, "BH"))
write_tsv(round_table(table[, columns]), paste0(prefix, "_mediation.tsv"))
