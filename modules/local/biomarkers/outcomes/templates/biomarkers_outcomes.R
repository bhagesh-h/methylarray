#!/usr/bin/env Rscript
#
# Phenotypes of a declared type (--types column:type,...) against every clock
# acceleration, DNA methylation score and cell value, with a model that fits the
# type. The phenotype is the outcome and the measure the exposure, so every
# estimate is a ratio per SD of the measure, with the covariates of the clock
# tests and age held:
#   - binary: logistic regression, odds ratio
#   - count (whole numbers from 0): negative binomial regression, rate ratio;
#     Poisson when the counts have no extra variance and the first one does not
#     converge
#   - ordinal (numbers in order): proportional odds model, odds ratio of a higher
#     level
#   - conditional (many zeros, else positive): two models, odds ratio of a value
#     above zero, and ratio of the geometric means among the values above zero
#   - survival (time/event:survival): Cox regression, hazard ratio, with the test
#     of proportional hazards of the measure (Schoenfeld residuals)
# Confidence intervals and P-values are Wald, except t for the linear model.
# Tests with fewer than --min_n arrays, or fewer than 10 arrays with and without
# the event, are left out, as are models that do not converge. Benjamini-Hochberg
# within each phenotype and model, clocks and scores apart from cells.
# Survival curves of the thirds of a measure (Kaplan-Meier) are written at 50
# regular times for the four measures with the smallest P, while at least five
# arrays are at risk, so no time of a single person is shown.
#

prefix <- "${prefix}"
values_file <- "${values}"
phenotypes_file <- "${phenotypes}"

defaults <- list(min_n = "20", types = "")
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
suppressPackageStartupMessages({
    library(MASS)
    library(survival)
    library(jsonlite)
})
writeLines(c('"${task.process}":', paste0("    R: ", getRversion()), paste0("    MASS: ", packageVersion("MASS")),
             paste0("    survival: ", packageVersion("survival")), paste0("    jsonlite: ", packageVersion("jsonlite"))), "versions.yml")

min_events <- 10
number <- function(column) {
    x <- phenotypes[[column]]
    if (is.null(x)) stop("--phenotype_types: '", column, "' is not in the phenotype table")
    v <- suppressWarnings(as.numeric(as.character(x)))
    if (any(is.na(v) & !is.na(x))) stop("--phenotype_types: '", column, "' must be numeric")
    v
}
two_levels <- function(column) {
    x <- phenotypes[[column]]
    if (is.null(x)) stop("--phenotype_types: '", column, "' is not in the phenotype table")
    levels <- unique(as.character(na.omit(x)))
    if (length(levels) != 2) stop("--phenotype_types: '", column, "' must have two values")
    known <- levels[tolower(levels) %in% c("no", "0", "false", "f", "n", "never", "control", "none")]
    reference <- if (length(known) > 0) known[1] else sort(levels)[1]
    ifelse(is.na(x), NA, as.numeric(as.character(x) != reference))
}
# The outcome of each declared phenotype: a list of models, each with y (and time)
outcomes <- list()
add <- function(...) outcomes[[length(outcomes) + 1]] <<- list(...)
for (entry in strsplit(opts[["types"]], ",", fixed = TRUE)[[1]]) {
    column <- sub(":[a-z]+\$", "", entry)
    type <- sub("^.*:", "", entry)
    if (type == "binary") {
        add(trait = column, columns = column, type = type, model = "logistic", effect = "odds ratio", y = two_levels(column))
    } else if (type == "count") {
        y <- number(column)
        if (any(y < 0 | y != round(y), na.rm = TRUE)) stop("--phenotype_types: '", column, "' is not a count (whole numbers from 0)")
        add(trait = column, columns = column, type = type, model = "negative binomial", effect = "rate ratio", y = y)
    } else if (type == "ordinal") {
        y <- number(column)
        if (length(unique(na.omit(y))) < 3) stop("--phenotype_types: '", column, "' needs at least three levels; use binary for two")
        add(trait = column, columns = column, type = type, model = "proportional odds", effect = "odds ratio", y = y)
    } else if (type == "conditional") {
        y <- number(column)
        if (any(y < 0, na.rm = TRUE)) stop("--phenotype_types: '", column, "' has values below 0")
        add(trait = column, columns = column, type = type, model = "above zero", effect = "odds ratio", y = as.numeric(y > 0))
        add(trait = column, columns = column, type = type, model = "amount above zero", effect = "ratio of means", y = ifelse(y > 0, log(y), NA))
    } else if (type == "survival") {
        columns <- strsplit(column, "/", fixed = TRUE)[[1]]
        time <- number(columns[1])
        if (any(time <= 0, na.rm = TRUE)) stop("--phenotype_types: '", columns[1], "' has follow-up times of 0 or less")
        add(trait = columns[2], columns = columns, type = type, model = "Cox", effect = "hazard ratio", y = two_levels(columns[2]), time = time)
    } else {
        stop("--phenotype_types: unknown type '", type, "'")
    }
}

fit_model <- function(outcome, x, covariates) {
    covariates <- covariates[, setdiff(names(covariates), outcome[["columns"]]), drop = FALSE]
    d <- data.frame(y = outcome[["y"]], x = as.numeric(scale(x)))
    if (!is.null(outcome[["time"]])) d[["time"]] <- outcome[["time"]]
    d[paste0("covariate_", seq_along(covariates), recycle0 = TRUE)] <- lapply(covariates, function(v) if (is.character(v)) factor(v) else v)
    d <- droplevels(d[complete.cases(d), , drop = FALSE])
    d <- d[, names(d) %in% c("y", "x", "time") | vapply(d, function(v) length(unique(v)) > 1, logical(1)), drop = FALSE]
    n <- nrow(d)
    if (n < min_n || sd(d[["x"]]) == 0 || length(unique(d[["y"]])) < 2) return(NULL)
    events <- NA
    model <- outcome[["model"]]
    if (model %in% c("logistic", "above zero", "Cox")) {
        events <- sum(d[["y"]])
        if (min(events, if (model == "Cox") Inf else n - events) < min_events) return(NULL)
    }
    converged <- TRUE
    p_assumption <- NA
    # a warning of a fit (separation, no convergence) leaves the test out
    quiet <- function(expr) withCallingHandlers(tryCatch(expr, error = function(e) NULL), warning = function(w) { converged <<- FALSE; invokeRestart("muffleWarning") })
    if (model %in% c("logistic", "above zero")) {
        fit <- quiet(glm(y ~ ., data = d, family = binomial()))
        row <- if (is.null(fit)) NULL else coef(summary(fit))["x", ]
    } else if (model == "negative binomial") {
        fit <- quiet(glm.nb(y ~ ., data = d))
        if (is.null(fit) || !converged) {
            converged <- TRUE
            fit <- quiet(glm(y ~ ., data = d, family = poisson()))
            if (is.null(fit) || sum(residuals(fit, type = "pearson")^2) / fit[["df.residual"]] > 1.2) return(NULL)
            model <- "Poisson"
        }
        row <- coef(summary(fit))["x", ]
    } else if (model == "proportional odds") {
        d[["y"]] <- factor(d[["y"]], ordered = TRUE)
        fit <- quiet(polr(y ~ ., data = d, Hess = TRUE))
        row <- if (is.null(fit)) NULL else {
            r <- coef(summary(fit))["x", ]
            c(r[1:3], 2 * pnorm(-abs(r[3])))
        }
    } else if (model == "amount above zero") {
        fit <- quiet(lm(y ~ ., data = d))
        row <- if (is.null(fit) || fit[["df.residual"]] < 10) NULL else coef(summary(fit))["x", ]
    } else {
        fit <- quiet(coxph(Surv(time, y) ~ ., data = d))
        row <- if (is.null(fit)) NULL else {
            r <- coef(summary(fit))["x", ]
            p_assumption <- quiet(cox.zph(fit, terms = FALSE))[["table"]]["x", "p"]
            c(r[["coef"]], r[["se(coef)"]], r[["z"]], r[["Pr(>|z|)"]])
        }
    }
    if (is.null(row) || !converged || !is.finite(row[2])) return(NULL)
    width <- (if (model == "amount above zero") qt(0.975, fit[["df.residual"]]) else qnorm(0.975)) * row[2]
    data.frame(model = model, effect = outcome[["effect"]], estimate = exp(row[1]), ci_low = exp(row[1] - width), ci_high = exp(row[1] + width),
               p = row[4], q = NA_real_, n = n, events = events, p_assumption = p_assumption, row.names = NULL)
}

exposures <- grep("^(measure|cell):", names(values), value = TRUE)
rows <- list()
for (outcome in outcomes) for (exposure in exposures) {
    set <- sub(":.*", "", exposure)
    measure <- sub("^[a-z]+:", "", exposure)
    # sex is always held for the cell values, as in their other tests
    held <- covariates[, setdiff(names(covariates), measure), drop = FALSE]
    if (set == "cell" && !"reported_sex" %in% names(held)) held[["reported_sex"]] <- values[["men"]]
    held <- held[, vapply(held, function(v) sum(!is.na(v)) >= min_n, logical(1)), drop = FALSE]
    r <- fit_model(outcome, values[[exposure]], held)
    if (!is.null(r)) rows[[length(rows) + 1]] <- cbind(data.frame(set = set, measure = measure, trait = outcome[["trait"]], type = outcome[["type"]], part = outcome[["model"]]), r)
}
columns <- c("set", "measure", "trait", "type", "model", "effect", "estimate", "ci_low", "ci_high", "p", "q", "n", "events", "p_assumption")
table <- empty(columns)
if (length(rows) > 0) {
    table <- do.call(rbind, rows)
    table[["q"]] <- ave(table[["p"]], table[["set"]], table[["trait"]], table[["part"]], FUN = function(p) p.adjust(p, "BH"))
    table <- table[, columns]
}
write_tsv(round_table(table), paste0(prefix, "_outcomes.tsv"))

# Kaplan-Meier curves of the thirds of the measures with the smallest P
curves <- empty(c("measure", "trait", "group", "n", "events", "time", "survival", "at_risk"))
rows <- list()
for (outcome in Filter(function(o) o[["type"]] == "survival", outcomes)) {
    top <- table[table[["type"]] == "survival" & table[["trait"]] == outcome[["trait"]] & table[["set"]] == "measure", , drop = FALSE]
    for (measure in head(top[["measure"]][order(top[["p"]])], 4)) {
        x <- values[[paste0("measure:", measure)]]
        cuts <- quantile(x, c(1, 2) / 3, na.rm = TRUE)
        d <- data.frame(time = outcome[["time"]], y = outcome[["y"]], group = ifelse(x <= cuts[1], "low", ifelse(x <= cuts[2], "middle", "high")))
        d <- d[complete.cases(d), ]
        for (g in c("low", "middle", "high")) {
            in_group <- d[d[["group"]] == g, ]
            if (nrow(in_group) < 10) next
            times <- seq(0, max(d[["time"]]), length.out = 51)
            s <- summary(survfit(Surv(time, y) ~ 1, data = in_group), times = times, extend = TRUE)
            shown <- s[["n.risk"]] >= 5
            rows[[length(rows) + 1]] <- data.frame(measure = measure, trait = outcome[["trait"]], group = g, n = nrow(in_group), events = sum(in_group[["y"]]),
                                                   time = s[["time"]][shown], survival = s[["surv"]][shown], at_risk = s[["n.risk"]][shown])
        }
    }
}
if (length(rows) > 0) curves <- do.call(rbind, rows)
write_tsv(round_table(curves), paste0(prefix, "_survival.tsv"))

if (nrow(table) > 0) {
    top <- head(table[order(table[["p"]]), ], 50)
    write_json(list(id = "biomarker_outcomes", section_name = "Clocks, scores and cells: typed phenotypes",
                    description = "Regression of each phenotype with a declared type on every acceleration, score and cell value, with age and the covariates of the clock tests held: ratio per SD of the measure. The 50 tests with the smallest P; all are in biomarkers_outcomes.tsv.",
                    plot_type = "table", pconfig = list(id = "biomarker_outcomes_table", title = "Typed phenotypes against accelerations, scores and cells"),
                    data = setNames(lapply(seq_len(nrow(top)), function(i) list(Model = top[["model"]][i], Effect = top[["effect"]][i], Estimate = signif(top[["estimate"]][i], 3),
                                        `95% CI` = paste(signif(top[["ci_low"]][i], 3), "to", signif(top[["ci_high"]][i], 3)), P = signif(top[["p"]][i], 3), q = signif(top[["q"]][i], 3), n = top[["n"]][i])),
                                    paste0(top[["trait"]], ifelse(top[["type"]] == "conditional", paste0(" (", top[["model"]], ")"), ""), ": ", top[["measure"]]))),
               paste0(prefix, "_outcomes_mqc.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
}
