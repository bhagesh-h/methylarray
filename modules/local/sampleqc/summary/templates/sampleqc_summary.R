#!/usr/bin/env Rscript
#
# Sample QC summary: joins the samplesheet, the preprocessing QC and the
# ewastools QC (when it ran) and gives every array a status with its reasons:
#   FAIL      unreadable IDAT files (column 'idat_error' of the sample table, not
#             preprocessed), detection failure, sex mismatch, SNP contamination or failed
#             bisulfite conversion (the converted controls give less signal than
#             the unconverted ones in both probe designs, Infinium I and II)
#   FLAG      control metrics below Illumina's thresholds, sex predictors that
#             disagree or fall between the clusters, genotype conflicts between the
#             arrays or with the external genotypes (--genotypes)
#   PASS      none of the above
#   REPLICATE a second array of a declared replicate_group (--replicate_handling
#             one_per_donor): two arrays of one person are not two independent
#             observations. The group keeps its PASS array with the most detected
#             probes (a FLAG array when none passed). Arrays whose genotypes
#             differ are not replicates of each other and are both kept
#   EXCLUDED  'exclude' set in the samplesheet (not preprocessed)
# With several preprocessing methods (--preprocessing parallel), the preprocessing QC
# tables of the other methods (other_qc/<method>_qc.tsv) are judged too: an array that
# fails with one method fails with all, and the array kept of a replicate group has the
# most detected probes over the methods, so every method analyses the same arrays.
# status_method is the status from this method alone, before replicates are set aside.
# No array is dropped here; samples_retained.txt lists the PASS and FLAG arrays.
#

prefix <- "${prefix}"
samples_file <- "${samples}"
preprocessing_qc_file <- "${preprocessing_qc}"
ewastools_qc_file <- "${ewastools_qc}"
conflicts_file <- "${snp_conflicts}"

defaults <- list(method = "sesame", max_undetected_fraction = "0.1", snp_outlier_threshold = "-4", replicate_handling = "one_per_donor")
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
method <- opts[["method"]]
max_undetected <- as.numeric(opts[["max_undetected_fraction"]])
snp_outlier_threshold <- as.numeric(opts[["snp_outlier_threshold"]])
if (!opts[["replicate_handling"]] %in% c("one_per_donor", "all")) stop("Unknown --replicate_handling: ", opts[["replicate_handling"]])

read_tsv <- function(file) {
    read.delim(file, colClasses = "character", na.strings = c("", "NA"), check.names = FALSE)
}

samples <- read_tsv(samples_file)
absent <- setdiff(c("sample", "reported_sex", "replicate_group", "exclude", "sentrix_id"), names(samples))
if (length(absent) > 0) stop("The sample table has no column ", paste(absent, collapse = ", "))
samples <- samples[order(samples[["sample"]]), , drop = FALSE]
excluded <- tolower(samples[["exclude"]]) %in% "true"
# Arrays with unreadable IDAT files are in no other table: FAIL with that reason
idat_error <- if ("idat_error" %in% names(samples)) samples[["idat_error"]] else rep(NA_character_, nrow(samples))
idat_error[excluded] <- NA

# One table per method, this method first; per array the detected fraction and the predicted sex
other_files <- sort(list.files("other_qc", full.names = TRUE))
qc_files <- setNames(c(preprocessing_qc_file, other_files), c(method, sub("_qc[.]tsv\$", "", basename(other_files))))
if (anyDuplicated(names(qc_files))) stop("Two preprocessing QC tables of one method: ", paste(names(qc_files), collapse = ", "))
pre <- lapply(qc_files, function(file) {
    table <- read_tsv(file)
    detected_column <- intersect(c("frac_detected", "frac_dt"), names(table))[1]
    if (is.na(detected_column)) stop("The preprocessing QC table has no detected-fraction column")
    table <- table[match(samples[["sample"]], table[["sample"]]), , drop = FALSE]
    list(detected = as.numeric(table[[detected_column]]), sex = table[["predicted_sex"]])
})
frac_detected <- pre[[method]][["detected"]]
frac_detected_all <- rowMeans(do.call(cbind, lapply(pre, function(table) table[["detected"]])))
pre_sex <- pre[[method]][["sex"]]

has_ewastools <- nzchar(ewastools_qc_file)
ew <- NULL
conflicts <- NULL
if (has_ewastools) {
    ew <- read_tsv(ewastools_qc_file)
    ew <- ew[match(samples[["sample"]], ew[["sample"]]), , drop = FALSE]
    conflicts <- read_tsv(conflicts_file)
}
ew_value <- function(column) if (is.null(ew) || !column %in% names(ew)) rep(NA_character_, nrow(samples)) else ew[[column]]
ew_sex <- ew_value("predicted_sex")
# predict_sex runs only with reported males and females; then NA means the X and
# Y intensities fall outside both clusters
ew_sex_ran <- any(!is.na(ew_sex))
snp_outlier <- as.numeric(ew_value("snp_outlier"))
reported_sex <- c(M = "male", F = "female")[samples[["reported_sex"]]]

# Bisulfite conversion. The ratio of the converted to the unconverted controls is
# below 1 in both designs only when the conversion itself failed; the ratios to the
# background, '(Bkg)', also miss their threshold in arrays with good data, so they only flag.
failed_metrics <- strsplit(ifelse(is.na(ew_value("failed_controls")), "", ew_value("failed_controls")), ";", fixed = TRUE)
conversion_failed <- vapply(failed_metrics, function(m) {
    any(c("Bisulfite Conversion I Green", "Bisulfite Conversion I Red") %in% m) && "Bisulfite Conversion II" %in% m
}, logical(1))
# Several arrays of one BeadChip with a failed conversion control point to the chip or its batch
conversion_missed <- vapply(failed_metrics, function(m) any(startsWith(m, "Bisulfite Conversion")), logical(1))
chip <- samples[["sentrix_id"]]
conversion_chip <- vapply(seq_len(nrow(samples)), function(i) {
    same <- !excluded & is.na(idat_error) & chip %in% chip[i]
    if (is.na(chip[i]) || !conversion_missed[i] || sum(conversion_missed[same]) < 2) return("")
    sprintf("bisulfite conversion controls below the threshold in %d of %d arrays of BeadChip %s", sum(conversion_missed[same]), sum(same), chip[i])
}, character(1))

# Sex: every available prediction against the reported sex
check_sex <- function(i, method_sex) {
    predictions <- c(method_sex[i], ew_sex[i])
    predictions <- predictions[!is.na(predictions)]
    if (is.na(reported_sex[i])) {
        "not_reported"
    } else if (length(predictions) == 0) {
        "not_predicted"
    } else if (all(predictions == reported_sex[i])) {
        "match"
    } else if (all(predictions != reported_sex[i])) {
        "mismatch"
    } else {
        "inconsistent"
    }
}
# One reason per text, with the methods it holds for when there are several
by_method <- function(texts) {
    texts <- texts[!is.na(texts)]
    if (length(pre) == 1) return(unname(texts))
    vapply(unique(texts), function(text) sprintf("%s (%s)", text, paste(names(texts)[texts == text], collapse = ", ")), character(1), USE.NAMES = FALSE)
}

# Status and reasons of array i, with the preprocessing QC of the named methods
judge <- function(i, methods) {
    fail <- by_method(vapply(pre[methods], function(table) {
        undetected <- 1 - table[["detected"]][i]
        if (is.na(undetected) || undetected <= max_undetected) return(NA_character_)
        sprintf("%.1f%% of probes undetected (maximum %.1f%%)", 100 * undetected, 100 * max_undetected)
    }, character(1)))
    fail <- c(fail, by_method(vapply(pre[methods], function(table) {
        if (check_sex(i, table[["sex"]]) != "mismatch") return(NA_character_)
        sprintf("predicted sex %s, reported %s", na.omit(c(table[["sex"]][i], ew_sex[i]))[1], reported_sex[i])
    }, character(1))))
    flag <- character()
    for (name in methods) if (check_sex(i, pre[[name]][["sex"]]) == "inconsistent") {
        flag <- c(flag, sprintf("sex predictions disagree (%s %s, ewastools %s)", name, pre[[name]][["sex"]][i], ew_sex[i]))
    }
    if (ew_sex_ran && is.na(ew_sex[i])) {
        flag <- c(flag, "X and Y intensities outside the male and female clusters")
    }
    if (!is.na(snp_outlier[i]) && snp_outlier[i] > snp_outlier_threshold) {
        fail <- c(fail, sprintf("SNP outlier score %.2f above %g (possible contamination)", snp_outlier[i], snp_outlier_threshold))
    }
    if (conversion_failed[i]) {
        fail <- c(fail, "bisulfite conversion failed: more signal from unconverted than from converted controls in both probe designs")
    }
    if (nzchar(conversion_chip[i])) flag <- c(flag, conversion_chip[i])
    if (has_ewastools && ew_value("control_failed")[i] %in% "TRUE") {
        flag <- c(flag, paste0("control metrics below Illumina thresholds: ", gsub(";", ", ", ew_value("failed_controls")[i])))
    }
    if (!is.null(conflicts) && nrow(conflicts) > 0) {
        mine <- conflicts[conflicts[["sample1"]] == samples[["sample"]][i] | conflicts[["sample2"]] == samples[["sample"]][i], , drop = FALSE]
        for (j in seq_len(nrow(mine))) {
            other <- setdiff(c(mine[["sample1"]][j], mine[["sample2"]][j]), samples[["sample"]][i])
            same_donor <- mine[["expected_donor1"]][j] == mine[["expected_donor2"]][j]
            flag <- c(flag, sprintf(
                if (same_donor) "genotypes differ from %s in the same replicate group (agreement %s)"
                else "genotypes match %s from a different donor (agreement %s)",
                other, mine[["agreement"]][j]))
        }
    }

    if (ew_value("genotype_result")[i] %in% "mismatch") {
        other <- ew_value("genotype_best_match")[i]
        flag <- c(flag, sprintf("genotypes do not match %s of --genotypes%s", ew_value("genotype_expected")[i],
                                if (is.na(other)) "" else paste0(", they match ", other)))
    }

    c(if (length(fail) > 0) "FAIL" else if (length(flag) > 0) "FLAG" else "PASS", paste(c(fail, flag), collapse = "; "))
}

statuses <- rep("EXCLUDED", nrow(samples))
status_method <- statuses
reasons <- rep("excluded in the samplesheet", nrow(samples))
sex_check <- rep(NA_character_, nrow(samples))
unreadable <- which(!is.na(idat_error))
statuses[unreadable] <- "FAIL"
status_method[unreadable] <- "FAIL"
reasons[unreadable] <- idat_error[unreadable]
for (i in setdiff(which(!excluded), unreadable)) {
    sex_check[i] <- check_sex(i, pre_sex)
    judged <- judge(i, names(pre))
    statuses[i] <- judged[1]
    reasons[i] <- judged[2]
    status_method[i] <- judge(i, method)[1]
}

# One array per replicate group
if (opts[["replicate_handling"]] == "one_per_donor") {
    in_conflict <- function(a, b) !is.null(conflicts) && any((conflicts[["sample1"]] == a & conflicts[["sample2"]] == b) |
                                                             (conflicts[["sample1"]] == b & conflicts[["sample2"]] == a))
    analysed <- statuses %in% c("PASS", "FLAG")
    for (group in unique(na.omit(samples[["replicate_group"]][analysed]))) {
        members <- which(analysed & samples[["replicate_group"]] %in% group)
        members <- members[order(statuses[members] != "PASS", -frac_detected_all[members], samples[["sample"]][members])]
        kept <- integer()
        for (i in members) {
            same <- kept[!vapply(kept, function(k) in_conflict(samples[["sample"]][k], samples[["sample"]][i]), logical(1))]
            if (length(same) == 0) {
                kept <- c(kept, i)
            } else {
                statuses[i] <- "REPLICATE"
                reasons[i] <- paste(c(paste("replicate of", samples[["sample"]][same[1]], "(kept)"), reasons[i][nzchar(reasons[i])]), collapse = "; ")
            }
        }
    }
}

qc <- data.frame(
    sample = samples[["sample"]],
    status = statuses,
    reasons = reasons,
    frac_detected = round(frac_detected, 4),
    reported_sex = unname(reported_sex),
    predicted_sex = pre_sex,
    predicted_sex_ewastools = ew_sex,
    sex_check = sex_check,
    sex_x = ew_value("sex_x"),
    sex_y = ew_value("sex_y"),
    snp_outlier = snp_outlier,
    inferred_donor = ew_value("inferred_donor"),
    relatives = ew_value("relatives"),
    replicate_group = samples[["replicate_group"]],
    failed_controls = ew_value("failed_controls"),
    check.names = FALSE
)
names(qc)[names(qc) == "predicted_sex"] <- paste0("predicted_sex_", method)
if (!is.null(ew) && "genotype_result" %in% names(ew)) qc[["genotype_result"]] <- ew[["genotype_result"]]
if (length(pre) > 1) qc[["status_method"]] <- status_method
# The Illumina control metrics of ewastools, for the PCA associations
if (!is.null(ew)) for (column in grep("^ctrl_", names(ew), value = TRUE)) qc[[column]] <- ew[[column]]
write.table(qc, paste0(prefix, ".tsv"), sep = "\\t", quote = FALSE, row.names = FALSE, na = "")
writeLines(qc[["sample"]][qc[["status"]] %in% c("PASS", "FLAG")], paste0(prefix, "_retained.txt"))

# MultiQC general statistics
mqc <- data.frame(Sample = qc[["sample"]], qc_status = qc[["status"]], sex_check = qc[["sex_check"]])
pconfig <- c(
    "# id: 'sample_qc'",
    "# section_name: 'Sample QC'",
    "# plot_type: 'generalstats'",
    "# pconfig:",
    "#     qc_status:",
    "#         title: 'QC status'",
    "#         description: 'PASS, FLAG, FAIL, REPLICATE or EXCLUDED (see the Sample QC status table)'",
    "#     sex_check:",
    "#         title: 'Sex check'",
    "#         description: 'Predicted against reported sex'"
)
if (has_ewastools) {
    mqc[["snp_outlier"]] <- qc[["snp_outlier"]]
    pconfig <- c(pconfig,
        "#     snp_outlier:",
        "#         title: 'SNP outlier'",
        paste0("#         description: 'ewastools SNP outlier score; above ", snp_outlier_threshold, " suggests contamination'"),
        "#         format: '{:,.2f}'")
}
writeLines(pconfig, paste0(prefix, "_mqc.tsv"))
write.table(mqc, paste0(prefix, "_mqc.tsv"), sep = "\\t", quote = FALSE, row.names = FALSE, append = TRUE, na = "")

# MultiQC table with the status and reasons
writeLines(c(
    "# id: 'sample_qc_status'",
    "# section_name: 'Sample QC status'",
    "# description: 'Status of every array with the reasons. Arrays marked FAIL, REPLICATE or EXCLUDED do not go on to the analysis.'",
    "# plot_type: 'table'"
), paste0(prefix, "_status_mqc.tsv"))
write.table(data.frame(Sample = qc[["sample"]], Status = qc[["status"]], Reasons = qc[["reasons"]]),
    paste0(prefix, "_status_mqc.tsv"), sep = "\\t", quote = FALSE, row.names = FALSE, append = TRUE)

# MultiQC scatter plot of the ewastools X and Y intensities
if (has_ewastools && any(!is.na(qc[["sex_x"]]))) {
    colours <- c(female = "#d95f02", male = "#1b9e77")
    points <- list()
    for (i in which(!is.na(qc[["sex_x"]]))) {
        colour <- if (is.na(qc[["reported_sex"]][i])) "#999999" else colours[[qc[["reported_sex"]][i]]]
        points[[qc[["sample"]][i]]] <- list(x = as.numeric(qc[["sex_x"]][i]), y = as.numeric(qc[["sex_y"]][i]), color = colour)
    }
    jsonlite::write_json(list(
        id = "sample_qc_sex",
        section_name = "Sex check",
        description = "Normalised X and Y chromosome intensities from ewastools, coloured by reported sex (orange female, green male, grey not reported). Females have high X and low Y intensities, males the reverse.",
        plot_type = "scatter",
        pconfig = list(id = "sample_qc_sex_plot", title = "Sample QC: X and Y intensities",
                       xlab = "Normalised X intensity", ylab = "Normalised Y intensity"),
        data = points
    ), paste0(prefix, "_sex_mqc.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
}

# Software versions
writeLines(c('"${task.process}":', paste0("    R: ", getRversion())), "versions.yml")
