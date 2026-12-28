#!/usr/bin/env Rscript
#
# Read the red and green IDAT file of every array with illuminaio, the reader that
# SeSAMe, minfi, ENmix and ewastools use, and list the arrays whose files cannot be
# used: damaged, cut off or empty files, and a pair of files that do not belong
# together. The rows become FAIL rows of the sample QC.
#

prefix <- "${prefix}"
samples_file <- "${samples}"

suppressPackageStartupMessages(library(illuminaio))

samples <- read.delim(samples_file, colClasses = "character", na.strings = c("", "NA"), check.names = FALSE)
samples <- samples[order(samples[["sample"]]), , drop = FALSE]

read_channel <- function(idat_prefix, channel) {
    file <- list.files("idat", full.names = TRUE)
    file <- file[basename(file) %in% paste0(idat_prefix, "_", channel, ".idat", c("", ".gz"))]
    if (length(file) == 0) stop("no ", channel, " file")
    data <- suppressWarnings(readIDAT(file[1]))
    list(addresses = rownames(data[["Quants"]]), complete = !anyNA(data[["Quants"]]), array = paste(data[["Barcode"]], data[["Unknowns"]][["MostlyA"]], sep = "_"))
}

# NA for a usable array, otherwise the reason. The messages of the reader ("argument is of
# length zero") do not help, so the reason names the file and what is wrong with it
check_array <- function(idat_prefix) {
    channels <- lapply(c(red = "Red", green = "Grn"), function(channel) tryCatch(read_channel(idat_prefix, channel), error = function(e) NULL))
    unreadable <- vapply(channels, is.null, logical(1))
    if (any(unreadable)) {
        return(sprintf("%s IDAT file%s cannot be read (damaged or incomplete)", paste(names(channels)[unreadable], collapse = " and "), if (sum(unreadable) > 1) "s" else ""))
    }
    incomplete <- !vapply(channels, function(channel) channel[["complete"]], logical(1))
    if (any(incomplete)) return(sprintf("%s IDAT file has missing values", paste(names(channels)[incomplete], collapse = " and ")))
    if (channels[["red"]][["array"]] != channels[["green"]][["array"]]) return("red and green IDAT files are from different arrays")
    if (!identical(channels[["red"]][["addresses"]], channels[["green"]][["addresses"]])) return("red and green IDAT files have different bead addresses")
    NA_character_
}
reasons <- unlist(parallel::mclapply(samples[["idat_prefix"]], check_array, mc.cores = ${task.cpus}))
if (length(reasons) != nrow(samples)) stop("The check ended without a result for some arrays (out of memory?)")

unreadable <- data.frame(sample = samples[["sample"]], reason = reasons)[!is.na(reasons), , drop = FALSE]
if (nrow(unreadable) == nrow(samples)) {
    stop("No array has a readable pair of IDAT files. ", unreadable[["sample"]][1], ": ", unreadable[["reason"]][1])
}
write.table(unreadable, paste0(prefix, ".tsv"), sep = "\\t", quote = FALSE, row.names = FALSE)

# Software versions
writeLines(c('"${task.process}":', paste0("    illuminaio: ", packageVersion("illuminaio"))), "versions.yml")
