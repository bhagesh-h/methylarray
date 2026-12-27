#!/usr/bin/env Rscript
#
# Mean beta value of every CpG in purified cell types, from --cell_type_reference:
#   - a GEO series matrix with beta values and the sample characteristic
#     'cell type: <name>', for example GSE110554 (Salas et al. 2018). Mixtures and
#     whole blood are left out
#   - or a table with a column cpg and one column of mean beta values per cell type,
#     such as the output of this step
# The file is read in chunks, because a series matrix of 850K CpGs is large.
#

input_file <- "${reference}"
prefix <- "${prefix}"

defaults <- list(chunk = "50000")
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
chunk <- as.integer(opts[["chunk"]])

suppressPackageStartupMessages(library(data.table))
writeLines(c('"${task.process}":', paste0("    R: ", getRversion()), paste0("    data.table: ", packageVersion("data.table"))), "versions.yml")

connection <- gzfile(input_file, "r")
first <- readLines(connection, n = 1)
if (length(first) == 0) stop("The file of --cell_type_reference is empty")
sep <- "\\t"
types <- NULL
if (startsWith(first, "!")) {
    # GEO writes a characteristic of one sample in another row when an earlier one
    # is missing or added, so the cell type is looked for in every row
    line <- first
    while (length(line) == 1 && !startsWith(line, "!series_matrix_table_begin")) {
        if (startsWith(line, "!Sample_characteristics_ch1")) {
            values <- gsub("\\"", "", strsplit(line, "\\t", fixed = TRUE)[[1]][-1])
            if (is.null(types)) types <- rep(NA_character_, length(values))
            named <- which(grepl("^cell[ _.]?type: *", values, ignore.case = TRUE))
            named <- named[named <= length(types)]
            types[named] <- sub("^[^:]*: *", "", values[named])
        }
        line <- readLines(connection, n = 1)
    }
    if (length(line) == 0) stop("The GEO series matrix of --cell_type_reference has no data table")
    if (is.null(types) || all(is.na(types))) stop("The GEO series matrix of --cell_type_reference has no sample characteristic 'cell type'")
    header <- gsub("\\"", "", strsplit(readLines(connection, n = 1), "\\t", fixed = TRUE)[[1]])
    if (length(header) != length(types) + 1) stop("The GEO series matrix of --cell_type_reference has ", length(header) - 1, " data columns and ", length(types), " samples")
    types[grepl("mix|whole.?blood|^wbc?\$|pbmc|^na\$", types, ignore.case = TRUE)] <- NA
} else {
    if (!grepl("\\t", first, fixed = TRUE)) sep <- ","
    header <- gsub("\\"", "", strsplit(first, sep, fixed = TRUE)[[1]])
    cpg_column <- which(tolower(header) %in% c("cpg", "cpg_id", "id_ref"))
    if (length(cpg_column) != 1 || cpg_column != 1) stop("The table of --cell_type_reference needs the CpG names in its first column, named 'cpg'")
    types <- header[-1]
}
types <- gsub("[^A-Za-z0-9_.+-]+", "_", types)
cell_types <- sort(unique(types[!is.na(types)]))
if (length(cell_types) < 2) stop("--cell_type_reference needs at least two purified cell types; found: ", paste(cell_types, collapse = ", "))

parts <- list()
repeat {
    lines <- readLines(connection, n = chunk)
    lines <- lines[nzchar(lines) & !startsWith(lines, "!")]
    if (length(lines) == 0) break
    values <- fread(text = lines, header = FALSE, sep = sep, na.strings = c("", "NA", "null", "NaN"))
    if (ncol(values) != length(types) + 1) stop("The table of --cell_type_reference has rows with ", ncol(values), " instead of ", length(types) + 1, " columns")
    names_here <- sub("_[TB][CO][0-9]+\$", "", as.character(values[[1]]))
    m <- as.matrix(values[, -1])
    if (!is.numeric(m)) stop("--cell_type_reference has values that are not numbers")
    if (any(m < 0 | m > 1, na.rm = TRUE)) stop("--cell_type_reference must hold beta values between 0 and 1")
    part <- vapply(cell_types, function(type) rowMeans(m[, which(types == type), drop = FALSE], na.rm = TRUE), numeric(nrow(m)))
    parts[[length(parts) + 1]] <- data.table(cpg = names_here, matrix(part, nrow = nrow(m), dimnames = list(NULL, cell_types)))
}
close(connection)
if (length(parts) == 0) stop("The table of --cell_type_reference has no rows")
table <- rbindlist(parts)
table <- table[startsWith(cpg, "cg")]
table <- table[complete.cases(table)]
if (nrow(table) == 0) stop("The table of --cell_type_reference has no CpG with a value in every cell type")
# several probes of one CpG
if (anyDuplicated(table[["cpg"]])) table <- table[, lapply(.SD, mean), by = cpg]
table[, (cell_types) := lapply(.SD, round, 4), .SDcols = cell_types]
setorder(table, cpg)

output <- gzfile(paste0(prefix, ".tsv.gz"), "w")
write.table(table, output, sep = "\\t", quote = FALSE, row.names = FALSE)
close(output)
fwrite(data.table(cell_type = cell_types, samples = tabulate(match(types, cell_types), length(cell_types)), cpgs = nrow(table)), paste0(prefix, "_samples.tsv"), sep = "\\t")
