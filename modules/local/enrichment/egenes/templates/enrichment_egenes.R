#!/usr/bin/env Rscript
#
# Gene set enrichment of the genes whose expression goes with the methylation of a
# hit (--eqtm), with limma:
#   - GO (goana; org.Hs.eg.db and GO.db, offline)
#   - KEGG (kegga; the pathways are downloaded at run time: if that fails, the
#     reason is recorded and the other collections still run)
#   - every staged GMT file (Entrez IDs; kegga with its sets)
# Genes: a gene with at least one hit among its CpGs in the expression table.
# Background: every gene of the expression table with a tested CpG, not all genes,
# because only these could be found. A gene with many CpGs in the table has more
# chances of a hit. The test accounts for it with Wallenius' distribution, as
# missMethyl does for the CpGs per gene: the chance of a gene comes from a logistic
# regression on the log number of its CpGs. (The trend of limma's own covariate
# option smooths over the rank and misses the few genes with very many CpGs.)
#

prefix <- "${prefix}"
genes_file <- "${genes}"
resolved_file <- "${resolved}"
gmt_files <- strsplit(trimws("${gmts}"), "[[:space:]]+")[[1]]
gmt_files <- gmt_files[nzchar(gmt_files)]

defaults <- list(min_hits = "10", collections = "GO,KEGG")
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
min_hits <- as.integer(opts[["min_hits"]])
collections <- intersect(strsplit(opts[["collections"]], ",")[[1]], c("GO", "KEGG"))

Sys.setenv(HOME = getwd())
suppressPackageStartupMessages({
    library(limma)
    library(org.Hs.eg.db)
    library(data.table)
    library(jsonlite)
})
writeLines(c('"${task.process}":',
    paste0("    limma: ", packageVersion("limma")),
    paste0("    org.Hs.eg.db: ", packageVersion("org.Hs.eg.db")),
    paste0("    GO.db: ", packageVersion("GO.db"))), "versions.yml")

model <- fromJSON(resolved_file, simplifyVector = TRUE)[["model"]]
report <- list(model = model[["name"]], contrasts = list())
empty <- data.table(collection = character(), contrast = character(), set = character(), term = character(),
                    ontology = character(), n = integer(), de = integer(), p_value = numeric(), fdr = numeric())
write_outputs <- function(table, status) {
    report[["status"]] <<- status
    fwrite(table, paste0(prefix, ".tsv"), sep = "\\t", na = "")
    write_json(report, paste0(prefix, "_summary.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
}
genes <- fread(genes_file, colClasses = list(character = c("contrast", "eqtm_gene")))
if (isTRUE(model[["skip_enrichment"]]) || nrow(genes) == 0) {
    write_outputs(empty, if (isTRUE(model[["skip_enrichment"]])) "skipped: skip_enrichment" else "not run: no tested CpG has an expression pair")
    quit(save = "no", status = 0)
}

# Entrez IDs of the gene names: Entrez or Ensembl IDs, symbols, then older symbols.
# A name with several genes (separated by ; or ,) counts for each of them, and a
# name that stands for more than one gene is left out
genes <- genes[, .(gene = trimws(unlist(strsplit(eqtm_gene, "[;,]")))), by = .(contrast, eqtm_gene, cpgs, hits)][nzchar(gene)]
names_all <- unique(genes[["gene"]])
entrez <- setNames(rep(NA_character_, length(names_all)), names_all)
look_up <- function(keytype, from = names(entrez)) {
    open <- is.na(entrez) & from %in% suppressMessages(AnnotationDbi::keys(org.Hs.eg.db, keytype = keytype))
    if (!any(open)) return(invisible(NULL))
    ids <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db, keys = unique(from[open]), column = "ENTREZID", keytype = keytype, multiVals = "list"))
    single <- vapply(ids, function(x) if (length(unique(x)) == 1) as.character(x[1]) else NA_character_, character(1))
    entrez[open] <<- unname(single[from[open]])
}
look_up("ENTREZID")
look_up("ENSEMBL", sub("[.][0-9]+\$", "", names_all))
look_up("SYMBOL")
look_up("ALIAS")
genes[, entrez := unname(entrez[gene])]
report[["gene_names"]] <- length(names_all)
report[["gene_names_without_entrez_id"]] <- sum(is.na(entrez))
genes <- genes[!is.na(entrez), .(cpgs = sum(cpgs), hits = sum(hits)), by = .(contrast, entrez)]

# Gene sets of the GMT files (set name, description, Entrez IDs)
read_gmt <- function(file) {
    lines <- strsplit(readLines(file), "\\t")
    lines <- lines[lengths(lines) > 2]
    rbindlist(lapply(lines, function(x) data.table(gene = x[-(1:2)], set = x[1])))
}
gmts <- setNames(lapply(gmt_files, read_gmt), sub("\\\\.(entrez\\\\.)?gmt\$", "", basename(gmt_files)))

# Wallenius' distribution is computed numerically: smaller P-values are not exact and can be 0
smallest_p <- 1e-10
tables <- list()
for (k in unique(genes[["contrast"]])) {
    g <- genes[contrast == k]
    found <- g[hits > 0, entrez]
    counts <- list(genes_with_a_hit = length(found), genes_tested = nrow(g))
    if (length(found) < min_hits) {
        report[["contrasts"]][[k]] <- c(counts, list(status = sprintf("not run: %d genes with a hit, fewer than %d", length(found), min_hits)))
        next
    }
    # the chance of a gene, when the genes have different numbers of CpGs
    chance <- if (uniqueN(g[["cpgs"]]) > 1 && length(found) < nrow(g)) suppressWarnings(fitted(glm(hits > 0 ~ log(cpgs), family = binomial(), data = g)))
    notes <- character()
    add <- function(collection, test, term, ontology = NULL) {
        result <- tryCatch(suppressMessages(suppressWarnings(test())), error = function(e) {
            notes <<- c(notes, paste0(collection, " not run: ", trimws(conditionMessage(e))))
            NULL
        })
        if (is.null(result) || nrow(result) == 0) return(invisible(NULL))
        tables[[paste(k, collection)]] <<- data.table(collection = collection, contrast = k, set = rownames(result), term = result[[term]],
            ontology = if (is.null(ontology)) NA_character_ else result[[ontology]], n = result[["N"]], de = result[["DE"]],
            p_value = signif(pmax(result[["P.DE"]], smallest_p), 4), fdr = signif(p.adjust(pmax(result[["P.DE"]], smallest_p), "BH"), 4))
    }
    if ("GO" %in% collections) add("GO", function() goana(found, universe = g[["entrez"]], species = "Hs", null.prob = chance), "Term", "Ont")
    if ("KEGG" %in% collections) add("KEGG", function() kegga(found, universe = g[["entrez"]], species = "Hs", null.prob = chance), "Pathway")
    for (name in names(gmts)) {
        sets <- as.data.frame(gmts[[name]])
        add(name, function() kegga(found, universe = g[["entrez"]], gene.pathway = sets, pathway.names = data.frame(id = unique(sets[["set"]]), name = unique(sets[["set"]])),
                                   null.prob = chance), "Pathway")
    }
    report[["contrasts"]][[k]] <- c(counts, list(status = "run", notes = if (length(notes) > 0) notes else NULL))
}
table <- if (length(tables) > 0) rbindlist(tables) else empty
setorder(table, collection, contrast, p_value)
write_outputs(table, "run")
