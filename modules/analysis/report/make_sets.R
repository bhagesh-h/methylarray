# Writes sets.entrez.gmt in this folder: the genes of the age CpGs of make_fixture.R, and
# 100 random genes of the chosen probes as a control.
#   Rscript make_sets.R <this folder>
suppressPackageStartupMessages(library(org.Hs.eg.db))
folder <- commandArgs(TRUE)[1]
set.seed(286313)
age <- c("ELOVL2", "FHL2", "KLF14", "OTUD7A", "TRIM59", "CCDC102B", "PENK")
genes <- read.delim(gzfile(file.path(folder, "annotation.tsv.gz")), colClasses = "character", na.strings = "")[["gene"]]
genes <- setdiff(unique(unlist(strsplit(genes[!is.na(genes)], ";"))), age)
entrez <- function(symbols) { ids <- mapIds(org.Hs.eg.db, symbols, "ENTREZID", "SYMBOL"); unname(ids[!is.na(ids)]) }
control <- sample(sort(entrez(genes)), 100)
writeLines(c(paste(c("AGE_BLOOD", "published age CpGs in blood", entrez(age)), collapse = "\t"),
             paste(c("CONTROL", "random genes", control), collapse = "\t")), file.path(folder, "sets.entrez.gmt"))
