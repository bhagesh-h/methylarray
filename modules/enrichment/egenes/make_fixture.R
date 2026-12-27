# Builds the simulated test fixture in this folder: the number of CpGs and of hits of
# 603 genes of an expression table, from the genes of ../missmethyl (600 real human
# gene symbols; the first 30 are the planted set of sets.entrez.gmt). The first gene
# has its Ensembl ID, and three names are no genes. CONTROL_A has genes with many CpGs,
# which have a hit only because of that. The numbers are made up.
#   Rscript make_fixture.R <missmethyl folder> <this folder>
suppressPackageStartupMessages({ library(org.Hs.eg.db); library(data.table) })
args <- commandArgs(TRUE)
set.seed(4)
stats <- fread(cmd = paste("gzip -dc", file.path(args[1], "stats.tsv.gz")))[order(pos)]
genes <- unique(stats[["gene"]])
cpgs <- sample(1:4, 600, replace = TRUE)
cpgs[101:130] <- 40L
hits <- rbinom(600, cpgs, 0.02)
hits[1:15] <- 1L
names <- genes
names[1] <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db, genes[1], "ENSEMBL", "SYMBOL"))
fwrite(data.table(contrast = "score", eqtm_gene = c(names, "no_gene_1", "no_gene_2", "no_gene_3"), cpgs = c(cpgs, 1L, 1L, 1L), hits = c(hits, 1L, 0L, 0L)), file.path(args[2], "genes.tsv"), sep = "\t")
fwrite(data.table(contrast = "score", eqtm_gene = genes[1:20], cpgs = 1L, hits = rep(1:0, c(3, 17))), file.path(args[2], "genes_few.tsv"), sep = "\t")
