# Builds the test data in this folder from the minfi route of -profile test_full
# (72 public EPIC v2 blood arrays, GEO GSE286313), run with --probe_filters none:
# a small part of the probes, already preprocessed, for the association models and
# the steps after them. Nothing is simulated. The probes are
#   - the reference CpGs of the blood cell types (EpiDISH cent12CT.m and centDHSbloodDMC.m),
#   - published age CpGs in ELOVL2, FHL2, KLF14, OTUD7A, TRIM59, CCDC102B and PENK,
#     with every probe within 2 kb, so that there are regions to find,
#   - 60 runs of 12 neighbouring probes,
#   - 40 probes with values in only 5 to 30 arrays,
#   - random probes, up to 9,000 in all.
# minfi_qc.tsv and the three ewastools tables are the unchanged QC tables of the same
# run; samples.tsv comes from make_tables.py and sets.entrez.gmt from make_sets.R.
#   Rscript make_fixture.R <minfi_se> <probe_annotation.tsv.gz> <this folder>
suppressPackageStartupMessages({ library(SummarizedExperiment); library(HDF5Array); library(EpiDISH) })
args <- commandArgs(TRUE)
set.seed(286313)
n_probes <- 9000
data(cent12CT.m, package = "EpiDISH"); data(centDHSbloodDMC.m, package = "EpiDISH")
cells <- union(rownames(cent12CT.m), rownames(centDHSbloodDMC.m))
age <- c("cg16867657", "cg21572722", "cg24724428", "cg06639320", "cg22454769", "cg14361627", "cg04875128", "cg07553761", "cg19283806", "cg16419235")

se <- loadHDF5SummarizedExperiment(args[1])
anno <- read.delim(gzfile(args[2]), colClasses = "character", na.strings = "", check.names = FALSE)
anno <- anno[anno[["probe_id"]] %in% rownames(se), ]
pos <- as.numeric(anno[["pos"]])
autosomal <- !is.na(pos) & !anno[["chr"]] %in% c("chrX", "chrY", "chrM") & startsWith(anno[["probe_id"]], "cg")
is_one_of <- function(ids) anno[["cpg_id"]] %in% ids | anno[["epicv1_id"]] %in% ids | anno[["hm450_id"]] %in% ids

age_row <- which(anno[["cpg_id"]] %in% age)
near_age <- unique(unlist(lapply(age_row, function(i) which(anno[["chr"]] == anno[["chr"]][i] & abs(pos - pos[i]) <= 2000))))
sorted <- order(anno[["chr"]], pos)
sorted <- sorted[autosomal[sorted]]
runs <- unlist(lapply(sample(length(sorted) - 12, 60), function(start) sorted[start + 0:11]))
measured <- rowSums(!is.na(as.matrix(assay(se, "beta"))))[anno[["probe_id"]]]
sparse <- sample(which(autosomal & measured >= 5 & measured <= 30), 40)
chosen <- unique(c(which(is_one_of(cells)), near_age, runs, sparse))
chosen <- c(chosen, sample(setdiff(which(autosomal), chosen), n_probes - length(chosen)))
probes <- anno[["probe_id"]][chosen]

small <- se[rownames(se) %in% probes, ]
# Rounded to multiples of 1/4096: precise enough, and the files stay small
names_kept <- c("beta", "beta_unmasked", "detp")
assays(small) <- lapply(setNames(names_kept, names_kept), function(name) round(as.matrix(assay(small, name)) * 4096) / 4096)
setHDF5DumpCompressionLevel(9L)
saveHDF5SummarizedExperiment(small, dir = file.path(args[3], "test_se"), replace = TRUE, level = 9L)
con <- gzfile(file.path(args[3], "annotation.tsv.gz"), "w")
write.table(anno[anno[["probe_id"]] %in% probes, ], con, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
close(con)
cat(nrow(small), "probes,", ncol(small), "arrays;", length(age_row), "age probes,", length(sparse), "sparse probes\n")
