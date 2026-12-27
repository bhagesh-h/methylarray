# Inputs for the model options sensitivity, stratify_by and dose, from the arrays of
# make_fixture.R: the twelve cell fractions (random), and 'pack_years', which among
# the smokers follows CpGs 21-25 in the direction of the smoking effect and is
# missing for the others.
#   Rscript make_fixture_options.R <this folder>
suppressPackageStartupMessages({ library(SummarizedExperiment); library(HDF5Array) })
out <- commandArgs(TRUE)[1]
set.seed(11)
mvalue <- as.matrix(assay(loadHDF5SummarizedExperiment(file.path(out, "test_se")), "mvalue"))
pheno <- read.delim(file.path(out, "phenotypes.tsv"))
cells <- read.delim(file.path(out, "cell_fractions.tsv"))
types <- c("CD4Tnv", "Baso", "CD4Tmem", "Bmem", "Bnv", "Treg", "CD8Tmem", "CD8Tnv", "Eos", "NK", "Neu", "Mono")
fractions <- matrix(runif(nrow(cells) * 12), ncol = 12, dimnames = list(NULL, paste0("cent12_", types)))
write.table(cbind(cells, round(fractions / rowSums(fractions), 5)), file.path(out, "cell_fractions_12.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
signal <- rowMeans(scale(t(mvalue[21:25, pheno$sample])), na.rm = TRUE)
smokers <- pheno$smoker == "yes"
signal[smokers] <- as.numeric(scale(rowMeans(scale(t(mvalue[21:25, pheno$sample[smokers]])), na.rm = TRUE)))
pheno$pack_years <- ifelse(smokers, round(20 + 6 * signal + rnorm(nrow(pheno), 0, 1.5), 1), NA)
write.table(pheno, file.path(out, "phenotypes_dose.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
