# The arrays of make_fixture.R with CpGs that have few values, as after a probe filter
# without the detection step (test_se_sparse):
#   CpGs 1901-1940  values in 0 to 7 of the 40 arrays: too few for any model
#   CpGs 1941-1960  values in every male array and in 3 of the 20 female arrays: enough
#                   for a model of all arrays, too few for one of the female arrays
#   Rscript make_fixture_sparse.R <this folder>
suppressPackageStartupMessages({ library(SummarizedExperiment); library(HDF5Array) })
out <- commandArgs(TRUE)[1]
set.seed(7)
se <- loadHDF5SummarizedExperiment(file.path(out, "test_se"))
mvalue <- as.matrix(assay(se, "mvalue"))
beta <- as.matrix(assay(se, "beta"))
female <- which(read.delim(file.path(out, "sample_qc.tsv"))$predicted_sex_minfi == "female")
for (i in 1901:1940) mvalue[i, sample(ncol(mvalue), ncol(mvalue) - (i - 1901) %% 8)] <- NA
for (i in 1941:1960) mvalue[i, sample(female, length(female) - 3)] <- NA
beta[is.na(mvalue)] <- NA
saveHDF5SummarizedExperiment(SummarizedExperiment(assays = list(beta = beta, mvalue = mvalue), colData = colData(se), rowData = rowData(se)),
                             dir = file.path(out, "test_se_sparse"), replace = TRUE)
cat("fixture written\n")
