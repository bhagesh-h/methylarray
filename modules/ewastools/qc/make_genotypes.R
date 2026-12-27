# VCF file for the comparison with external genotypes: the individuals BeCOME and
# CALERIE have the genotypes of the two public arrays of samples.tsv (GEO GSE286313),
# with one genotype changed and one missing in each; random1 to random4 are simulated.
# The IDs are rs numbers, or missing for the first five SNPs, which are then found by
# their hg38 position; three SNPs have REF and ALT in the other order, as PLINK can
# write them; two variants are not on the array.
#   Rscript make_genotypes.R <this folder> <folder with the IDAT files> <EPICv2.hg38.snp.tsv.gz>
# needs the packages ewastools and data.table
suppressPackageStartupMessages({ library(ewastools); library(data.table) })
a <- commandArgs(TRUE)
set.seed(7)
samples <- read.delim(file.path(a[1], "samples.tsv"))[c(1, 3), ]
raw <- correct_dye_bias(mask(detectionP(read_idats(file.path(a[2], samples$idat_prefix), quiet = TRUE)), 0.01))
probes <- raw$manifest[probe_type == "rs"]
beta <- beta_values(raw)[probes$index, ]
calls <- ifelse(beta < 0.2, 0, ifelse(beta > 0.8, 2, 1))
sites <- fread(text = readLines(gzfile(a[3])), na.strings = "NA", colClasses = "character")[grepl("^rs", Probe_ID) & ALT != "." & !chrm %in% c("chrX", "chrY")]
sites[, `:=`(REF = sub(".*[.](.)>.", "\\1", rs), ALT = sub(".*>", "", rs), rs = sub("_.*", "", Probe_ID))]
sites <- unique(sites, by = "rs")[rs %in% sub("_.*", "", probes$probe_id)]
dosage <- calls[match(sites$rs, sub("_.*", "", probes$probe_id)), ]
flip <- sites$U == "ALT"
dosage[flip, ] <- 2 - dosage[flip, ]
dosage[10, 1] <- (dosage[10, 1] + 1) %% 3
dosage[11, 2] <- (dosage[11, 2] + 1) %% 3
dosage[12, 1] <- NA
dosage[13, 2] <- NA
dosage <- cbind(dosage, matrix(rbinom(4 * nrow(sites), 2, 0.4), ncol = 4))
swapped <- 14:16
dosage[swapped, ] <- 2 - dosage[swapped, ]
gt <- matrix(ifelse(is.na(dosage), "./.", c("0/0", "0|1", "1/1")[dosage + 1]), nrow = nrow(dosage))
alt <- sites$ALT
rows <- data.table(chrom = sites$chrm, pos = as.integer(sites$end), id = ifelse(seq_len(nrow(sites)) <= 5, ".", sites$rs),
                   ref = ifelse(seq_len(nrow(sites)) %in% swapped, alt, sites$REF), alt = ifelse(seq_len(nrow(sites)) %in% swapped, sites$REF, alt),
                   qual = ".", filter = "PASS", info = ".", format = "GT:DP", matrix(paste0(gt, ":30"), nrow = nrow(gt)))
other <- rows[c(6, 7)][, `:=`(pos = pos + 500L, id = c("rs1", "."))]
rows <- rbind(rows, other)[order(as.integer(sub("chr", "", chrom)), pos)]
con <- gzfile(file.path(a[1], "genotypes.vcf.gz"), "w")
writeLines(c("##fileformat=VCFv4.2", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
             paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "BeCOME", "CALERIE", paste0("random", 1:4)), collapse = "\t"),
             do.call(paste, c(rows, sep = "\t"))), con)
close(con)
