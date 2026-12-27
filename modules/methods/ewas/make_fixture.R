# Simulated association statistics of one model with two preprocessing methods, for the
# tests of METHODS_EWAS: 2,000 CpGs in minfi, the first 100 absent with sesame. CpGs 101
# to 150 are hits with both, 151 to 160 with minfi only and 161 to 165 with both but in
# opposite directions.
set.seed(3)
n <- 2000
cpg <- sprintf("cg%05d", seq_len(n))
z <- rnorm(n)
make <- function(method) {
    # no chance hits: the other CpGs stay below |t| = 2.5
    t <- pmin(pmax(0.95 * z + rnorm(n, sd = 0.3), -2.5), 2.5)
    t[101:150] <- 9
    t[151:160] <- if (method == "minfi") 8 else 1
    t[161:165] <- if (method == "minfi") 8 else -8
    p <- 2 * pnorm(-abs(t))
    x <- data.frame(cpg_id = cpg, chr = "chr1", pos = seq_len(n), gene = "", gene_group = "", cgi_relation = "", contrast = "score", logfc_m = round(t / 20, 5), se_m = 0.05,
                    delta_beta = round(t / 200, 6), t = round(t, 5), p_value = signif(p, 5), fdr = signif(p.adjust(p, "BH"), 5), p_bacon = signif(p, 5), fdr_bacon = signif(p.adjust(p, "BH"), 5), mean_beta = 0.5, n = 40)
    if (method == "sesame") x <- x[-(1:100), ]
    dir.create(method, showWarnings = FALSE)
    con <- gzfile(file.path(method, "ewas_score_stats.tsv.gz"), "w")
    write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE)
    close(con)
}
make("minfi")
make("sesame")
