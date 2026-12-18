# ADMIXTOOLS 2 F2(X1, X4) between two individuals with missing data (Fig 3 reference at all PCs).
# Scenario 2 (missing data): per-pair shared SNPs, i.e. extract_f2 on the two individuals with maxmiss=0, so the
# statistic uses exactly the SNPs observed in both; diploid genotypes (adjust_pseudohaploid=FALSE), all SNPs (poly_only=FALSE).
# usage: Rscript at2_f2_missing.R MASKED_PREFIX OUT.csv
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "at2_common.R"))
a <- commandArgs(TRUE); pref <- a[1]; out <- a[2]; tg <- c("pop1_1", "pop4_1")
td <- tempfile("at2f"); dir.create(td)
extract_f2(pref, file.path(td, "f2"), inds = tg, pops = tg, maxmiss = 0, adjust_pseudohaploid = FALSE, poly_only = FALSE, verbose = FALSE)
b <- read_f2(file.path(td, "f2"), verbose = FALSE); v <- f2(b, tg[1], tg[2], verbose = FALSE)$est[1]
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
write.csv(data.frame(statistic = "f2(X1,X4)", value = v), out, row.names = FALSE); unlink(td, recursive = TRUE); cat("ok", out, "\n")
