# Stage estimate: ADMIXTOOLS 2 F3(X8; X2, X3) on complete data (Fig 2D, second statistic); extract_f2 restricted to pop8, pop2, pop3 (values do not depend on other groups).
# extract_f2(maxmiss=1, adjust_pseudohaploid=FALSE, poly_only=FALSE): the settings under which population-level hcPCA with all PCs
# is claimed to be identical to ADMIXTOOLS 2 (default adjust_pseudohaploid=TRUE infers ploidy from the first 1,000 SNPs and
# treats some diploid individuals as haploid).
# usage: Rscript at2_f3y.R PREFIX MODE(pop|ind) OUT.csv [MAXMEM_MB]
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "at2_common.R"))
a <- commandArgs(TRUE); pref <- a[1]; mode <- a[2]; out <- a[3]; maxmem <- if (length(a) > 3) as.numeric(a[4]) else 8000
ind <- read.table(paste0(pref, ".ind"), stringsAsFactors = FALSE, header = FALSE)
ind$V3 <- if (mode == "pop") sub("_.*$", "", ind$V3) else ind$V3
td <- tempfile("at2y"); dir.create(td); base <- file.path(td, "d")
file.symlink(normalizePath(paste0(pref, ".geno")), paste0(base, ".geno")); file.symlink(normalizePath(paste0(pref, ".snp")), paste0(base, ".snp"))
write.table(ind, paste0(base, ".ind"), quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t")
f2d <- file.path(td, "f2"); pp <- if (mode == "pop") paste0("pop", c(8, 2, 3)) else paste0("pop", c(8, 2, 3), "_1")
extract_f2(base, f2d, pops = pp, maxmiss = 1, adjust_pseudohaploid = FALSE, poly_only = FALSE, maxmem = maxmem, verbose = FALSE)
b <- read_f2(f2d, verbose = FALSE)
res <- data.frame(statistic = "f3(pop8;pop2,pop3)", value = f3(b, pp[1], pp[2], pp[3], verbose = FALSE)$est[1], design = mode)
write.csv(res, out, row.names = FALSE); unlink(td, recursive = TRUE); cat("ok", out, "\n")
