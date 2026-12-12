# Stage estimate: ADMIXTOOLS 2 on complete data, population-based or individual-based design.
# extract_f2(maxmiss=1, adjust_pseudohaploid=FALSE, poly_only=FALSE): the settings under which population-level hcPCA with all PCs
# is claimed to be identical to ADMIXTOOLS 2 (default adjust_pseudohaploid=TRUE infers ploidy from the first 1,000 SNPs and
# treats some diploid individuals as haploid).
# usage: Rscript at2_complete.R PREFIX MODE(pop|ind) OUT.csv [MAXMEM_MB]
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "at2_common.R"))
a <- commandArgs(TRUE); pref <- a[1]; mode <- a[2]; out <- a[3]; maxmem <- if (length(a) > 3) as.numeric(a[4]) else 8000
ind <- read.table(paste0(pref, ".ind"), stringsAsFactors = FALSE, header = FALSE)
ind$V3 <- if (mode == "pop") sub("_.*$", "", ind$V3) else ind$V3
td <- tempfile("at2c"); dir.create(td); base <- file.path(td, "d")
file.symlink(normalizePath(paste0(pref, ".geno")), paste0(base, ".geno")); file.symlink(normalizePath(paste0(pref, ".snp")), paste0(base, ".snp"))
write.table(ind, paste0(base, ".ind"), quote = FALSE, row.names = FALSE, col.names = FALSE, sep = "\t")
t0 <- Sys.time(); f2d <- file.path(td, "f2")
# ADDED: for the shallow-divergence replicates (split scaling != main) only F2(X1,X2), F3(X2;X1,X3) and F3(X10;X1,X2) are used (merge_divergence),
# so extract_f2 is restricted to the five groups involved (identical values: f2 of a pair does not depend on the other groups; complete data, no SNP filter by group).
msp <- Sys.getenv("AT2_MAIN_SP", "1000"); light <- !grepl(paste0("/sp", msp, "/"), pref, fixed = TRUE)
pp <- if (mode == "pop") c(paste0("pop", 1:4), "pop10") else c(paste0("pop", 1:4, "_1"), "pop10_1")
extract_f2(base, f2d, pops = if (light) pp else NULL, maxmiss = 1, adjust_pseudohaploid = FALSE, poly_only = FALSE, maxmem = maxmem, verbose = FALSE)
b <- read_f2(f2d, verbose = FALSE)
p <- if (mode == "pop") paste0("pop", 1:4) else paste0("pop", 1:4, "_1")
v <- stats_from_blocks(b, p)
f4se <- f4(b, p[1], p[3], p[2], p[4], verbose = FALSE)$se[1]
p10 <- if (mode == "pop") "pop10" else "pop10_1"   # ADDED (Fig 2 revision): F3(X10; X1, X2)
dv <- c(f2(b, p[1], p[2], verbose = FALSE)$est[1], f3(b, p[2], p[1], p[3], verbose = FALSE)$est[1], f3(b, p10, p[1], p[2], verbose = FALSE)$est[1])
res <- rbind(data.frame(statistic = STATS, value = v, se = NA_real_), data.frame(statistic = c("f2(pop1,pop2)", "f3(pop2;pop1,pop3)", "f3(pop10;pop1,pop2)"), value = dv, se = NA_real_))
res$se[res$statistic == "f4(X1,X3;X2,X4)"] <- f4se
res$design <- mode; res$secs <- as.numeric(difftime(Sys.time(), t0, units = "secs")); res$n_blocks <- dim(b)[3]
write.csv(res, out, row.names = FALSE); unlink(td, recursive = TRUE); cat("ok", out, "\n")
