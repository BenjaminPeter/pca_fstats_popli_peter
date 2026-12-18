# ADMIXTOOLS 2 F4 test with missing data (Fig S2), scenarios A and B, individual-based, one replicate (scenario 2: per-statistic SNPs).
#  setting allsnps_4ind    : f4(genotype prefix, allsnps=TRUE): per-statistic SNP sets, no ploidy inference (= adjust_pseudohaploid=FALSE), poly_only=FALSE
# Output: long CSV (mu, run, setting, statistic, est, se, z, n_all, n_poly, secs).
# usage: Rscript at2_missing.R MASKED_PREFIX MU RUN OUT.csv
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "at2_common.R"))
a <- commandArgs(TRUE); pref <- a[1]; mu <- a[2]; run <- as.integer(a[3]); out <- a[4]
tg <- c("pop1_1", "pop2_1", "pop3_1", "pop4_1"); rows <- list()
add <- function(setting, st, est, se, z, n_all, n_poly, secs) rows[[length(rows) + 1]] <<- data.frame(mu = mu, run = run, setting = setting, statistic = st, est = est, se = se, z = z, n_all = n_all, n_poly = n_poly, secs = secs)
# ---- allsnps_4ind
t0 <- Sys.time(); r <- f4(pref, tg[1], tg[2], tg[3], tg[4], allsnps = TRUE, verbose = FALSE)
add("allsnps_4ind", "f4(X1,X2;X3,X4)", r$est, r$se, r$z, if ("n" %in% names(r)) r$n else NA, NA, as.numeric(difftime(Sys.time(), t0, units = "secs")))
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE); write.csv(do.call(rbind, rows), out, row.names = FALSE); cat("ok", out, "\n")
