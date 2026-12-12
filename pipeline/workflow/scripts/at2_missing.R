# Stage test: ADMIXTOOLS 2 with 50% missing data, individual-based, one replicate.
#  setting maxmiss1_104ind : extract_f2(maxmiss=1) on all individuals, library defaults (adjust_pseudohaploid=TRUE, poly_only="f2"),
#                            fast route = same internal steps as extract_f2, afs subset to the 4 targets before afs_to_f2_blocks
#                            (f2 of a pair depends on other individuals only via SNP filter, polymorphism flag and block lengths, all kept).
#  setting allsnps_4ind    : f4(genotype prefix, allsnps=TRUE): per-statistic SNP sets, no ploidy inference (= adjust_pseudohaploid=FALSE), poly_only=FALSE
#  setting extract_4ind    : extract_f2 on the 4 targets only, maxmiss=1, adjust_pseudohaploid=FALSE, poly_only=FALSE (Table S1 allsites row)
# Output: long CSV (mu, run, setting, statistic, est, se, z, n_all, n_poly, secs).
# usage: Rscript at2_missing.R MASKED_PREFIX MU RUN OUT.csv
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "at2_common.R"))
a <- commandArgs(TRUE); pref <- a[1]; mu <- a[2]; run <- as.integer(a[3]); out <- a[4]
tg <- c("pop1_1", "pop2_1", "pop3_1", "pop4_1"); rows <- list()
add <- function(setting, st, est, se, z, n_all, n_poly, secs) rows[[length(rows) + 1]] <<- data.frame(mu = mu, run = run, setting = setting, statistic = st, est = est, se = se, z = z, n_all = n_all, n_poly = n_poly, secs = secs)
# ---- maxmiss1_104ind
t0 <- Sys.time()
afdat <- admixtools:::anygeno_to_aftable(pref, adjust_pseudohaploid = TRUE, verbose = FALSE)
afdat <- admixtools:::discard_from_aftable(afdat, maxmiss = 1, minmaf = 0, maxmaf = 0.5, minac2 = FALSE, outpop = NULL, transitions = TRUE,
           transversions = TRUE, keepsnps = NULL, auto_only = TRUE, poly_only = FALSE)
afdat$snpfile$poly <- as.logical(admixtools:::cpp_is_polymorphic(afdat$afs))
n_all <- nrow(afdat$afs); n_poly <- sum(afdat$snpfile$poly)
afdat$afs <- afdat$afs[, tg, drop = FALSE]; afdat$counts <- afdat$counts[, tg, drop = FALSE]
arrs <- suppressWarnings(admixtools:::afs_to_f2_blocks(afdat, outdir = NULL, poly_only = "f2", pops1 = tg, pops2 = NULL, outpop = NULL,
           blgsize = 0.05, afprod = FALSE, fst = FALSE, apply_corr = TRUE, verbose = FALSE))
f2b <- if (is.list(arrs) && !is.array(arrs)) arrs$f2 else arrs
v <- stats_from_blocks(f2b, tg); r4 <- f4(f2b, tg[1], tg[2], tg[3], tg[4], verbose = FALSE)
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
for (k in seq_along(STATS)) add("maxmiss1_104ind", STATS[k], v[k], NA, NA, n_all, n_poly, secs)
add("maxmiss1_104ind", "f4(X1,X2;X3,X4)", r4$est, r4$se, r4$z, n_all, n_poly, secs)
# ---- allsnps_4ind
t0 <- Sys.time(); r <- f4(pref, tg[1], tg[2], tg[3], tg[4], allsnps = TRUE, verbose = FALSE)
add("allsnps_4ind", "f4(X1,X2;X3,X4)", r$est, r$se, r$z, if ("n" %in% names(r)) r$n else NA, NA, as.numeric(difftime(Sys.time(), t0, units = "secs")))
t0 <- Sys.time(); r <- f4(pref, tg[1], tg[3], tg[2], tg[4], allsnps = TRUE, verbose = FALSE)
add("allsnps_4ind", "f4(X1,X3;X2,X4)", r$est, r$se, r$z, if ("n" %in% names(r)) r$n else NA, NA, as.numeric(difftime(Sys.time(), t0, units = "secs")))
# ---- extract_4ind
t0 <- Sys.time(); td <- tempfile("at2m"); dir.create(td)
extract_f2(pref, file.path(td, "f2"), inds = tg, pops = tg, maxmiss = 1, adjust_pseudohaploid = FALSE, poly_only = FALSE, verbose = FALSE)
b4 <- read_f2(file.path(td, "f2"), verbose = FALSE); v4 <- stats_from_blocks(b4, tg); r4 <- f4(b4, tg[1], tg[2], tg[3], tg[4], verbose = FALSE)
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
for (k in seq_along(STATS)) add("extract_4ind", STATS[k], v4[k], NA, NA, NA, NA, secs)
add("extract_4ind", "f4(X1,X2;X3,X4)", r4$est, r4$se, r4$z, NA, NA, secs); unlink(td, recursive = TRUE)
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE); write.csv(do.call(rbind, rows), out, row.names = FALSE); cat("ok", out, "\n")
