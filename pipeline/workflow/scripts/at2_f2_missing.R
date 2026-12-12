# Stage test: ADMIXTOOLS 2 F2(X1,X4) on masked individual data (Fig 3 reference at all PCs): extract_f2 on the 4 target individuals, maxmiss=1,
# adjust_pseudohaploid=FALSE, poly_only=FALSE (same settings as the "extract_4ind" row of at2_missing.R). Per-site scale (all SNPs in the data).
# usage: Rscript at2_f2_missing.R MASKED_PREFIX OUT.csv
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "at2_common.R"))
a <- commandArgs(TRUE); pref <- a[1]; out <- a[2]; tg <- c("pop1_1", "pop2_1", "pop3_1", "pop4_1")
td <- tempfile("at2f"); dir.create(td)
extract_f2(pref, file.path(td, "f2"), inds = tg, pops = tg, maxmiss = 1, adjust_pseudohaploid = FALSE, poly_only = FALSE, verbose = FALSE)
b <- read_f2(file.path(td, "f2"), verbose = FALSE); v <- stats_from_blocks(b, tg)
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE); write.csv(data.frame(statistic = STATS, value = v), out, row.names = FALSE); unlink(td, recursive = TRUE); cat("ok", out, "\n")
