# Stage test: ADMIXTOOLS 2 on a 5-population random-graph replicate (population labels = .ind column 3).
# extract_f2(maxmiss=1, adjust_pseudohaploid=FALSE, poly_only=FALSE, blocks of 2 Mb = 50 blocks per 100 Mb, the same block size as the PCA methods)
# -> mean f2 matrix for the error comparisons.
# usage: Rscript at2_graph.R PREFIX OUTDIR
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "at2_common.R"))
a <- commandArgs(TRUE); prefix <- a[1]; out <- a[2]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
pops <- paste0("pop", 1:5); f2dir <- tempfile("f2g")
extract_f2(prefix, f2dir, maxmiss = 1, adjust_pseudohaploid = FALSE, poly_only = FALSE, blgsize = 2e6, verbose = FALSE)   # blgsize >= 100: base pairs
f2 <- read_f2(f2dir, pops = pops, verbose = FALSE)
m <- apply(f2, 1:2, mean); write.csv(data.frame(pop = pops, m[pops, pops], check.names = FALSE), file.path(out, "f2mat_A.csv"), row.names = FALSE)
unlink(f2dir, recursive = TRUE); cat("ok", out, "\n")
