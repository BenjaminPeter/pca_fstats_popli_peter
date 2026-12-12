# Stage test: ADMIXTOOLS 2 on a 5-population random-graph replicate (population labels = .ind column 3).
# extract_f2(maxmiss=1, adjust_pseudohaploid=FALSE, poly_only=FALSE, blocks of 2 Mb = 50 blocks per 100 Mb, the same block size as the PCA methods)
# -> mean f2 matrix and all 15 F4 (three pairings per 4-set), the same statistics as the PCA methods in Fig 4D.
# (the allsnps/f3/minac2 variants of the exploratory graphsim/adm_graph.R are not used in the final figures)
# usage: Rscript at2_graph.R PREFIX OUTDIR
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "at2_common.R"))
a <- commandArgs(TRUE); prefix <- a[1]; out <- a[2]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
pops <- paste0("pop", 1:5); f2dir <- tempfile("f2g")
extract_f2(prefix, f2dir, maxmiss = 1, adjust_pseudohaploid = FALSE, poly_only = FALSE, blgsize = 2e6, verbose = FALSE)   # blgsize >= 100: base pairs
f2 <- read_f2(f2dir, pops = pops, verbose = FALSE)
m <- apply(f2, 1:2, mean); write.csv(data.frame(pop = pops, m[pops, pops], check.names = FALSE), file.path(out, "f2mat_A.csv"), row.names = FALSE)
q4 <- t(combn(pops, 4)); t4 <- do.call(rbind, lapply(seq_len(nrow(q4)), function(i) { x <- q4[i, ]
  rbind(x[c(1, 2, 3, 4)], x[c(1, 3, 2, 4)], x[c(1, 4, 2, 3)]) })); colnames(t4) <- c("pop1", "pop2", "pop3", "pop4")
r <- qpdstat(f2, as.data.frame(t4, stringsAsFactors = FALSE), unique_only = FALSE, verbose = FALSE)
write.csv(r, file.path(out, "f4_A.csv"), row.names = FALSE); unlink(f2dir, recursive = TRUE); cat("ok", out, "\n")
