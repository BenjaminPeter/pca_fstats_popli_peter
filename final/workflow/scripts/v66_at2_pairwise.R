# ADMIXTOOLS 2 F2 on PAIRWISE-COMPLETE site sets.
# admixtools::extract_f2's minac2 option is a global filter (a SNP is dropped when ANY population has allele count < 2),
# so for a panel with many groups it does not give per-pair site sets. Here we take ADMIXTOOLS 2's own allele table
# (anygeno_to_aftable, with its pseudo-haploid handling and allele counts) and apply ADMIXTOOLS 2's unbiased estimator
#   f2(A,B) = mean over S_AB of [ (pA-pB)^2 - pA(1-pA)/(nA-1) - pB(1-pB)/(nB-1) ],
# where S_AB = SNPs with at least 2 observed alleles in BOTH A and B (pairwise complete).
# usage: Rscript v66_at2_pairwise.R PANELDIR PANEL OUTDIR
suppressMessages({library(admixtools); library(dplyr)})
a <- commandArgs(TRUE); pdir <- a[1]; panel <- a[2]; od <- a[3]; dir.create(od, showWarnings = FALSE, recursive = TRUE)
pref <- file.path(pdir, panel)
ind <- read.table(paste0(pref, ".ind"), col.names = c("iid", "sex", "pop"), stringsAsFactors = FALSE)
pops <- sort(unique(ind$pop))
afdat <- admixtools:::anygeno_to_aftable(pref, pops = pops, format = "eigenstrat", adjust_pseudohaploid = TRUE, verbose = FALSE)
snp <- afdat$snpfile; afs <- afdat$afs; cnt <- afdat$counts
auto <- snp$CHR %in% as.character(1:22) | snp$CHR %in% 1:22
afs <- afs[auto, , drop = FALSE]; cnt <- cnt[auto, , drop = FALSE]
ok <- cnt >= 2                                  # at least two observed alleles in that population
p <- ifelse(ok, afs, 0); p[is.na(p)] <- 0
hc <- ifelse(ok, p * (1 - p) / pmax(cnt - 1, 1), 0)
O <- ok * 1.0; B <- (p^2 - hc) * O; Pm <- p * O
N <- crossprod(O); SB <- crossprod(B, O); CR <- crossprod(Pm)
F2 <- (SB + t(SB) - 2 * CR) / N
dimnames(F2) <- list(colnames(afs), colnames(afs)); dimnames(N) <- dimnames(F2)
ij <- which(upper.tri(F2), arr.ind = TRUE)
out <- data.frame(pop1 = colnames(afs)[ij[, 1]], pop2 = colnames(afs)[ij[, 2]], at2_f2 = F2[ij], n_snps = N[ij])
write.csv(out, file.path(od, paste0(panel, "_at2pw_f2.csv")), row.names = FALSE)
cat(panel, ncol(afs), "pops", nrow(afs), "autosomal SNPs; median pairwise SNPs", median(out$n_snps), "\n")
