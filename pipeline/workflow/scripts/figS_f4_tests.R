# Supplementary F4 tests (individual-based F4(X1,X2;X3,X4) with missing data; scenario A or B), derived from fig4.R without classical-PCA EM.
# usage: Rscript figS_f4_tests.R INPUT.csv OUT_PREFIX TABLE_DIR [TABLE_PREFIX]
# Stage figures (final script ported from revision/figs/fig4_tests/make_fig4.R; inputs/outputs parametrized, literals replaced by pipeline values).
# usage: Rscript <this> FIG4_INPUT.csv OUT_PREFIX TABLES_DIR
# New Fig 4: individual-based F4(X1,X2;X3,X4) (pop1_1, pop2_1; pop3_1, pop4_1) with 50% missing genotypes, 10-population model,
# 104 individuals, 100 runs per migration rate (mu = 0, 0.01, 0.05).
# Inputs (read-only):
#   revision/manuscript_scope/rerun_missing/per_replicate_merged.csv  (round 3; f4_jk = jackknife point estimate, se, z,
#        ref = complete-data hcPCA with all PCs (= ADMIXTOOLS 2) on the same run; 50 x 2 Mb blocks)
#   revision/figs/fig4_tests/at2_allsnps_per_run.csv  (ADMIXTOOLS 2.0.10 f4() on genotypes, allsnps=TRUE, no ploidy inference
#        (= adjust_pseudohaploid=FALSE), 50 x 2 Mb blocks; produced by at2_allsnps/at2_allsnps_run.R)
#   revision/figs/fig4_tests/at2_maxmiss1_per_run.csv  (ADMIXTOOLS 2.0.10, original pipeline setting: extract_f2 maxmiss=1 over all
#        104 individuals, default adjust_pseudohaploid=TRUE and poly_only="f2"; equals the stored pipeline values for runs 1-20
#        to <= 1e-16; produced by at2_maxmiss1/at2_maxmiss1_run.R)
# A: F4 with missing data minus F4 from complete data, per run (x 1e-4), all 300 runs for every method.
# B: fraction |Z| > 2 at mu = 0.  C: fraction Z < -2 at mu = 0.05 and 0.01. Error bars: exact (Clopper-Pearson) 95% CI.
suppressMessages({library(ggplot2); library(patchwork)})
ARGS <- commandArgs(TRUE); FIN <- ARGS[1]; OUTB <- ARGS[2]; TABD <- ARGS[3]; PFX <- if (length(ARGS) > 3) ARGS[4] else "figS_f4_tests"; EM_MAX <- if (length(ARGS) > 4) ARGS[5] else "100"   # tables/fig4_input.csv, output prefix, tables dir
x <- read.csv(FIN)
lab <- c(b_pairwise_hcPCA_9                 = "hcPCA, pairwise, 9 PCs",
         b_pairwise_hcPCA_all               = "hcPCA, pairwise, all PCs",
         e_obscorr_PPCA_9                   = "PPCA, 9 PCs\nobserved-site corrected",
         f_EM_PPCA9_PPCA_9                  = paste0("PPCA, 9 PCs\nEM imputation (\u2264 ", EM_MAX, " iterations)"),
         at2_allsnps                        = "ADMIXTOOLS 2, allsnps = TRUE",
         at2_maxmiss1                       = "ADMIXTOOLS 2, maxmiss = 1")
fam <- c(b_pairwise_hcPCA_9 = "hcPCA", b_pairwise_hcPCA_all = "hcPCA", e_obscorr_PPCA_9 = "PPCA",
         f_EM_PPCA9_PPCA_9 = "PPCA",
         at2_allsnps = "ADMIXTOOLS 2", at2_maxmiss1 = "ADMIXTOOLS 2 (old setting)")
x <- x[x$method %in% names(lab), ]   # classical PCA with EM imputation not shown
stopifnot(all(names(lab) %in% x$method), !anyDuplicated(x[, c("mu", "run", "method")]), length(unique(table(x$method))) == 1)
x$diff_e4 <- (x$f4_jk - x$ref) * 1e4
x$label <- factor(lab[x$method], levels = rev(lab)); x$family <- fam[x$method]
print(table(x$method, x$mu))

## summaries
ci <- function(k, n) { b <- binom.test(k, n); c(b$conf.int[1], b$conf.int[2]) }
rate <- function(sub, cond, what) do.call(rbind, lapply(split(sub, sub$method), function(d) {
  k <- sum(cond(d$z), na.rm = TRUE); n <- nrow(d); c0 <- ci(k, n)   # NaN z (zero SE in tiny data) counts as no detection
  data.frame(method = d$method[1], what = what, k = k, n = n, frac = k / n, lo = c0[1], hi = c0[2]) }))
fp  <- rate(x[x$mu == 0, ],    function(z) abs(z) > 2, "mu = 0: |Z| > 2")
p05 <- rate(x[x$mu == 0.05, ], function(z) z < -2,     "mu = 0.05: Z < -2")
p01 <- rate(x[x$mu == 0.01, ], function(z) z < -2,     "mu = 0.01: Z < -2")
rt <- rbind(fp, p05, p01); rt$label <- factor(lab[rt$method], levels = rev(lab)); rt$family <- fam[rt$method]
bias <- do.call(rbind, lapply(split(x, x$method), function(d) data.frame(method = d$method[1], n = nrow(d),
  mean_diff_e4 = mean(d$diff_e4), se_mean_diff_e4 = sd(d$diff_e4) / sqrt(nrow(d)), sd_diff_e4 = sd(d$diff_e4),
  median_se_e4 = median(d$se) * 1e4)))
bias$label <- factor(lab[bias$method], levels = rev(lab)); bias$family <- fam[bias$method]
summ <- merge(bias, reshape(rt[, c("method", "what", "k", "n")], idvar = "method", timevar = "what", direction = "wide"), by = "method")
summ <- summ[order(match(summ$method, names(lab))), ]
print(summ[, setdiff(names(summ), c("label", "family"))], digits = 3)

## plot
cols <- c("hcPCA" = "#009E73", "PPCA" = "#CC79A7", "classical PCA" = "#E69F00", "ADMIXTOOLS 2" = "#4D4D4D",
          "ADMIXTOOLS 2 (old setting)" = "#B3B3B3")
XL <- c(-12, 12)
x$clipped <- x$diff_e4 < XL[1] | x$diff_e4 > XL[2]
cat("points outside panel A range:\n"); print(tapply(x$clipped, x$method, sum))
th <- theme_bw(base_size = 8) + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), legend.position = "none")
set.seed(as.integer(Sys.getenv("FIG_JITTER_SEED", "1")))   # jitter only (display)
pA <- ggplot(x, aes(diff_e4, label, colour = family)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35) +
  geom_jitter(height = 0.18, width = 0, size = 0.25, alpha = 0.35) +
  geom_boxplot(outlier.shape = NA, fill = NA, width = 0.55, linewidth = 0.35, colour = "black") +
  geom_point(data = bias, aes(mean_diff_e4, label), shape = 23, size = 1.6, fill = "white", colour = "black", inherit.aes = FALSE) +
  scale_colour_manual(values = cols) + coord_cartesian(xlim = XL) +
  labs(x = expression(atop(F[4] * " (missing) \u2212 " * F[4] * " (complete)", "(" * 10^-4 * ")")), y = NULL) + th
pB <- ggplot(fp, aes(frac, factor(lab[method], levels = rev(lab)), colour = fam[method])) +
  geom_vline(xintercept = 2 * pnorm(-2), linetype = "dashed", linewidth = 0.35) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.3, linewidth = 0.4) + geom_point(size = 1.3) +
  scale_colour_manual(values = cols) + scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = "False positives\n(\u03bc = 0, |Z| > 2)", y = NULL) + th +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
pw <- rbind(p05, p01); pw$mu <- factor(ifelse(grepl("0.05", pw$what), "0.05", "0.01"), levels = c("0.05", "0.01"))
pC <- ggplot(pw, aes(frac, factor(lab[method], levels = rev(lab)), colour = fam[method], shape = mu)) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.25, linewidth = 0.4, position = position_dodge(width = 0.55)) +
  geom_point(size = 1.3, fill = "white", position = position_dodge(width = 0.55)) +
  scale_colour_manual(values = cols, guide = "none") + scale_shape_manual(name = expression(mu), values = c("0.05" = 16, "0.01" = 21)) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = "Detections\n(Z < \u22122)", y = NULL) + th +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
        legend.key.size = unit(0.3, "cm"))
fig <- (pA | pB | pC) + plot_layout(widths = c(1.4, 0.75, 0.75)) + plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 10))
ggsave(paste0(OUTB, ".png"), fig, width = 7.26, height = 3.3, dpi = 300)
ggsave(paste0(OUTB, ".pdf"), fig, width = 7.26, height = 3.3, device = cairo_pdf)
x$label <- as.character(x$label)
write.csv(x[order(match(x$method, names(lab)), x$mu, x$run), ], file.path(TABD, paste0(PFX, "_panelA_per_run.csv")), row.names = FALSE)
rt$label <- as.character(rt$label); write.csv(rt, file.path(TABD, paste0(PFX, "_panelBC_rates.csv")), row.names = FALSE)
summ$label <- as.character(summ$label); write.csv(summ, file.path(TABD, paste0(PFX, "_summary_by_method.csv")), row.names = FALSE)
cat("done\n")
