# Supplementary Fig. S2, scenarios A and B. Input, figure prefix, table directory, table prefix.
suppressMessages({library(ggplot2); library(patchwork)})
ARGS <- commandArgs(TRUE); FIN <- ARGS[1]; OUTB <- ARGS[2]; TABD <- ARGS[3]; PFX <- if (length(ARGS) > 3) ARGS[4] else "figS_f4_tests"
data <- read.csv(FIN)
curves <- read.csv(ARGS[5])
make_row <- function(sc) {
x <- data[data$scenario == sc, ]
lab <- c(b_pairwise_hcPCA_9                 = "hcPCA, pairwise, 9 PCs",
         b_pairwise_hcPCA_all               = "hcPCA, pairwise, all PCs",
         g_EM_PPCA9_hcPCA_9               = "hcPCA, EM, 9 PCs",
         e_obscorr_PPCA_9                   = "PPCA, pairwise, 9 PCs",
         f_EM_PPCA9_PPCA_9                  = "PPCA, EM, 9 PCs",
         at2_allsnps                        = "ADMIXTOOLS 2, allsnps = TRUE",
         at2_maxmiss1                       = "ADMIXTOOLS 2, maxmiss = 1")
fam <- c(g_EM_PPCA9_hcPCA_9 = "hcPCA", b_pairwise_hcPCA_9 = "hcPCA", b_pairwise_hcPCA_all = "hcPCA", e_obscorr_PPCA_9 = "PPCA",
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
  data.frame(method = d$method[1], undefined = sum(is.na(d$z)), what = what, k = k, n = n, frac = k / n, lo = c0[1], hi = c0[2]) }))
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

x$label <- as.character(x$label)
x <- x[order(match(x$method, names(lab)), x$mu, x$run), ]
rt$label <- as.character(rt$label)
summ$label <- as.character(summ$label)
list(runs = x, rates = rt, summary = summ, bias = bias, fp = fp, pw = rbind(p05, p01), lab = lab, fam = fam)
}
a <- make_row("A"); b <- make_row("B")
## combined panels A-C: both scenarios in each method row (scenario A above, B below)
lab <- a$lab; fam <- a$fam; SCN <- c(A = "A (50% missing)", B = "B (0\u201390% missing)")
both <- function(key) { d <- rbind(data.frame(a[[key]], sc = "A"), data.frame(b[[key]], sc = "B"))
  d$scenario_lab <- factor(SCN[d$sc], levels = rev(SCN)); d$lab_f <- factor(lab[d$method], levels = rev(lab)); d$fam <- fam[d$method]; d }
x <- both("runs"); bias <- both("bias"); fp <- both("fp"); pw <- both("pw")
pw$mu <- factor(ifelse(grepl("0.05", pw$what), "0.05", "0.01"), levels = c("0.05", "0.01"))
cols <- c("hcPCA" = "#009E73", "PPCA" = "#CC79A7", "classical PCA" = "#E69F00", "ADMIXTOOLS 2" = "#4D4D4D",
          "ADMIXTOOLS 2 (old setting)" = "#B3B3B3")
XL <- c(-12, 12); DG <- position_dodge(width = 0.7)
x$clipped <- x$diff_e4 < XL[1] | x$diff_e4 > XL[2]
cat("points outside panel A range:\n"); print(tapply(x$clipped, list(x$method, x$sc), sum))
th <- theme_bw(base_size = 8) + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())
tg <- theme(plot.tag = element_text(face = "bold", size = 10))
set.seed(as.integer(Sys.getenv("FIG_JITTER_SEED", "1")))   # jitter only (display)
pA <- ggplot(x, aes(diff_e4, lab_f, colour = fam, group = interaction(lab_f, scenario_lab))) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35) +
  geom_point(aes(shape = scenario_lab), position = position_jitterdodge(jitter.height = 0.12, jitter.width = 0, dodge.width = 0.7), size = 0.3, alpha = 0.35) +
  geom_boxplot(aes(linetype = scenario_lab), outlier.shape = NA, fill = NA, width = 0.55, linewidth = 0.3, colour = "black", position = DG) +
  geom_point(data = bias, aes(mean_diff_e4, lab_f, group = scenario_lab), shape = 23, size = 1.3, fill = "white", colour = "black", position = DG, inherit.aes = FALSE) +
  scale_colour_manual(values = cols, guide = "none") + scale_shape_manual(values = c(16, 17), guide = "none") +
  scale_linetype_manual(values = c("solid", "solid"), guide = "none") + coord_cartesian(xlim = XL) +
  labs(x = expression(atop(F[4] * " (missing) \u2212 " * F[4] * " (complete)", "(" * 10^-4 * ")")), y = NULL, tag = "A") + th + tg +
  theme(legend.position = "none")
pB <- ggplot(fp, aes(frac, lab_f, colour = fam, shape = scenario_lab, group = scenario_lab)) +
  geom_vline(xintercept = 2 * pnorm(-2), linetype = "dashed", linewidth = 0.35) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.3, linewidth = 0.4, position = DG) + geom_point(size = 1.3, position = DG) +
  scale_colour_manual(values = cols, guide = "none") +
  scale_shape_manual(name = "Scenario", values = setNames(c(17, 16), rev(SCN)), breaks = SCN, labels = c("A (50%)", "B (0\u201390%)")) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = "False positives\n(\u03bc = 0, |Z| > 2)", y = NULL, tag = "B") + th + tg +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "inside", legend.position.inside = c(0.97, 0.5),
        legend.justification = c(1, 0.5), legend.direction = "vertical", legend.background = element_blank(),
        legend.title = element_text(size = 7), legend.text = element_text(size = 6.5), legend.key.size = unit(0.3, "cm"))
pw$key <- interaction(pw$scenario_lab, pw$mu)
pC <- ggplot(pw, aes(frac, lab_f, colour = fam, group = interaction(mu, scenario_lab))) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.2, linewidth = 0.35, position = position_dodge(width = 0.8)) +
  geom_point(aes(shape = scenario_lab, fill = mu), size = 1.2, stroke = 0.5, position = position_dodge(width = 0.8)) +
  scale_colour_manual(values = cols, guide = "none") +
  scale_shape_manual(name = "Scenario", values = setNames(c(24, 21), rev(SCN)), breaks = SCN, guide = "none") +
  scale_fill_manual(name = expression(mu), values = c("0.05" = "black", "0.01" = "white"),
                    guide = guide_legend(override.aes = list(shape = 21, colour = "black"))) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  labs(x = "Detections\n(Z < \u22122)", y = NULL, tag = "C") + th + tg +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "inside", legend.position.inside = c(0.97, 0.03),
        legend.justification = c(1, 0), legend.direction = "vertical", legend.background = element_blank(),
        legend.title = element_text(size = 7), legend.text = element_text(size = 6.5), legend.key.size = unit(0.3, "cm"))
top <- wrap_plots(list(pA, pB, pC), nrow = 1, widths = c(1.45, 0.78, 0.78))
# The four individuals share one quartet error. The bins are descriptive.
g <- do.call(rbind, lapply(1:4, function(i) {
  v <- b$runs
  id <- paste0("pop", i, "_1")
  data.frame(mu = v$mu, run = v$run, method = v$method, id = id,
             missing = v[[paste0("miss_", id)]], abs_error_e4 = abs(v$diff_e4))
}))
stopifnot(!anyNA(g), all(g$missing >= 0 & g$missing <= 1))
g$bin <- pmin(8L, floor(10 * g$missing))
bins <- aggregate(cbind(missing, abs_error_e4) ~ method + bin, g, mean)
bins$n <- aggregate(id ~ method + bin, g, length)$id
write.csv(g, file.path(TABD, paste0(PFX, "_panelD_individuals.csv")), row.names = FALSE)
write.csv(bins, file.path(TABD, paste0(PFX, "_panelD_bins.csv")), row.names = FALSE)
grp <- c(b_pairwise_hcPCA_9 = "hcPCA", b_pairwise_hcPCA_all = "hcPCA",
         g_EM_PPCA9_hcPCA_9 = "hcPCA", e_obscorr_PPCA_9 = "PPCA",
         f_EM_PPCA9_PPCA_9 = "PPCA", at2_allsnps = "ADMIXTOOLS 2", at2_maxmiss1 = "ADMIXTOOLS 2")
series <- c("Pairwise, 9 PCs", "Pairwise, all PCs", "EM, 9 PCs", "Pairwise, 9 PCs",
            "EM, 9 PCs", "allsnps = TRUE", "maxmiss = 1")
individual <- data.frame(method=bins$method, measure="individual", median_x=bins$missing, mae_e4=bins$abs_error_e4)
allcurves <- rbind(individual, curves[names(individual)])
allcurves$group <- factor(grp[allcurves$method], levels = unique(grp))
allcurves$series <- factor(series[match(allcurves$method, names(grp))], levels = unique(series))
shared <- subset(allcurves, measure == "sites_all4")
pal <- c("Pairwise, 9 PCs" = "#0072B2", "Pairwise, all PCs" = "#D88600", "EM, 9 PCs" = "#009E73",
         "allsnps = TRUE" = "#4D4D4D", "maxmiss = 1" = "#A34F85")
gplot <- ggplot(shared, aes(median_x, mae_e4, colour = series, shape = series)) +
  facet_wrap(~group, nrow = 1) + geom_line(linewidth = 0.45) + geom_point(size = 1.35) +
  scale_colour_manual(values = pal) +
  scale_x_log10(breaks = c(500, 2000, 10000, 40000), labels = c("500","2k","10k","40k")) +
  scale_y_log10(breaks = c(0.5, 1, 2, 5, 10, 20)) +
  labs(x = "SNPs observed in all four individuals (log scale)", y = expression("Mean absolute error"~(10^-4)),
       colour = NULL, shape = NULL, tag = "D") +
  theme_bw(base_size = 8) + theme(panel.grid.minor = element_blank(), legend.position = "bottom",
    legend.key.height = unit(0.28, "cm"), legend.margin = margin(0,0,0,0),
    strip.background = element_blank(), strip.text = element_text(face = "bold"),
    plot.tag = element_text(face = "bold", size = 10))
fig <- (wrap_elements(full = top) / gplot) + plot_layout(heights = c(3.1, 2.05))
ggsave(paste0(OUTB, ".png"), fig, width = 7.26, height = 5.7, dpi = 300)
ggsave(paste0(OUTB, ".pdf"), fig, width = 7.26, height = 5.7, device = cairo_pdf)
save_tables <- function(key, suffix) {
  tbl <- rbind(data.frame(scenario = "A", a[[key]]), data.frame(scenario = "B", b[[key]]))
  write.csv(tbl, file.path(TABD, paste0(PFX, suffix)), row.names = FALSE)
}
save_tables("runs", "_panelA_per_run.csv")
save_tables("rates", "_panelBC_rates.csv")
save_tables("summary", "_summary_by_method.csv")

# Fig. S10: all predictors on the same y scale. Lines join bin means.
allcurves$x <- ifelse(allcurves$measure == "sites_all4",
                      log10(allcurves$median_x), 100 * allcurves$median_x)
allcurves$measure <- factor(allcurves$measure,
    levels=c("individual", "missing_mean", "missing_max", "fraction_all4", "sites_all4"),
    labels=c("Individual\nmissing (%)", "Mean\nmissing (%)", "Maximum\nmissing (%)",
             "Shared\nSNPs (%)", "Shared SNPs\n(log10 count)"))
comparison <- ggplot(allcurves, aes(x, mae_e4, color=series, shape=series)) +
    facet_grid(group ~ measure, scales="free_x") +
    geom_line(linewidth=0.48) + geom_point(size=1.45) +
    scale_y_log10(breaks=c(0.5,1,2,5,10,20)) + scale_x_continuous(n.breaks=4) +
    scale_colour_manual(values=pal) +
    labs(x=NULL, y=expression("Mean absolute error in"~F[4]~(10^-4)), colour=NULL, shape=NULL) +
    theme_bw(base_size=9) +
    theme(panel.grid.minor=element_blank(), strip.background=element_blank(),
          strip.text=element_text(face="bold"), legend.position="bottom",
          legend.key.width=unit(0.38,"cm"), legend.text=element_text(size=8))
ggsave(paste0(ARGS[6], ".pdf"), comparison, width=7.25, height=5.7, device=cairo_pdf)
ggsave(paste0(ARGS[6], ".png"), comparison, width=7.25, height=5.7, dpi=300)
