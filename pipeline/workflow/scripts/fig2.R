# Stage figures (final script ported from revision/figs/fig2_design/make_fig2.R; inputs/outputs parametrized, literals replaced by pipeline values).
# usage: Rscript <this> PANELB_CSV PANELCD_DIR OUT_PREFIX
# Fig 2 (revised): A graph (population labels X_i), B hcPCA biplots (PC1-PC2, PC3-PC4), C individual-level 1D plots for hcPCA (q = 9),
# D RMSE of F3(X10; X1, X2) against the time of the X10 admixture event (sp x 0.2 = 10, 40, 100, 200 generations).
# A: admixture graph drawn from the model parameters in simulations/slendr_sim.R and Snakefile
#    (st_array = 1, 2, 5, 5.5; mgen_array = 1.5, 0.4, 0.1, 2.4, 0.2; madm_array = 0.8, 0.5, 0.4, 0.6, 0.6;
#     migration X3 -> X2 at 0.5; all times x sp generations, sp = 1000 for the main simulations).
# D: RMSE under the time scalings sp = 50, 200, 500, 1000 (q = 9; fig2_panelB_rmse_ci.csv, stat f3x); the X10 admixture time is 0.2 x sp generations.
# B, C: fig2_pcs_all_methods.csv / fig2_pct_all_methods.csv written by est_complete.py --fig2 (mu = 0.05, run 1).
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
ARGS <- commandArgs(TRUE); FB <- ARGS[1]; FP <- ARGS[2]; OUTB <- ARGS[3]   # FB: fig2_panelB_rmse_ci.csv; FP: dir with fig2_ppca_*.csv
th <- theme_bw(base_size = 8) + theme(panel.grid.minor = element_blank())
popcol <- c(X1 = "#CC6677", X2 = "#DDCC77", X3 = "#117733", X4 = "#332288", X5 = "#88CCEE",
            X6 = "#888888", X7 = "#44AA99", X8 = "#999933", X9 = "#882255", X10 = "#000000")
mig_col <- "#C0392B"

## ---- model (times in units of sp generations) ----
xpos <- c(X1 = 1, X10 = 2, X2 = 3, X9 = 4, X8 = 5, X3 = 6, X7 = 7, X4 = 8, X6 = 9, X5 = 10)
splits <- data.frame(child = c("X1", "X4", "X3", "X2"), parent = c("X5", "X1", "X4", "X1"), t = c(5.5, 5.0, 2.0, 1.0))
adm <- data.frame(pop = c("X6", "X7", "X8", "X9", "X10"), parent = c("X4", "X3", "X2", "X1", "X1"),
                  donor = c("X5", "X4", "X3", "X4", "X2"), t = c(1.5, 0.4, 0.1, 2.4, 0.2),
                  d = 1 - c(0.8, 0.5, 0.4, 0.6, 0.6))           # donor share = gene_flow rate = 1 - madm
mig <- data.frame(from = "X3", to = "X2", t = 0.5)
origin <- c(setNames(splits$t, splits$child), setNames(adm$t, adm$pop), X5 = 5.5)

graph_parts <- function(sp) {
  s <- sp
  vert <- data.frame(pop = names(xpos), x = xpos, y = 0, yend = origin[names(xpos)] * s)
  hor  <- data.frame(x = xpos[splits$child], xend = xpos[splits$parent], y = splits$t * s)
  root <- data.frame(x = mean(xpos[c("X1", "X5")]), y = 5.5 * s, yend = 5.5 * s * 1.06)
  admx <- rbind(data.frame(pop = adm$pop, x = xpos[adm$pop], xend = xpos[adm$parent], y = adm$t * s, share = 1 - adm$d),
                data.frame(pop = adm$pop, x = xpos[adm$pop], xend = xpos[adm$donor],  y = adm$t * s, share = adm$d))
  m <- data.frame(x = xpos[mig$from], xend = xpos[mig$to], y = mig$t * s)
  list(vert = vert, hor = hor, root = root, adm = admx, mig = m) }

draw_graph <- function(g, labels = TRUE, lw = 0.6) {
  p <- ggplot() +
    geom_segment(data = g$adm, aes(x, y, xend = xend, yend = y), linetype = "22", linewidth = lw * 0.7, colour = "grey35") +
    geom_segment(data = g$vert, aes(x, y, xend = x, yend = yend), linewidth = lw, lineend = "square") +
    geom_segment(data = g$hor,  aes(x, y, xend = xend, yend = y), linewidth = lw, lineend = "square") +
    geom_segment(data = g$root, aes(x, y, xend = x, yend = yend), linewidth = lw) +
    geom_segment(data = g$mig, aes(x, y, xend = xend, yend = y), colour = mig_col, linewidth = lw,
                 arrow = arrow(length = unit(1.3, "mm"), type = "closed"))
  if (labels) p <- p +
    geom_text(data = transform(g$adm, xm = x + 0.5 * sign(xend - x)), aes(xm, y, label = sprintf("%.1f", share)),
              vjust = -0.45, size = 1.9, colour = "grey25") +
    geom_point(data = g$vert, aes(x, 0, colour = pop), size = 2, show.legend = FALSE) +
    geom_text(data = g$vert, aes(x, 0, label = sub("^X([0-9]+)$", "X[\\1]", pop)), vjust = 2.1, size = 2.6, parse = TRUE) +
    geom_text(data = g$mig, aes((x + xend) / 2, y, label = "mu"), parse = TRUE, vjust = -0.5, size = 2.6, colour = mig_col) +
    scale_colour_manual(values = popcol)
  p }

## A: main model, sp = 1000, square-root time axis
gA <- graph_parts(1000)
ev <- sort(unique(c(0, origin * 1000)))
pA <- draw_graph(gA) +
  scale_y_sqrt(breaks = setdiff(ev, 500), expand = expansion(mult = c(0, 0.02))) +
  scale_x_continuous(expand = expansion(add = 0.5)) +
  coord_cartesian(clip = "off") + labs(x = NULL, y = "generations ago") + th +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid = element_blank(),
        panel.border = element_blank(), axis.line.y = element_line(linewidth = 0.3),
        axis.text.y = element_text(size = 6), plot.margin = margin(5, 5, 24, 5))

## D: accuracy under the time scalings x0.05, 0.2, 0.5, 1 (sp = 50, 200, 500, 1000); F3(X10; X1, X2), RMSE as % of |true value|, q = 9
mcol <- c("ADMIXTOOLS 2" = "#4D4D4D", "Classical PCA" = "#E69F00", "PPCA" = "#CC79A7", "hcPCA" = "#009E73")
El <- read.csv(FB); El <- El[El$stat %in% c("f3x", "f3y"), ]
El$stat <- factor(El$stat, levels = c("f3x", "f3y"), labels = c("F[3](X[10] * \";\" * X[1] * \",\" * X[2])", "F[3](X[8] * \";\" * X[2] * \",\" * X[3])"))
El$method <- factor(sub("^classical PCA", "Classical PCA", El$method), levels = names(mcol))
El$design <- factor(El$design, levels = c("individual-based", "population-based"))
El$adm_time <- ifelse(El$stat == levels(El$stat)[1], El$sp * 0.2, El$sp * 0.1)   # generations before sampling of the admixture event: X10 (mgenJ = 0.2 x sp), X8 (mgenH = 0.1 x sp)
stopifnot(all(El$adm_time[El$stat == levels(El$stat)[1]] %in% c(10, 40, 100, 200)), all(El$adm_time[El$stat == levels(El$stat)[2]] %in% c(5, 20, 50, 100)))
dg <- position_dodge(width = 0.04)
mkD <- function(st, brk, xl, tag = NULL, top = TRUE) {
  d <- droplevels(El[El$stat == st, ]); tr <- unique(d[d$method == d$method[1], c("stat", "design", "adm_time", "truth_mean")])
  ggplot(d, aes(adm_time, est_mean, colour = method)) +
    geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
    geom_line(data = tr, aes(adm_time, truth_mean), inherit.aes = FALSE, colour = "black", linetype = "dashed", linewidth = 0.4) +
    geom_errorbar(aes(ymin = est_lo, ymax = est_hi), width = 0, linewidth = 0.4, position = dg) +
    geom_point(size = 0.9, position = dg) +
    facet_grid(stat ~ design, scales = "free_y", labeller = labeller(stat = label_parsed)) +
    scale_x_log10(breaks = brk, expand = expansion(mult = 0.08)) +
    scale_colour_manual(values = mcol, name = NULL) +
    labs(x = xl, y = expression("estimated " * F[3]), tag = tag) + th +
    theme(strip.background = element_blank(), strip.text = element_text(size = 7), legend.position = "none",
          strip.text.x = if (top) element_text(size = 7) else element_blank())
}
pD1 <- mkD(levels(El$stat)[1], c(10, 40, 100, 200), "time of X10 admixture (generations ago)", tag = "D")
pD2 <- mkD(levels(El$stat)[2], c(5, 20, 50, 100), "time of X8 admixture (generations ago)", top = FALSE)
pD <- pD1 / pD2 + plot_layout(guides = "collect") & theme(legend.position = "bottom", legend.key.size = unit(7, "pt"), legend.text = element_text(size = 6.5))
pD <- pD & guides(colour = guide_legend(nrow = 1))

## B, C: coordinates on the first 9 PCs (mu = 0.05, run 1; 104 individuals)
long <- read.csv(file.path(FP, "fig2_pcs_all_methods.csv")); pc <- read.csv(file.path(FP, "fig2_pct_all_methods.csv"))
long$pop <- factor(long$pop, levels = paste0("X", 1:10))
long$method <- factor(long$method, levels = c("Classical PCA", "PPCA", "hcPCA")); pc$method <- factor(pc$method, levels = levels(long$method))
long$PCl <- factor(paste0("PC", long$PC), levels = paste0("PC", 1:9)); pc$PCl <- factor(paste0("PC", pc$PC), levels = paste0("PC", 1:9))
pc$txt <- ifelse(pc$method == "Classical PCA", sprintf("%.1f%%", pc$fst_contrib_pct), sprintf("%.2f%% | %.1f%%", pc$fst_contrib_pct, pc$pct))
set.seed(as.integer(Sys.getenv("FIG_JITTER_SEED", "1")))   # jitter only (display)
longC <- droplevels(long[long$method == "hcPCA", ]); pcC <- droplevels(pc[pc$method == "hcPCA", ])
pC <- ggplot(longC, aes(value, 0, colour = pop)) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_jitter(width = 0, height = 0.3, size = 0.4) +
  geom_text(data = pcC, aes(x = -Inf, y = 0.5, label = txt), inherit.aes = FALSE, hjust = -0.1, vjust = 1.1, size = 1.9, colour = "grey30") +
  facet_grid(PCl ~ method, scales = "free_x", switch = "y") +
  scale_y_continuous(limits = c(-0.5, 0.5)) + scale_colour_manual(values = popcol, name = "Population") +
  labs(x = "position on PC", y = NULL, tag = "C") + th +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid = element_blank(),
        strip.text.y.left = element_text(angle = 0, size = 6), strip.text.x = element_text(size = 7, face = "bold"), strip.placement = "outside",
        strip.background = element_blank(), panel.spacing.y = unit(1, "pt"), legend.position = "none")

h <- long[long$method == "hcPCA", ]; hp <- pc[pc$method == "hcPCA", ]
wide <- reshape(h[, c("ind", "pop", "PC", "value")], idvar = c("ind", "pop"), timevar = "PC", direction = "wide")
lim <- range(c(wide$value.1, wide$value.2, wide$value.3, wide$value.4)) * 1.05
lab <- sprintf("PC%d (%.2f%% | %.1f%%)", hp$PC, hp$fst_contrib_pct, hp$pct)
fstq <- hp$fst_q[1]
bip <- function(a, b, tag = NULL) ggplot(wide, aes(.data[[paste0("value.", a)]], .data[[paste0("value.", b)]], colour = pop)) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) + geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_point(size = 0.9) + coord_fixed(xlim = lim, ylim = lim) + scale_x_continuous(breaks = c(-0.2, 0, 0.2)) + scale_y_continuous(breaks = c(-0.2, 0, 0.2)) +
  scale_colour_manual(values = popcol, drop = FALSE, name = NULL) + labs(x = lab[a], y = lab[b], tag = tag) + th +
  theme(legend.key.size = unit(6, "pt"), legend.text = element_text(size = 6)) + guides(colour = guide_legend(ncol = 2, override.aes = list(size = 1.5)))
pB <- (bip(1, 2, "B") + labs(subtitle = bquote("hcPCA;" ~ F[ST] ~ "(all PCs)" == .(sprintf("%.3f", fstq)))) +
         theme(plot.subtitle = element_text(size = 7, hjust = 0.5, margin = margin(0, 0, 1, 0)))) / bip(3, 4) & theme(legend.position = "none")

pA <- pA + labs(tag = "A")
tagth <- theme(plot.tag = element_text(face = "bold", size = 10))
fig <- ((pA / pB + plot_layout(heights = c(1, 1.7))) | (pC / pD + plot_layout(heights = c(1.15, 1.45)))) & tagth
ggsave(paste0(OUTB, ".png"), fig, width = 6.8, height = 7.4, dpi = 300)
ggsave(paste0(OUTB, ".pdf"), fig, width = 6.8, height = 7.4, device = cairo_pdf)
