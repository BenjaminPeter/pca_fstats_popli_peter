# Supplementary figure: Fig 4 B-C split by the number of admixture pulses (0, 1, 2; 10 graphs x 10 simulations per root age each).
# usage: Rscript figS_graphs_by_pulse.R TABLES_DIR OUT_PREFIX   (graphs_by_pulse_{B,C,qedge}.csv written by merge_graphs.py)
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
a <- commandArgs(TRUE); IN <- a[1]; OUTB <- a[2]
cols <- c("ADMIXTOOLS 2"="#4D4D4D", "Classical PCA"="#E69F00", "PPCA"="#CC79A7", "hcPCA"="#009E73"); lev <- names(cols)
fixm <- function(m) factor(ifelse(m == "classical PCA", "Classical PCA", m), levels = lev)
kl <- function(k) factor(paste0(k, ifelse(k == 1, " pulse", " pulses")), levels = c("0 pulses", "1 pulse", "2 pulses"))
th <- theme_bw(base_size = 8) + theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey95", colour = NA),
                                      plot.tag = element_text(face = "bold", size = 10))
B <- read.csv(file.path(IN, "graphs_by_pulse_B.csv")); B$method <- fixm(B$method); B$kl <- kl(B$k)
B$stat <- factor(B$stat, levels = c("f2_nrmse", "f3_nrmse", "f4_nrmse"), labels = c("F[2]~error", "F[3]~error", "F[4]~error"))
pB <- ggplot(B, aes(depth, median, colour = method, fill = method)) +
  geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.15, colour = NA) + geom_line(linewidth = 0.5) + geom_point(size = 0.8) +
  facet_grid(kl ~ stat, labeller = labeller(stat = label_parsed)) +
  scale_x_log10(breaks = c(100, 300, 1000), expand = expansion(mult = 0.12)) + scale_y_log10(breaks = c(0.03, 0.1, 0.3, 1)) +
  scale_colour_manual(values = cols, name = NULL) + scale_fill_manual(values = cols, name = NULL) +
  labs(x = "root age (generations)", y = "relative error (NRMSE), 4 PCs") + th + theme(legend.position = "bottom")
C <- read.csv(file.path(IN, "graphs_by_pulse_C.csv")); C$method <- fixm(C$method); C$kl <- kl(C$k); C$dl <- factor(paste(C$depth, "gen."), levels = paste(sort(unique(C$depth)), "gen."))
qe <- read.csv(file.path(IN, "graphs_by_pulse_qedge.csv")); qe$kl <- kl(qe$k); qe$dl <- factor(paste(qe$depth, "gen."), levels = levels(C$dl))
pC <- ggplot(C, aes(q, med_rel, colour = method, fill = method)) +
  geom_hline(yintercept = 1, colour = cols["ADMIXTOOLS 2"], linetype = "dashed", linewidth = 0.35) +
  geom_vline(data = qe, aes(xintercept = median), colour = "grey55", linetype = "dotted", linewidth = 0.35, inherit.aes = FALSE) +
  geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.15, colour = NA) + geom_line(linewidth = 0.5) +
  facet_grid(kl ~ dl) + scale_y_log10(breaks = c(1, 2, 5, 10)) + scale_x_continuous(breaks = c(1, 4, 8, 12, 16, 20)) +
  coord_cartesian(ylim = c(0.85, 14)) +
  scale_colour_manual(values = cols, name = NULL, limits = lev, drop = FALSE) + scale_fill_manual(values = cols, name = NULL, limits = lev, drop = FALSE) +
  labs(x = "number of PCs (q)", y = expression(F[2]~"error / ADMIXTOOLS 2 error")) + th + theme(legend.position = "none") + guides(colour = "none", fill = "none")
fig <- pB / pC + plot_layout(heights = c(1, 1.05), guides = "collect") + plot_annotation(tag_levels = "A") & theme(legend.position = "bottom")
ggsave(paste0(OUTB, ".png"), fig, width = 7.2, height = 8.6, dpi = 300); ggsave(paste0(OUTB, ".pdf"), fig, width = 7.2, height = 8.6)
