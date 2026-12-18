# Stage figures (final script ported from revision/figs/fig5_graphs/make_fig5.R; inputs/outputs parametrized, literals replaced by pipeline values).
# usage: Rscript <this> TABLES_DIR OUT_PREFIX
# Fig 4: random admixture graphs (single-column figure: A topologies, B errors by root age, C error vs number of PCs).
# Inputs (tables/fig4_data_*.csv, written by merge_graphs.py):
#  fig4_data_A_*.csv            example topologies (graphs2.json; work/panelA_prep.py)
#  fig4_data_B_pooled.csv  F2/F3/F4 NRMSE per depth pooled over pulses, q = 4 (stored pipeline F2)
#  fig4_data_C_error_vs_q.csv  F2 NRMSE / ADMIXTOOLS 2 NRMSE vs number of PCs q; graphs_qedge.csv gives the median noise edge per depth (work/qsweep_edge.py)
#  (former panel E, scaled 10-population model, moved to Fig 2B: fig4_data_E_divergence_q9.csv)
library(ggplot2); library(patchwork); library(scales)
cols <- c("ADMIXTOOLS 2"="#4D4D4D", "Classical PCA"="#E69F00", "PPCA"="#CC79A7", "hcPCA"="#009E73")
lev <- names(cols)
th <- theme_bw(base_size=8) + theme(panel.grid.minor=element_blank(), plot.tag=element_text(face="bold", size=10),
        strip.background=element_blank(), strip.text=element_text(size=7.5), legend.key.size=unit(0.32,"cm"),
        legend.text=element_text(size=7), legend.title=element_text(size=7))
fixm <- function(x) factor(sub("^classical PCA", "Classical PCA", x), levels=lev)

## A: example topologies (time as fraction of the root age; dashed arrows = admixture pulses, source -> target)
ARGS <- commandArgs(TRUE); IN <- ARGS[1]; OUTB <- ARGS[2]
sg <- read.csv(file.path(IN, "fig4_data_A_segments.csv")); lf <- read.csv(file.path(IN, "fig4_data_A_leaves.csv")); pu <- read.csv(file.path(IN, "fig4_data_A_pulses.csv"))
keep <- unique(sg[, c("panel", "gid")])      # one example graph per number of pulses (chosen in merge_graphs.py)
keep <- keep[order(keep$panel), ]
for (nm in c("sg","lf","pu")) { d <- merge(get(nm), keep); d$f <- factor(d$panel, levels=keep$panel); assign(nm, d) }
pu$xm <- (pu$x + pu$xend)/2
pA <- ggplot() +
  geom_segment(data=sg, aes(x, y, xend=xend, yend=yend), linewidth=0.45, colour="grey20", lineend="square") +
  geom_segment(data=pu, aes(x, y, xend=xend, yend=y), colour="#B2182B", linewidth=0.4,
               arrow=arrow(length=unit(0.07,"cm"), type="closed")) +
  geom_label(data=pu, aes(xm, y, label=w), colour="#B2182B", size=1.85, vjust=-0.25, linewidth=0, label.padding=unit(0.03,"cm"), fill="white") +
  geom_text(data=lf, aes(x, -0.09, label=label), size=2.2) +
  facet_wrap(~f, nrow=1) +
  scale_y_continuous(breaks=c(0, 0.5, 1), limits=c(-0.15, 1.03), expand=c(0,0)) +
  scale_x_continuous(expand=expansion(add=0.5)) +
  labs(x=NULL, y="time (root = 1)") + th +
  theme(axis.text.x=element_blank(), axis.ticks.x=element_blank(), panel.grid=element_blank(),
        panel.border=element_blank(), axis.line.y=element_line(linewidth=0.3), panel.spacing=unit(0.25,"cm"))

## B: F2 / F3 / F4 error by root age, pooled over the 30 graphs (0, 1, 2 pulses), q = 4
B <- read.csv(file.path(IN, "fig4_data_B_pooled.csv")); B$method <- fixm(B$method)
B$stat <- factor(B$stat, levels=c("f2_nrmse","f3_nrmse","f4_nrmse"), labels=c("F[2]~error", "F[3]~error", "F[4]~error"))
pB <- ggplot(B, aes(depth, median, colour=method, fill=method)) +
  geom_ribbon(aes(ymin=q25, ymax=q75), alpha=0.15, colour=NA) + geom_line(linewidth=0.5) + geom_point(size=0.8) +
  facet_wrap(~stat, nrow=1, labeller=label_parsed) +
  scale_x_log10(breaks=c(100, 1000), labels=c("100", "1000"), expand=expansion(mult=0.12)) + scale_y_log10(breaks=c(0.03,0.1,0.3,1)) +
  scale_colour_manual(values=cols, name=NULL, drop=FALSE) + scale_fill_manual(values=cols, name=NULL, drop=FALSE) +
  labs(x="root age (generations)", y="relative error (NRMSE)") + th + theme(legend.position="none", panel.spacing.x=unit(0.3,"cm"), axis.text.x=element_text(size=6))

## C: F2 error relative to ADMIXTOOLS 2 against the number of PCs q (dotted: median hcPCA noise edge; dashed grey: q = 4 used in B and D)
C <- read.csv(file.path(IN, "fig4_data_C_error_vs_q.csv")); C$method <- fixm(C$method)
C$dl <- factor(paste(C$depth, "gen."), levels=paste(sort(unique(C$depth)), "gen."))
qe <- read.csv(file.path(IN, "graphs_qedge.csv")); qe <- qe[qe$depth != "all", ]; qe$dl <- factor(paste(qe$depth, "gen."), levels=levels(C$dl))
pC <- ggplot(C, aes(q, med_rel, colour=method, fill=method)) +
  geom_hline(yintercept=1, colour=cols["ADMIXTOOLS 2"], linetype="dashed", linewidth=0.35) +
  geom_vline(data=qe, aes(xintercept=median), colour="grey55", linetype="dotted", linewidth=0.35, inherit.aes=FALSE) +
  geom_ribbon(aes(ymin=q25, ymax=q75), alpha=0.15, colour=NA) + geom_line(linewidth=0.5) +
  facet_wrap(~dl, nrow=1) +
  scale_y_log10(breaks=c(1,2,5,10)) + scale_x_continuous(breaks=c(1,4,8,12,16,20)) +
  coord_cartesian(ylim=c(0.85, 12)) +
  scale_colour_manual(values=cols, name=NULL, drop=FALSE) + scale_fill_manual(values=cols, name=NULL, drop=FALSE) +
  labs(x="number of PCs (q)", y=expression(F[2]~"error / ADMIXTOOLS 2 error")) + th + theme(legend.position="none")

## shared method key
key <- ggplot(data.frame(m=factor(lev, levels=lev), x=1:4, y=1), aes(x, y, colour=m)) + geom_point(size=1.2) + geom_line(aes(group=m), linewidth=0.6) +
  scale_colour_manual(values=cols, name=NULL) + theme_void(base_size=8) +
  theme(legend.position="top", legend.text=element_text(size=6.5), legend.key.width=unit(0.45,"cm"))
gk <- ggplotGrob(key); gi <- grep("guide-box", sapply(gk$grobs, function(g) g$name)); gi <- gi[!sapply(gk$grobs[gi], inherits, "zeroGrob")][1]
leg <- wrap_elements(full=gk$grobs[[gi]])

fig <- leg / pA / pB / pC + plot_layout(heights=c(0.12, 1, 1, 1)) + plot_annotation(tag_levels=list(c("", "A", "B", "C"))) &
  theme(plot.tag=element_text(face="bold", size=10))
W <- 3.42   # GENETICS single-column width (8.7 cm)
ggsave(paste0(OUTB, ".png"), fig, width=W, height=6.6, dpi=300); ggsave(paste0(OUTB, ".pdf"), fig, width=W, height=6.6)
