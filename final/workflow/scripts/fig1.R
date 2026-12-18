# Stage figures (final script ported from revision/figs/fig1_merged/make_fig1.R; inputs/outputs parametrized, literals replaced by pipeline values).
# usage: Rscript <this> IN_DIR OUT_PREFIX
# Fig 1 (merged old Fig 1 + Fig 2).
# Inputs: fig1_cov_5pop.csv (12 x 12 covariances, pops X1-X4, 3 individuals each, from the 104-individual fit),
#         fig1_eigenvalues_common_scale.csv. Panels C-N are drawn as vector graphics.
library(ggplot2); library(patchwork); library(png); library(grid); library(scales)
cols <- c("Classical PCA"="#E69F00", "PPCA"="#CC79A7", "hcPCA"="#009E73")   # same palette as Fig 3
lev  <- names(cols); stat_col <- "#4472C4"; grey <- "grey78"
th <- theme_bw(base_size=8) + theme(panel.grid.minor=element_blank(), plot.tag=element_text(face="bold", size=10))
tag_only <- theme(plot.tag=element_text(face="bold", size=10))

## A: covariance matrices, 4 populations x 3 individuals
ARGS <- commandArgs(TRUE); IN <- ARGS[1]; OUTB <- ARGS[2]   # IN: dir with fig1_*.csv; OUTB: output prefix
cm <- read.csv(file.path(IN, "fig1_cov_5pop.csv")); cm$method <- factor(cm$method, levels=lev)
vm <- 0.035; cm$cov <- pmax(pmin(cm$cov, vm), -vm)
lab4 <- parse(text=paste0("X[", 1:5, "]"))
pA <- ggplot(cm, aes(j, i, fill=cov)) + geom_tile() +
  geom_hline(yintercept=c(3.5,6.5,9.5,12.5), colour="white", linewidth=0.6) +
  geom_vline(xintercept=c(3.5,6.5,9.5,12.5), colour="white", linewidth=0.6) +
  facet_wrap(~method, nrow=1) + coord_fixed(expand=FALSE) +
  scale_y_reverse(breaks=c(2,5,8,11,14), labels=lab4) + scale_x_continuous(breaks=c(2,5,8,11,14), labels=lab4) +
  scale_fill_gradient2(low="#2166AC", mid="white", high="#B2182B", midpoint=0, limits=c(-vm,vm), name="covariance") +
  th + theme(axis.title=element_blank(), axis.ticks=element_blank(), panel.grid=element_blank(),
             strip.text=element_text(size=8, face="bold"), strip.background=element_blank(),
             legend.key.height=unit(0.5,"cm"), legend.key.width=unit(0.2,"cm"),
             legend.title=element_text(size=7), legend.text=element_text(size=6))

## B: eigenvalue spectrum on a linear axis
ev <- read.csv(file.path(IN, "fig1_eigenvalues_common_scale.csv")); psi <- ev$psi[1]; q <- ev$q[1]; edge <- abs(min(ev$hcpca))
long <- rbind(data.frame(PC=ev$PC, method="Classical PCA", lambda=ev$classical),
              data.frame(PC=ev$PC, method="PPCA",          lambda=ev$ppca),
              data.frame(PC=ev$PC, method="hcPCA",         lambda=ev$hcpca))
long$method <- factor(long$method, levels=lev)
pB <- ggplot(long, aes(PC, lambda, col=method)) +
  annotate("rect", xmin=-Inf, xmax=Inf, ymin=-edge, ymax=edge, fill=cols["hcPCA"], alpha=0.12) +
  geom_hline(yintercept=0, colour="grey60", linewidth=0.3) +
  geom_hline(yintercept=psi, colour=cols["PPCA"], linetype="dashed", linewidth=0.4) +
  geom_vline(xintercept=q+0.5, colour="grey40", linetype="dotted", linewidth=0.4) +
  geom_point(data=subset(long, method != "PPCA"), size=0.6) +
  geom_point(data=subset(long, method == "PPCA" & PC <= q), shape=1, size=1.8, stroke=0.5) +   # PPCA keeps q components (open rings, so hcPCA shows inside); beyond q its noise level is sigma^2 (dashed)
  annotate("text", x=nrow(ev), y=psi, label="hat(sigma)^2", parse=TRUE, hjust=1, vjust=-0.6, size=2.3, colour=cols["PPCA"]) +
  annotate("text", x=q+0.5, y=Inf, label=paste0("q==", q), parse=TRUE, hjust=-0.15, vjust=1.4, size=2.3, colour="grey30") +
  scale_y_continuous(breaks=scales::breaks_pretty(n=5)) +   # linear eigenvalue axis
  scale_x_continuous(breaks=c(1,25,50,75,nrow(ev))) +
  scale_colour_manual(values=cols, breaks=lev, name=NULL) + labs(x="PC", y="eigenvalue") + th +
  theme(legend.position=c(0.72,0.84), legend.background=element_blank(), legend.key.size=unit(0.3,"cm"),
        legend.text=element_text(size=7)) + guides(colour=guide_legend(override.aes=list(size=c(1.5, 1.8, 1.5), shape=c(16, 1, 16))))

## C-F: trees, redrawn
tips <- data.frame(lab=paste0("X[", 1:4, "]"), x=c(0,0.3,0.7,1), y=0)
nodes <- list(X1=c(0,0), X2=c(0.3,0), X3=c(0.7,0), X4=c(1,0), n12=c(0.15,0.15), n34=c(0.85,0.15), root=c(0.5,0.5))
edges <- data.frame(from=c("X1","X2","n12","X3","X4","n34"), to=c("n12","n12","root","n34","n34","root"))
seg <- do.call(rbind, lapply(seq_len(nrow(edges)), function(k) {
  a <- nodes[[edges$from[k]]]; b <- nodes[[edges$to[k]]]; data.frame(id=paste(edges$from[k], edges$to[k]), x=a[1], y=a[2], xend=b[1], yend=b[2]) }))
hi <- list(c("X1 n12","n12 root","X4 n34","n34 root"),        # F2(X1,X4): path X1-X4
           c("X1 n12","n12 root","n34 root"),                 # F3(X1;X3,X4): X1 to the X3-X4 path
           c("n12 root","n34 root"),                          # F4(X1,X4;X2,X3): internal branch
           character(0))                                      # F4(X1,X2;X3,X4): zero on a tree
hi_tip <- list(c(1,4), 1, integer(0), integer(0))
heads <- c("F[2](X[1]*','*X[4])", "F[3](X[1]*';'*X[3]*','*X[4])",
           "F[4](X[1]*','*X[4]*';'*X[2]*','*X[3])", "F[4](X[1]*','*X[2]*';'*X[3]*','*X[4])")
tree_panel <- function(k) {
  s <- seg; s$h <- s$id %in% hi[[k]]; tp <- tips; tp$h <- seq_len(4) %in% hi_tip[[k]]
  ggplot() +
    geom_segment(data=s[!s$h,], aes(x, y, xend=xend, yend=yend), colour=grey, linewidth=1.1, lineend="round") +
    geom_segment(data=s[s$h,],  aes(x, y, xend=xend, yend=yend), colour=stat_col, linewidth=1.3, lineend="round") +
    geom_point(data=tp, aes(x, y, colour=h), size=1.8, show.legend=FALSE) +
    scale_colour_manual(values=c(`FALSE`=grey, `TRUE`=stat_col)) +
    geom_text(data=tp, aes(x, y-0.09, label=lab), parse=TRUE, size=2.9) +
    coord_cartesian(xlim=c(-0.08,1.08), ylim=c(-0.15,0.53), expand=FALSE) +
    labs(title=parse(text=heads[k])[[1]]) + theme_void(base_size=8) +
    theme(plot.title=element_text(hjust=0.5, size=8, margin=margin(b=3))) + tag_only }
trees <- lapply(1:4, tree_panel)

## K-N (PC space) and G-J (SNP space): vector geometry from one configuration of X1-X4.
# X1-X2 is perpendicular to X3-X4, so F4(X1,X2;X3,X4) = 0 as on a tree; F3(X1;X3,X4) > 0; F4(X1,X4;X2,X3) > 0.
P0 <- rbind(X1=c(0,0), X2=c(0,0) + 0.3*c(0.75,0.45)/sqrt(0.75^2+0.45^2)*1.17, X3=c(0.55,0.75), X4=c(1,0))
foot <- function(p, a, b) { d <- b - a; a + sum((p - a) * d) / sum(d * d) * d }
stopifnot(abs(sum((P0["X1",]-P0["X2",]) * (P0["X3",]-P0["X4",]))) < 1e-12)
ra <- function(f, along, towards, s=0.06) {          # right-angle marker at foot f
  u <- along / sqrt(sum(along^2)); v <- towards - f; v <- v / sqrt(sum(v^2))
  pts <- rbind(f + s*u, f + s*u + s*v, f + s*v); data.frame(x=pts[,1], y=pts[,2]) }
geom_stat <- function(k, P) {
  X <- function(n) P[n,]; L <- list(grey=list(), blue=list(), dash=list(), ra=list(), tips=integer(0))
  seg <- function(p, q) c(p, q)
  if (k == 1) { L$blue <- list(seg(X("X1"), X("X4"))); L$tips <- c(1,4) }
  if (k == 2) { f <- foot(X("X3"), X("X1"), X("X4"))
    L$grey <- list(seg(X("X1"), X("X3")), seg(X("X1"), X("X4"))); L$dash <- list(seg(X("X3"), f))
    L$blue <- list(seg(X("X1"), f)); L$ra <- list(ra(f, X("X1") - f, X("X3"))); L$tips <- 1 }
  if (k == 3) { f2 <- foot(X("X2"), X("X1"), X("X4")); f3 <- foot(X("X3"), X("X1"), X("X4"))
    L$grey <- list(seg(X("X1"), X("X4")), seg(X("X2"), X("X3"))); L$dash <- list(seg(X("X2"), f2), seg(X("X3"), f3))
    L$blue <- list(seg(f2, f3)); L$ra <- list(ra(f2, X("X1") - f2, X("X2")), ra(f3, X("X4") - f3, X("X3"))) }
  if (k == 4) { f <- foot(X("X2"), X("X3"), X("X4"))
    L$grey <- list(seg(X("X1"), X("X2")), seg(X("X3"), X("X4"))); L$dash <- list(seg(X("X2"), f))
    L$ra <- list(ra(f, X("X4") - f, X("X2"))) }
  L }
segdf <- function(l) if (length(l)) as.data.frame(do.call(rbind, l)) |> setNames(c("x","y","xend","yend")) else NULL
lab_off <- rbind(X1=c(-0.06,0), X2=c(-0.02,0.07), X3=c(0.06,0.02), X4=c(0.06,0.03)); lab_h <- c(1, 0.5, 0, 0); lab_v <- c(0.5, 0, 0.5, 0)
geometry_panel <- function(k, P, frame) {
  L <- geom_stat(k, P); pts <- data.frame(x=P[,1], y=P[,2], lab=paste0("X[", 1:4, "]"), h=1:4 %in% L$tips)
  g <- ggplot()
  if (frame == "pc") g <- g +
      annotate("segment", x=-0.3, y=-0.15, xend=1.15, yend=-0.15, linewidth=0.4) +
      annotate("segment", x=-0.3, y=-0.15, xend=-0.3, yend=0.95, linewidth=0.4) +
      annotate("text", x=1.17, y=-0.15, label="PC[1]", parse=TRUE, hjust=0, size=2.9) +
      annotate("text", x=-0.3, y=0.99, label="PC[2]", parse=TRUE, vjust=0, size=2.9)
  if (frame == "snp") g <- g +
      annotate("segment", x=-0.3, y=-0.12, xend=0.6, yend=-0.12, linewidth=0.4) +
      annotate("segment", x=-0.3, y=-0.12, xend=-0.3, yend=0.95, linewidth=0.4) +
      annotate("segment", x=-0.3, y=-0.12, xend=-0.55, yend=-0.32, linewidth=0.4) +
      annotate("text", x=0.62, y=-0.12, label="S[2]", parse=TRUE, hjust=0, size=2.9) +
      annotate("text", x=-0.3, y=0.99, label="S[1]", parse=TRUE, vjust=0, size=2.9) +
      annotate("text", x=-0.57, y=-0.34, label="S[3]", parse=TRUE, hjust=1, vjust=1, size=2.9)
  for (r in L$ra) g <- g + geom_path(data=r, aes(x, y), linewidth=0.35)
  if (!is.null(segdf(L$dash))) g <- g + geom_segment(data=segdf(L$dash), aes(x, y, xend=xend, yend=yend), linetype="22", linewidth=0.4)
  if (!is.null(segdf(L$grey))) g <- g + geom_segment(data=segdf(L$grey), aes(x, y, xend=xend, yend=yend), colour=grey, linewidth=1.1, lineend="round")
  if (!is.null(segdf(L$blue))) g <- g + geom_segment(data=segdf(L$blue), aes(x, y, xend=xend, yend=yend), colour=stat_col, linewidth=1.3, lineend="round")
  lo <- lab_off[rownames(P), , drop=FALSE]
  g + geom_point(data=pts, aes(x, y, colour=h), size=1.8, show.legend=FALSE) +
    scale_colour_manual(values=c(`FALSE`=grey, `TRUE`=stat_col)) +
    geom_text(data=transform(pts, x=x + lo[,1], y=y + lo[,2], hj=lab_h, vj=lab_v), aes(x, y, label=lab, hjust=hj, vjust=vj), parse=TRUE, size=2.9) +
    coord_equal(xlim=c(-0.6,1.35), ylim=c(-0.45,1.12), expand=FALSE, clip="off") + theme_void(base_size=8) + tag_only }
## G-J: the same configuration placed in a tilted plane (the PC plane) inside 3-D SNP space.
# World coordinates (s2, s3, s1) = (right, toward viewer, up); oblique parallel projection to the page.
nrm <- function(v) v / sqrt(sum(v^2))
scr <- function(w) cbind(w[,1] - 0.42*w[,2], w[,3] - 0.32*w[,2])
e1 <- nrm(c(1, 0.55, 0.05)); v <- c(0, -0.45, 1); e2 <- nrm(v - sum(v*e1)*e1)   # orthonormal basis of the PC plane
cP <- colMeans(P0); sc <- 0.95; c0 <- c(0.9, 0.4, 0.72)
pl2w <- function(xy) { xy <- matrix(xy, ncol=2); xy <- (xy - matrix(cP, nrow(xy), 2, byrow=TRUE)) * sc
  t(c0 + t(xy[,1,drop=FALSE] %*% t(e1) + xy[,2,drop=FALSE] %*% t(e2))) }
to_scr <- function(xy) scr(pl2w(xy))
W3 <- pl2w(P0)
rng <- apply(P0, 2, range); pad <- 0.28
corn <- rbind(c(rng[1,1]-pad, rng[1,2]-pad), c(rng[2,1]+pad, rng[1,2]-pad), c(rng[2,1]+pad, rng[2,2]+pad), c(rng[1,1]-pad, rng[2,2]+pad))
stopifnot(all(pl2w(corn)[,3] > 0))                                     # plane stays above the floor
plane_df <- setNames(as.data.frame(to_scr(corn)), c("x","y"))
tr_seg <- function(df) { if (is.null(df)) return(NULL); a <- to_scr(as.matrix(df[,1:2])); b <- to_scr(as.matrix(df[,3:4]))
  data.frame(x=a[,1], y=a[,2], xend=b[,1], yend=b[,2]) }
seg_scr <- function(m) data.frame(x=m[1,1], y=m[1,2], xend=m[2,1], yend=m[2,2])
floor_grid <- do.call(rbind, c(lapply(seq(0, 1.4, 0.35), function(g) seg_scr(scr(rbind(c(g,0,0), c(g,1.2,0))))),
                               lapply(seq(0, 1.2, 0.3),  function(g) seg_scr(scr(rbind(c(0,g,0), c(1.4,g,0)))))))
ax <- scr(rbind(c(0,0,0), c(1.55,0,0), c(0,1.45,0), c(0,0,1.25)))
axes3 <- data.frame(x=ax[1,1], y=ax[1,2], xend=ax[2:4,1], yend=ax[2:4,2], lab=c("S[2]","S[3]","S[1]"),
                    lx=ax[2:4,1] + c(0.05,-0.04,0), ly=ax[2:4,2] + c(0,-0.05,0.05), hj=c(0,1,0.5), vj=c(0.5,1,0))
snp_panel <- function(k) {
  L <- geom_stat(k, P0); S <- to_scr(P0)
  pts <- data.frame(x=S[,1], y=S[,2], lab=paste0("X[", 1:4, "]"), h=1:4 %in% L$tips)
  fl <- scr(cbind(W3[,1], W3[,2], 0))                                     # shadows on the floor
  g <- ggplot() +
    geom_segment(data=floor_grid, aes(x, y, xend=xend, yend=yend), colour="grey90", linewidth=0.3) +
    geom_segment(data=axes3, aes(x, y, xend=xend, yend=yend), linewidth=0.4, arrow=arrow(length=unit(1.4,"mm"), type="closed")) +
    geom_text(data=axes3, aes(lx, ly, label=lab, hjust=hj, vjust=vj), parse=TRUE, size=2.9) +
    geom_segment(data=data.frame(x=S[,1], y=S[,2], xend=fl[,1], yend=fl[,2]), aes(x, y, xend=xend, yend=yend),
                 colour="grey65", linewidth=0.25, linetype="dotted") +
    geom_point(data=data.frame(x=fl[,1], y=fl[,2]), aes(x, y), colour="grey75", size=0.7) +
    geom_polygon(data=plane_df, aes(x, y), fill=stat_col, alpha=0.07, colour=stat_col, linewidth=0.2)
  for (r in L$ra) g <- g + geom_path(data=setNames(as.data.frame(to_scr(as.matrix(r))), c("x","y")), aes(x, y), linewidth=0.35)
  if (!is.null(segdf(L$dash))) g <- g + geom_segment(data=tr_seg(segdf(L$dash)), aes(x, y, xend=xend, yend=yend), linetype="22", linewidth=0.4)
  if (!is.null(segdf(L$grey))) g <- g + geom_segment(data=tr_seg(segdf(L$grey)), aes(x, y, xend=xend, yend=yend), colour=grey, linewidth=1.1, lineend="round")
  if (!is.null(segdf(L$blue))) g <- g + geom_segment(data=tr_seg(segdf(L$blue)), aes(x, y, xend=xend, yend=yend), colour=stat_col, linewidth=1.3, lineend="round")
  g + geom_point(data=pts, aes(x, y, colour=h), size=1.8, show.legend=FALSE) +
    scale_colour_manual(values=c(`FALSE`=grey, `TRUE`=stat_col)) +
    geom_text(data=transform(pts, x=x + lab_off[,1], y=y + lab_off[,2], hj=lab_h, vj=lab_v), aes(x, y, label=lab, hjust=hj, vjust=vj), parse=TRUE, size=2.9) +
    coord_equal(xlim=c(-0.75,1.75), ylim=c(-0.55,1.4), expand=FALSE, clip="off") + theme_void(base_size=8) + tag_only }
snp  <- lapply(1:4, snp_panel)
geom <- lapply(1:4, function(k) geometry_panel(k, P0,    "pc"))

top <- (pA + labs(tag="A") | pB + labs(tag="B")) + plot_layout(widths=c(2.3,1))
trees[[1]] <- trees[[1]] + labs(tag="C"); snp[[1]] <- snp[[1]] + labs(tag="D"); geom[[1]] <- geom[[1]] + labs(tag="E")   # one letter per row (C: trees, D: SNP space, E: PC space)
fig <- top / wrap_plots(trees, nrow=1) / wrap_plots(snp, nrow=1) / wrap_plots(geom, nrow=1) +
  plot_layout(heights=c(1.05,0.75,0.85,0.85))
ggsave(paste0(OUTB, ".png"), fig, width=7, height=7.6, dpi=300); ggsave(paste0(OUTB, ".pdf"), fig, width=7, height=7.6)
