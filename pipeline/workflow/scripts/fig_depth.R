# Fig. 3: mean and two standard deviations across simulations at three time scales.
# With missing data, EM PPCA is refit at each rank, and hcPCA (EM) is computed from the same EM predictions. The remaining PCA methods use shared SNPs.
# PCs shown: 2, 5, 9, 10, 20, 30 and all.
# y range: from 0.75 x true F2 (0.5 x at the shallowest scaling) to the larger of 1.25 x (1.5 x) true F2 and 1.08 x the uncorrected estimate; values outside are drawn as open triangles at the panel edge.
# usage: Rscript fig_depth.R complete|missing|combined fig34_depth_input.csv fig34_depth_reference.csv OUT_PREFIX Q
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
A <- commandArgs(TRUE); which <- A[1]; pd <- read.csv(A[2], check.names = FALSE); ref <- read.csv(A[3]); OUTB <- A[4]; Q <- as.integer(A[5])
allq <- max(pd$npcs); brk <- c(2, 5, 9, 10, 20, 30, allq)
xpos <- function(k) match(k, brk) + ifelse(k == allq, 0.4, 0)
pd <- pd[pd$npcs %in% brk, ]
cols <- c("classical PCA" = "#E69F00", PPCA = "#CC79A7", "PPCA (EM)" = "#7448A8", "hcPCA, signed order" = "#009E73", "hcPCA, |eigenvalue| order" = "#0072B2", "hcPCA (EM)" = "#00513A", "ADMIXTOOLS 2" = "#4D4D4D",
          "ADMIXTOOLS 2 (maxmiss = 1)" = "#4D4D4D")
pd$method[pd$method == "hcPCA"] <- "hcPCA, signed order"; pd$method[pd$method == "hcPCA (|eigenvalue| order)"] <- "hcPCA, |eigenvalue| order"
if (which == "complete") {
  pn <- c(complete_pop = "", complete_ind = "")
  meth <- c("classical PCA", "PPCA", "PPCA (EM)", "hcPCA, signed order", "hcPCA, |eigenvalue| order", "hcPCA (EM)", "ADMIXTOOLS 2 (maxmiss = 1)"); pl2 <- c(complete_pop = "population-based", complete_ind = "individual-based")
} else if (which == "missing") {
  pn <- c(missing_A = "", missing_B = "")
  meth <- c("classical PCA", "PPCA", "PPCA (EM)", "hcPCA, signed order", "hcPCA, |eigenvalue| order", "hcPCA (EM)", "ADMIXTOOLS 2 (maxmiss = 1)"); pl2 <- c(missing_A = "scenario A", missing_B = "scenario B")
} else {   # combined: complete data (population- and individual-based) and missing data (scenarios A and B) in one figure
  pn <- c(complete_pop = "", complete_ind = "", missing_A = "", missing_B = "")
  meth <- c("classical PCA", "PPCA", "PPCA (EM)", "hcPCA, signed order", "hcPCA, |eigenvalue| order", "hcPCA (EM)", "ADMIXTOOLS 2 (maxmiss = 1)")
  pl2 <- c(complete_pop = "complete, population", complete_ind = "complete, individual", missing_A = "missing, scenario A", missing_B = "missing, scenario B")
}
pd$method[pd$method == "ADMIXTOOLS 2"] <- "ADMIXTOOLS 2 (maxmiss = 1)"   # complete data: extract_f2 with maxmiss = 1 (no missing genotypes)
pd <- pd[pd$panel %in% names(pn) & pd$method %in% meth, ]; pd$method <- factor(pd$method, levels = meth)
pd <- pd[pd$sp %in% c(50, 200, 1000), ]; sps <- sort(unique(pd$sp)); tr <- setNames(sapply(sps, function(s) ref$value[ref$sp == s & ref$type == "true"][1]), sps)
pd$pos <- xpos(pd$npcs); pd$lo <- pd$F2 - 2 * pd$SD; pd$hi <- pd$F2 + 2 * pd$SD
mk <- function(s, p, top, bottom, left) {
  d <- pd[pd$sp == s & pd$panel == p, ]; r <- ref[ref$sp == s & ref$panel == p, ]; t0 <- tr[[as.character(s)]]; u0 <- r$value[r$type == "uncorrected"]
  yl <- c(if (s < 1000 || startsWith(p, "missing_")) 0 else t0 * 0.75, max(t0 * 1.25, u0 * 1.08))   # includes the uncorrected estimate; starts at 0 for the shallow scalings (0.05, 0.2)
  d$out <- ifelse(d$F2 > yl[2], "high", ifelse(d$F2 < yl[1], "low", "in")); d$yp <- pmin(pmax(d$F2, yl[1]), yl[2])
  g <- ggplot(d, aes(pos, colour = method)) +
    geom_vline(xintercept = xpos(Q), colour = "grey75", linewidth = 0.4) + geom_vline(xintercept = length(brk) - 0.3, colour = "grey85", linewidth = 0.3) +
    geom_hline(data = r, aes(yintercept = value, linetype = type), colour = "black", linewidth = 0.35) +
    geom_errorbar(data = d[d$out == "in", ], aes(ymin = pmax(lo, yl[1]), ymax = pmin(hi, yl[2])), width = 0.3, linewidth = 0.35, position = position_dodge(0.78), show.legend = FALSE) +
    geom_point(data = d[d$out == "in", ], aes(y = F2), size = 0.8, position = position_dodge(0.78)) + geom_point(data = d[0, ], aes(y = F2), size = 0.8) +
    geom_point(data = d[d$out == "high", ], aes(y = yp), shape = 2, size = 1.1, stroke = 0.45, position = position_dodge(0.78), show.legend = FALSE) +
    geom_point(data = d[d$out == "low", ], aes(y = yp), shape = 6, size = 1.1, stroke = 0.45, position = position_dodge(0.78), show.legend = FALSE) +
    scale_colour_manual(name = NULL, values = cols[meth], limits = meth, labels = ifelse(meth == "PPCA", "PPCA (complete / pairwise)", meth), drop = FALSE) +
    scale_linetype_manual(name = NULL, values = c(true = "dashed", uncorrected = "dotted"), labels = c(true = "true value", uncorrected = "uncorrected estimate"), limits = c("true", "uncorrected"), drop = FALSE) +
    scale_x_continuous(breaks = xpos(brk), labels = ifelse(brk == allq, "all", brk), expand = expansion(add = 0.45)) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 3)) + coord_cartesian(ylim = yl) +
    labs(x = if (bottom) "Number of PCs" else NULL, y = if (left) bquote(atop(.(pl2[[p]]), F[2](X[1], X[4]))) else NULL,
         title = if (top) paste("time scaling", s / 1000) else NULL) +
    theme_bw(base_size = 7.5) + theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), plot.title = element_text(size = 7.5),
                                      axis.text.x = element_text(size = 5.5), axis.title.y = element_text(size = 7))
  g
}
pl <- list(); for (j in seq_along(pn)) for (i in seq_along(sps)) pl[[length(pl) + 1]] <- mk(sps[i], names(pn)[j], j == 1, j == length(pn), i == 1) + (if (i == 1 && j == length(pn)) guides(colour = guide_legend(nrow = 2, byrow = TRUE, order = 1, override.aes = list(size = 1.5)), linetype = guide_legend(nrow = 1, order = 2)) else guides(colour = "none", linetype = "none"))   # one legend (from the deepest scaling, where all series are in range)
fig <- wrap_plots(pl, ncol = length(sps), byrow = TRUE) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom", plot.tag = element_text(face = "bold", size = 9), legend.box = "vertical",
        legend.margin = margin(0, 0, 0, 0), legend.spacing.y = unit(0, "pt"), legend.key.width = unit(0.7, "cm"), legend.text = element_text(size = 7), legend.key.height = unit(0.35, "cm"))
H <- 0.6 + 1.6 * length(pn); W <- 7.26; ggsave(paste0(OUTB, ".png"), fig, width = W, height = H, dpi = 300); ggsave(paste0(OUTB, ".pdf"), fig, width = W, height = H)   # W = GENETICS text width
pd$true_F2 <- tr[as.character(pd$sp)]; write.csv(pd, paste0(OUTB, "_plotted_data.csv"), row.names = FALSE); cat("done\n")
