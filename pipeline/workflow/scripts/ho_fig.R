# Human Origins figures (AADR v66.p1), compact layout for GENETICS double-column width (7.1 in).
# usage: Rscript ho_fig.R WHICH(modern|ancient|world) OUTBASE
# Colour keys for regions are given in the figure caption; correlations are printed inside the panels.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(ggrepel)})
a <- commandArgs(TRUE); which <- a[1]; OUTB <- a[2]
th <- theme_bw(base_size = 7) +
  theme(panel.grid.minor = element_blank(), plot.tag = element_text(face = "bold", size = 9),
        plot.subtitle = element_text(size = rel(0.85), hjust = 0.5, margin = margin(0, 0, 1, 0)), plot.title = element_text(size = 7, face = "plain", hjust = 0.5, margin = margin(b = 1)),
        axis.title = element_text(size = 7), axis.text = element_text(size = 5.5),
        plot.margin = margin(1, 2, 1, 1), legend.position = "none")
regs <- c("Northern Europe","Western & Southern Europe","Eastern Europe & Volga","Caucasus","Anatolia, Iran & Levant","Arabian Peninsula","Jewish populations")
colR <- setNames(c("#332288","#88CCEE","#44AA99","#117733","#DDCC77","#CC6677","#AA4499"), regs)
if (which == "world") {
  regs <- c("Africa","African American","Europe","Middle East, N Africa & Caucasus","South Asia","East Asia","Siberia","Oceania","Americas")
  colR <- setNames(c("#882255","#CC6677","#88CCEE","#DDCC77","#999933","#117733","#44AA99","#AA4499","#332288"), regs)
}
eras <- c("Iron Gates Mesolithic (8.8 ka)", "Anatolian & early European farmers (7.1-8.2 ka)", "Ukraine Neolithic (7.3 ka)",
          "Samara Eneolithic, Ekaterinovka (7.2 ka)", "Neolithic (5-7 ka)", "Copper & Bronze Age (3-5 ka)")
colE <- setNames(c("#0072B2", "#000000", "#56B4E9", "#7F7F7F", "#E69F00", "#D55E00"), eras)
shorten <- function(x) sub(" \\\\(.*", "", x)
B <- read.csv(if (which == "modern") "modern_biplot.csv" else if (which == "world") "world_biplot_v66.csv" else "anc_biplot_v66.csv")
if (which == "ancient") {
  B$ancient <- as.logical(toupper(B$ancient)); B$era <- factor(B$era, levels = eras)
  lv <- c("smartpca (ancient projected)", "hcPCA (group heterozygosity)", "PPCA (all individuals)")
} else lv <- c("smartpca", "hcPCA (pairwise)", "PPCA")
B$method <- factor(B$method, levels = lv); B$region <- factor(B$region, levels = regs)
if (which == "ancient") levels(B$era) <- eras
bip <- function(m, tag) {
  d <- subset(B, method == m)
  g <- ggplot()
  if (which == "ancient") {
    g <- g + geom_point(data = subset(d, !ancient), aes(pc1, pc2, colour = region), size = if (grepl("population", m)) 1.1 else 0.35, alpha = 0.55) +
      geom_point(data = subset(d, ancient), aes(pc1, pc2, fill = era), shape = 24, size = if (grepl("population", m)) 1.6 else 0.9,
                 colour = scales::alpha("black", 0.35), stroke = 0.15) + scale_fill_manual(values = scales::alpha(colE, 0.9), drop = FALSE)
  } else g <- g + geom_point(data = d, aes(pc1, pc2, colour = region), size = 0.35, alpha = 0.7)
  g + scale_colour_manual(values = colR, drop = FALSE) + coord_equal() +
    scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) + scale_y_continuous(breaks = scales::breaks_pretty(n = 4)) +
    labs(title = m, subtitle = if (is.na(d$fst[1])) "% of total variance" else bquote(F[ST] ~ .(paste0("(", d$fstq[1], ")")) == .(sprintf("%.3f", d$fst[1]))), x = d$lab1[1], y = d$lab2[1], tag = tag) + th
}
Fd <- read.csv(if (which == "modern") "modern_f2_v66.csv" else if (which == "world") "world_f2_v66.csv" else "anc_f2_v66.csv")
Fd$anc <- if ("any_ancient" %in% names(Fd)) as.logical(toupper(Fd$any_ancient)) else FALSE
f2s <- function(v) formatC(signif(v, 2), format = "fg", digits = 2, flag = "#")   # two significant digits (0.84, 0.96, 1.0)
qcol <- c("2" = "#E69F00", "10" = "#009E73", "30" = "#CC79A7", "all" = "#0072B2", "pop" = "#D94801")   # Okabe-Ito, distinct hues per number of PCs
lng <- function(cols, labs) do.call(rbind, Map(function(cc, ll) data.frame(x = Fd$at2_f2, y = Fd[[cc]], q = ll, anc = Fd$anc), cols, labs))
sc <- function(d, title, tag, ylab, one, keys) {
  d$q <- factor(d$q, levels = names(qcol)); r <- sapply(split(d, d$q), function(z) if (nrow(z)) cor(z$x, z$y) else NA)
  lab <- data.frame(q = factor(names(qcol), levels = names(qcol)), txt = sprintf("%s: r = %s", keys[names(qcol)], f2s(r[names(qcol)])))
  lab <- lab[!is.na(r[names(qcol)]) & !is.na(keys[names(qcol)]), ]; lab$i <- seq_len(nrow(lab))
  rng <- range(c(d$x, d$y), na.rm = TRUE)
  g <- ggplot(d, aes(x, y, colour = q, shape = anc))
  if (one) g <- g + geom_abline(slope = 1, intercept = 0, colour = "grey55", linewidth = 0.25)
  g <- g + geom_point(size = 0.3, alpha = 0.55) + scale_colour_manual(values = qcol, drop = TRUE) +
    scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 2)) +
    geom_text(data = lab, aes(x = rng[1] + 0.02 * diff(rng), y = Inf, label = txt, colour = q), inherit.aes = FALSE,
              hjust = 0, vjust = 1.25 + 1.25 * (lab$i - 1), size = 1.85, show.legend = FALSE) +
    labs(title = title, x = expression("ADMIXTOOLS 2 " * F[2]), y = ylab, tag = tag) + th
  if (one) g <- g + coord_equal(xlim = rng, ylim = rng) else g <- g + coord_cartesian(xlim = range(d$x, na.rm = TRUE))
  g
}
if (which == "ancient") {
  keys <- c("2" = "2 PCs", "10" = "10 PCs", "30" = "30 PCs", "all" = "all PCs", "pop" = "group frequencies, all PCs")
  # D: smartpca, correlations on present-day pairs only (fitted reference) and on all pairs (including projected ancient groups)
  dS <- lng(c("smartpca_2","smartpca_10"), c("2","10")); dS$q <- factor(dS$q, levels = names(qcol))
  rr <- do.call(rbind, lapply(c("2","10"), function(q) { z <- dS[dS$q == q, ]
    data.frame(q = factor(q, levels = names(qcol)), txt = sprintf("%s: r = %s present-day, %s all", keys[q], f2s(cor(z$x[!z$anc], z$y[!z$anc])), f2s(cor(z$x, z$y)))) }))
  rr$i <- seq_len(nrow(rr))
  rngD <- range(c(dS$x, dS$y), na.rm = TRUE)
  pD <- ggplot(dS, aes(x, y, colour = q, shape = anc)) + geom_abline(slope = 1, intercept = 0, colour = "grey55", linewidth = 0.25) + geom_point(size = 0.3, alpha = 0.55) + coord_equal(xlim = rngD, ylim = rngD) +
    scale_colour_manual(values = qcol, drop = TRUE) + scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 2)) +
    geom_text(data = rr, aes(x = rngD[1] + 0.02 * diff(rngD), y = Inf, label = txt, colour = q), inherit.aes = FALSE, hjust = 0, vjust = 1.25 + 1.25 * (rr$i - 1), size = 1.8) +
    labs(title = "smartpca (ancient projected)", x = expression("ADMIXTOOLS 2 " * F[2]), y = expression("smartpca " * F[2]), tag = "D") + th
  dP <- lng(c("ppind_2","ppind_10","ppind_all"), c("2","10","all"))
  dH <- lng(c("hcgind_2","hcgind_10","hcgind_all"), c("2","10","all"))
  pE <- sc(dH, "hcPCA (group heterozygosity)", "E", expression("hcPCA " * F[2]), TRUE, keys)
  pF <- sc(dP, "PPCA", "F", expression("PPCA " * F[2]), TRUE, keys)
  key <- data.frame(era = factor(eras, levels = eras), col = rep(1:3, each = 2), row = rep(1:2, times = 3))
  pLeg <- ggplot(key, aes(col, -row)) + geom_point(aes(fill = era), shape = 24, size = 1.5, colour = scales::alpha("black", 0.35), stroke = 0.15) +
    geom_text(aes(x = col + 0.06, label = era), hjust = 0, size = 1.9) + scale_fill_manual(values = colE) +
    scale_x_continuous(limits = c(0.9, 3.95)) + scale_y_continuous(limits = c(-2.6, -0.4)) +
    theme_void(base_size = 7) + theme(legend.position = "none", plot.margin = margin(0, 0, 0, 0))
  top <- (bip(lv[1], "A") | bip(lv[2], "B") | bip(lv[3], "C"))
  fig <- top / pLeg / (pD | pE | pF) + plot_layout(heights = c(1, 0.14, 1))
  W <- 7.1; H <- 5.0
} else {
  dS <- lng(c("smartpca_2","smartpca_10"), c("2","10"))
  qs <- if (which == "world") c("2","10","all") else c("2","10","30","all")
  dH <- lng(paste0("hcind_", qs), qs)
  dP <- lng(paste0("ppind_", qs), qs)
  keys <- c("2" = "2 PCs", "10" = "10 PCs", "30" = "30 PCs", "all" = "all PCs", "pop" = "population level")
  pD <- sc(dS, "smartpca", "D", expression("smartpca " * F[2]), TRUE, keys)
  pE <- sc(dH, "hcPCA", "E", expression("hcPCA " * F[2]), TRUE, keys)
  pF <- sc(dP, "PPCA", "F", expression("PPCA " * F[2]), TRUE, keys)
  fig <- (bip(lv[1], "A") | bip(lv[2], "B") | bip(lv[3], "C")) / (pD | pE | pF)
  W <- 7.1; H <- 4.6
}
ggsave(paste0(OUTB, ".png"), fig, width = W, height = H, dpi = 400)
ggsave(paste0(OUTB, ".pdf"), fig, width = W, height = H, device = cairo_pdf)
