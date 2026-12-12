# Supplementary figure: positions of the 104 individuals on the first nine PCs for classical PCA, PPCA (q = 9) and hcPCA
# (mu = 0.05, run 1; same simulation as Fig 2B-C). Percentages as in Fig 2C: classical PCA, share of the total variance; PPCA and hcPCA,
# contribution of the PC to F_ST | share of the structure variance captured by the nine PCs.
# usage: Rscript figS_pcs_methods.R PANEL_DIR(.../panels/fig2) OUT_PREFIX
suppressPackageStartupMessages({library(ggplot2)})
a <- commandArgs(TRUE); FP <- a[1]; OUTB <- a[2]
popcol <- c(X1 = "#CC6677", X2 = "#DDCC77", X3 = "#117733", X4 = "#332288", X5 = "#88CCEE", X6 = "#888888", X7 = "#44AA99", X8 = "#999933", X9 = "#882255", X10 = "#000000")
long <- read.csv(file.path(FP, "fig2_pcs_all_methods.csv")); pc <- read.csv(file.path(FP, "fig2_pct_all_methods.csv"))
long$pop <- factor(long$pop, levels = paste0("X", 1:10))
ml <- c("Classical PCA", "PPCA", "hcPCA"); long$method <- factor(long$method, levels = ml); pc$method <- factor(pc$method, levels = ml)
long$PCl <- factor(paste0("PC", long$PC), levels = paste0("PC", 1:9)); pc$PCl <- factor(paste0("PC", pc$PC), levels = paste0("PC", 1:9))
pc$txt <- ifelse(pc$method == "Classical PCA", sprintf("%.1f%%", pc$fst_contrib_pct), sprintf("%.2f%% | %.1f%%", pc$fst_contrib_pct, pc$pct))
set.seed(1)
p <- ggplot(long, aes(value, 0, colour = pop)) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) + geom_jitter(width = 0, height = 0.3, size = 0.5) +
  geom_text(data = pc, aes(x = -Inf, y = 0.5, label = txt), inherit.aes = FALSE, hjust = -0.1, vjust = 1.1, size = 2, colour = "grey30") +
  facet_grid(PCl ~ method, scales = "free_x", switch = "y") + scale_y_continuous(limits = c(-0.5, 0.5)) +
  scale_colour_manual(values = popcol, name = NULL, labels = function(x) parse(text = sub("X", "X[", paste0(x, "]")))) +
  labs(x = "position on PC", y = NULL) + theme_bw(base_size = 8) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid = element_blank(), strip.text.y.left = element_text(angle = 0),
        strip.text.x = element_text(face = "bold"), strip.placement = "outside", strip.background = element_blank(), panel.spacing.y = unit(1, "pt"),
        legend.position = "bottom") + guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2)))
ggsave(paste0(OUTB, ".png"), p, width = 7, height = 6, dpi = 300); ggsave(paste0(OUTB, ".pdf"), p, width = 7, height = 6, device = cairo_pdf)
