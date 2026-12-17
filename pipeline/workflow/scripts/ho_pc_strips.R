# 1D PC strips (as in Fig 2C) for the Human Origins panels: position of every individual on each of the first K PCs,
# one column per method.  usage: Rscript ho_pc_strips.R WHICH(modern|ancient) OUTBASE
suppressPackageStartupMessages({library(ggplot2)})
a <- commandArgs(TRUE); which <- a[1]; OUTB <- a[2]
regs <- c("Northern Europe","Western & Southern Europe","Eastern Europe & Volga","Caucasus","Anatolia, Iran & Levant","Arabian Peninsula","Jewish populations")
colR <- setNames(c("#332288","#88CCEE","#44AA99","#117733","#DDCC77","#CC6677","#AA4499"), regs)
d <- read.csv(if (which == "modern") "modern_pcstrip.csv" else "ancient_pcstrip.csv")
K <- max(d$PC); d$PCl <- factor(paste0("PC", d$PC), levels = paste0("PC", 1:K))
d$method <- factor(d$method, levels = unique(d$method))
if (which == "ancient") {
  eras <- c("Iron Gates Mesolithic (8,800 BP)", "Anatolian & early European farmers (7,100-8,200 BP)", "Ukraine Neolithic (7,300 BP)",
            "Samara Eneolithic, Ekaterinovka (7,200 BP)", "Neolithic (5,000-7,000 BP)", "Copper & Bronze Age (3,000-5,000 BP)")
  colE <- setNames(c("#0072B2", "#000000", "#56B4E9", "#7F7F7F", "#E69F00", "#D55E00"), eras)
  d$grp <- factor(ifelse(d$ancient, d$era, d$region), levels = c(regs, eras)); cols <- c(colR, colE)
} else { d$grp <- factor(d$region, levels = regs); cols <- colR }
pct <- unique(d[, c("method", "PCl", "pct", "share")])   # as in Fig 2C: smartpca % of total variance; hcPCA/PPCA share of observed variance | share of full structure
pct$txt <- ifelse(is.na(pct$share), sprintf("%.1f%%", pct$pct), sprintf("%.1f%% | %.1f%%", pct$pct, pct$share))
set.seed(1)
p <- ggplot(d, aes(value, 0, colour = grp)) +
  geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_jitter(width = 0, height = 0.3, size = 0.25, alpha = 0.75) +
  geom_text(data = pct, aes(x = -Inf, y = 0.5, label = txt), inherit.aes = FALSE, hjust = -0.1, vjust = 1.1, size = 1.8, colour = "grey30") +
  facet_grid(PCl ~ method, scales = "free_x", switch = "y") +
  scale_y_continuous(limits = c(-0.5, 0.5)) + scale_colour_manual(values = cols, name = NULL, drop = FALSE) +
  labs(x = "position on PC", y = NULL) + theme_bw(base_size = 7) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.grid = element_blank(),
        strip.text.y.left = element_text(angle = 0, size = 6), strip.text.x = element_text(size = 7, face = "bold"),
        strip.placement = "outside", strip.background = element_blank(), panel.spacing.y = unit(1, "pt"),
        axis.text.x = element_text(size = 5.5), legend.position = "bottom", legend.key.size = unit(0.3, "cm"), legend.text = element_text(size = 6)) +
  guides(colour = guide_legend(nrow = if (which == "ancient") 4 else 2, override.aes = list(size = 1.6, alpha = 1)))
h <- if (which == "ancient") 6.0 else 5.2
ggsave(paste0(OUTB, ".png"), p, width = 7.1, height = h, dpi = 300); ggsave(paste0(OUTB, ".pdf"), p, width = 7.1, height = h, device = cairo_pdf)
