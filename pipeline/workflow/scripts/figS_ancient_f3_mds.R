# Supplementary figure: classical MDS on 1 - f3(Mbuti; i, j) between the individuals of the ancient Human Origins panel (AADR v66.p1),
# first two dimensions, drawn like the biplots of Fig 6 (present-day individuals coloured by region, ancient individuals as triangles
# coloured by period, period key below the panel). usage: Rscript figS_ancient_f3_mds.R ancx_f3_mds.csv OUT_PREFIX
suppressPackageStartupMessages({library(ggplot2)})
a <- commandArgs(TRUE); d <- read.csv(a[1]); OUTB <- a[2]
d$ancient <- as.logical(toupper(d$ancient))
regs <- c("Northern Europe","Western & Southern Europe","Eastern Europe & Volga","Caucasus","Anatolia, Iran & Levant","Arabian Peninsula","Jewish populations")
colR <- setNames(c("#332288","#88CCEE","#44AA99","#117733","#DDCC77","#CC6677","#AA4499"), regs)
eras <- c("Iron Gates Mesolithic (8.8 ka)", "Anatolian & early European farmers (7.1-8.2 ka)", "Ukraine Neolithic (7.3 ka)",
          "Samara Eneolithic, Ekaterinovka (7.2 ka)", "Neolithic (5-7 ka)", "Copper & Bronze Age (3-5 ka)")
colE <- setNames(c("#0072B2", "#000000", "#56B4E9", "#7F7F7F", "#E69F00", "#D55E00"), eras)
d$region <- factor(d$region, levels = regs); d$era <- factor(d$era, levels = eras)
th <- theme_bw(base_size = 7) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 7, hjust = 0.5, margin = margin(b = 1)),
        plot.subtitle = element_text(size = rel(0.85), hjust = 0.5, margin = margin(0, 0, 1, 0)),
        axis.title = element_text(size = 7), axis.text = element_text(size = 5.5), legend.position = "bottom",
        legend.text = element_text(size = 6), legend.key.size = unit(0.3, "cm"), legend.margin = margin(0, 0, 0, 0))
p <- ggplot() +
  geom_point(data = subset(d, !ancient), aes(dim1, dim2, colour = region), size = 0.35, alpha = 0.55) +
  geom_point(data = subset(d, ancient), aes(dim1, dim2, fill = era), shape = 24, size = 0.9, colour = scales::alpha("black", 0.35), stroke = 0.15) +
  scale_colour_manual(values = colR, drop = FALSE, guide = "none") +
  scale_fill_manual(values = scales::alpha(colE, 0.9), drop = FALSE, name = NULL) +
  guides(fill = guide_legend(ncol = 1, override.aes = list(size = 2))) +
  coord_equal() + scale_x_continuous(breaks = scales::breaks_pretty(n = 4)) + scale_y_continuous(breaks = scales::breaks_pretty(n = 4)) +
  labs(title = expression("MDS on 1 -"~f[3]*"(Mbuti; i, j)"), subtitle = "individuals", x = "dimension 1", y = "dimension 2") + th
ggsave(paste0(OUTB, ".png"), p, width = 3.6, height = 4.4, dpi = 300); ggsave(paste0(OUTB, ".pdf"), p, width = 3.6, height = 4.4)
