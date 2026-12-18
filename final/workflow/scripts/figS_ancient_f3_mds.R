# Supplementary figure: classical MDS on 1 - f3(Mbuti; i, j) between the individuals of the ancient Human Origins panel (AADR v66.p1),
# first two dimensions, drawn like the biplots of Fig S8 (every group has its own colour/symbol combination, from ancS_keys.csv;
# no legend: the key is the one of Fig S8). usage: Rscript figS_ancient_f3_mds.R ancx_f3_mds.csv ancS_keys.csv OUT_PREFIX
suppressPackageStartupMessages({library(ggplot2)})
a <- commandArgs(TRUE); d <- read.csv(a[1]); K <- read.csv(a[2]); OUTB <- a[3]
d$ancient <- as.logical(toupper(d$ancient)); K <- K[order(K$order), ]
stopifnot(all(d$pop %in% K$pop))
d$pop <- factor(d$pop, levels = K$pop); cols <- setNames(K$col, K$pop); shps <- setNames(K$shape, K$pop)
d <- d[order(d$ancient), ]   # ancient individuals drawn on top, as in Fig S8
th <- theme_bw(base_size = 6.5) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(size = 6.5, face = "plain", hjust = 0.5, margin = margin(b = 1)),
        axis.text = element_text(size = 5), plot.margin = margin(1, 2, 1, 1), legend.position = "none")
p <- ggplot(d, aes(dim1, dim2, colour = pop, fill = pop, shape = pop)) +
  geom_point(size = 0.8, stroke = 0.3, alpha = 0.85) +
  scale_colour_manual(values = cols, drop = FALSE) + scale_fill_manual(values = cols, drop = FALSE) + scale_shape_manual(values = shps, drop = FALSE) +
  coord_equal() + scale_x_continuous(breaks = scales::breaks_pretty(n = 4)) + scale_y_continuous(breaks = scales::breaks_pretty(n = 4)) +
  labs(title = expression("MDS on 1 -"~f[3]*"(Mbuti; i, j)"), x = "dimension 1", y = "dimension 2") + th
ggsave(paste0(OUTB, ".png"), p, width = 3.5, height = 3.3, dpi = 400); ggsave(paste0(OUTB, ".pdf"), p, width = 3.5, height = 3.3, device = cairo_pdf)
