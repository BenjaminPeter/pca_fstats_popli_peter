# Supplementary full-page figure: ancient Human Origins panel (AADR v66.p1), PC1-PC2 and PC3-PC4 for smartpca (ancient projected),
# individual-level hcPCA with group heterozygosity and PPCA; every one of the 114 groups has its own colour/symbol combination.
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
L <- read.csv("ancS_pcs.csv"); K <- read.csv("ancS_keys.csv"); L$ancient <- as.logical(toupper(L$ancient)); K$ancient <- as.logical(toupper(K$ancient))
K <- K[order(K$order), ]; K$label <- factor(K$label, levels = K$label)
L$label <- factor(gsub("_", " ", L$pop), levels = levels(K$label))
cols <- setNames(K$col, K$label); shps <- setNames(K$shape, K$label)
ms <- c("smartpca (ancient projected)", "hcPCA (group heterozygosity)", "PPCA (all individuals)")
th <- theme_bw(base_size = 6.5) + theme(panel.grid.minor = element_blank(), plot.subtitle = element_text(size = rel(0.85), hjust = 0.5, margin = margin(0, 0, 1, 0)), plot.title = element_text(size = 6.5, face = "plain", hjust = 0.5, margin = margin(b = 1)),
        axis.text = element_text(size = 5), plot.tag = element_text(face = "bold", size = 8), plot.margin = margin(1, 2, 1, 1), legend.position = "none")
bp <- function(m, tag) {
  d <- L[L$method == m, ]; d <- d[order(d$ancient), ]
  ggplot(d, aes(PC1, PC2, colour = label, fill = label, shape = label)) +
    geom_point(size = 0.8, stroke = 0.3, alpha = 0.85) + scale_colour_manual(values = cols, drop = FALSE) + scale_fill_manual(values = cols, drop = FALSE) +
    scale_shape_manual(values = shps, drop = FALSE) + coord_equal() + scale_x_continuous(breaks = scales::breaks_pretty(n = 4)) +
    labs(title = m, subtitle = if (is.na(d$fst[1])) "% of total variance" else bquote(F[ST] ~ .(paste0("(", d$fstq[1], ")")) == .(sprintf("%.3f", d$fst[1]))), x = d$lab1[1], y = d$lab2[1], tag = tag) + th
}
pl <- list(bp(ms[1], "A"), bp(ms[2], "B"), bp(ms[3], "C"))
# legend panel: blocks (regions / periods) packed into columns whose widths follow the longest label (units: characters)
hd <- c("Anatolian & early European farmers (7.1-8.2 ka)" = "Early farmers (7.1-8.2 ka)", "Samara Eneolithic, Ekaterinovka (7.2 ka)" = "Samara Eneolithic (7.2 ka)", "Iron Gates Mesolithic (8.8 ka)" = "Iron Gates Mesol. (8.8 ka)")
K$cat <- factor(K$cat, levels = unique(K$cat)); blocks <- split(K, K$cat); maxrows <- 74; cols_ <- list(); cur <- list(); nr <- 0
for (cn in names(blocks)) { b <- blocks[[cn]]; need <- nrow(b) + 1
  if (nr + need > maxrows && length(cur)) { cols_[[length(cols_) + 1]] <- cur; cur <- list(); nr <- 0 }
  cur[[length(cur) + 1]] <- cn; nr <- nr + need + 0.5 }
cols_[[length(cols_) + 1]] <- cur
rows <- list(); x <- 0
for (cc in cols_) {
  hn <- ifelse(unlist(cc) %in% names(hd), hd[unlist(cc)], unlist(cc)); w <- max(c(nchar(hn) * 1.12, unlist(lapply(cc, function(cn) nchar(as.character(blocks[[cn]]$label)) + 2.2))))
  r <- 0
  for (cn in cc) { b <- blocks[[cn]]
    rows[[length(rows) + 1]] <- data.frame(x = x, y = -r, txt = if (cn %in% names(hd)) hd[[cn]] else cn, head = TRUE, col = "black", shape = NA); r <- r + 1
    for (j in seq_len(nrow(b))) { rows[[length(rows) + 1]] <- data.frame(x = x, y = -r, txt = as.character(b$label[j]), head = FALSE, col = b$col[j], shape = b$shape[j]); r <- r + 1 }
    r <- r + 0.5 }
  x <- x + w + 1.2 }
fs <- 86 / (0.56 * x)   # text size (mm) so that one x unit is about one character width
LG <- do.call(rbind, rows); P <- LG[!LG$head, ]; Hh <- LG[LG$head, ]
pLeg <- ggplot() + geom_point(data = P, aes(x + 0.6, y, colour = I(col), fill = I(col), shape = I(shape)), size = 1.05, stroke = 0.35) +
  geom_text(data = P, aes(x + 1.5, y, label = txt), hjust = 0, size = fs) +
  geom_text(data = Hh, aes(x, y, label = txt), hjust = 0, size = fs, fontface = "bold") +
  scale_x_continuous(limits = c(0, x), expand = c(0, 0)) + scale_y_continuous(limits = c(-maxrows + 0.5, 0.6), expand = c(0, 0)) + theme_void() + theme(plot.margin = margin(4, 0, 0, 0))
cat("legend width (chars):", x, " columns:", length(cols_), " text size mm:", fs, "\n")
fig <- (pl[[1]] / pl[[2]] / pl[[3]]) | pLeg
fig <- fig + plot_layout(widths = c(1, 1.02))
O <- commandArgs(TRUE)[1]   # output prefix
ggsave(paste0(O, ".png"), fig, width = 7.1, height = 9.2, dpi = 400); ggsave(paste0(O, ".pdf"), fig, width = 7.1, height = 9.2, device = cairo_pdf)
