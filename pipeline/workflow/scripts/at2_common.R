# Shared helpers for the ADMIXTOOLS 2 (2.0.10) stages.
suppressMessages(library(admixtools))
# readr >= 2.2 removed read_table2, which admixtools 2.0.10 still calls (pin readr 2.1.5, or shim)
if (!exists("read_table2", envir = asNamespace("readr"))) assign("read_table2", function(...) readr::read_table(...), envir = globalenv())
STATS <- c("f2(X1,X2)", "f2(X3,X4)", "f2(X2,X3)", "f2(X1,X4)", "f3(X1;X3,X4)", "f3(X4;X1,X2)", "f4(X1,X3;X2,X4)")
# statistics of the four target groups p = c(X1,X2,X3,X4) from an f2-block array (SNP-block-weighted estimates, admixtools::f2/f3/f4)
stats_from_blocks <- function(b, p) {
  e <- function(r) r$est[1]
  c(e(f2(b, p[1], p[2], verbose = FALSE)), e(f2(b, p[3], p[4], verbose = FALSE)), e(f2(b, p[2], p[3], verbose = FALSE)), e(f2(b, p[1], p[4], verbose = FALSE)),
    e(f3(b, p[1], p[3], p[4], verbose = FALSE)), e(f3(b, p[4], p[1], p[2], verbose = FALSE)), e(f4(b, p[1], p[3], p[2], p[4], verbose = FALSE)))
}
