# Scenario B: compare predictors of absolute error relative to the complete-data estimate.
args <- commandArgs(TRUE)
d <- read.csv(args[1])
if ("scenario" %in% names(d)) d <- subset(d, scenario == "B")
d$error <- abs(d$f4_jk - d$ref) * 1e4
stopifnot(!anyDuplicated(d[c("mu", "run", "method")]), !anyNA(d$error))
cols <- c("missing_mean", "missing_max", "sites_all4", "fraction_all4")
rho <- function(x,y) if(length(unique(x)) < 2 || length(unique(y)) < 2) NA_real_ else cor(x,y,method="spearman")
stats <- list()
curves <- list()
for (m in unique(d$method)) {
  z <- d[d$method == m, ]
  for (measure in cols) {
    for (mu in c("pooled", as.character(sort(unique(z$mu))))) {
      w <- if (mu == "pooled") z else z[z$mu == as.numeric(mu), ]
      stats[[length(stats)+1]] <- data.frame(method=m, migration=mu, measure=measure,
        n=nrow(w), spearman=rho(w[[measure]], w$error))
    }
    z <- z[order(z[[measure]], z$mu, z$run), ]
    bin <- floor((seq_len(nrow(z))-1)*min(10,nrow(z))/nrow(z))
    for (b in unique(bin)) {
      x <- z[[measure]][bin==b]
      y <- z$error[bin==b]
      curves[[length(curves)+1]] <- data.frame(method=m, measure=measure,
        bin=b+1, n=length(y), low=min(x), high=max(x), median_x=median(x), mae_e4=mean(y))
    }
  }
}
for (m in unique(d$method)) {
  z <- d[d$method == m, ]
  for (mu in c("pooled", as.character(sort(unique(z$mu))))) {
    w <- if (mu == "pooled") z else z[z$mu == as.numeric(mu), ]
    individual <- unlist(w[grep("^miss_pop", names(w))])
    stats[[length(stats)+1]] <- data.frame(method=m, migration=mu, measure="individual",
      n=length(individual), spearman=rho(individual,rep(w$error,4)))
  }
}
stats <- do.call(rbind,stats)
curves <- do.call(rbind,curves)
write.csv(stats, args[2],row.names=FALSE)
write.csv(curves,args[3],row.names=FALSE)
