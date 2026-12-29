# Rscript verification/external/check_73c.R
# The four-term harmonic mean permits 4e-15 per unit weight. Allow
# 2e-11 points in changes, and relative 1e-12 for effective counts
# after squaring the sums over up to tens of thousands of events.
# All other counts, missing values, bins, directions and signs exact.
source("verification/core/compare.R")
source("73_prefix_comparisons/matched_events.R")
data.table::setDTthreads(1L)
z <- readRDS(file.path(prefix_tables,"eligible_events.rds"))
ref <- read_parquet("verification/external/iterations/73/weights.parquet")
result <- list()
groups <- unique(ref[c("group","window")])
stopifnot(nrow(groups)==nrow(unique(z[c("group","window")])))
for (k in seq_len(nrow(groups))) {
  name <- groups$group[k]
  win <- groups$window[k]
  key <- paste(name,win)
  x <- z[z$group==name & z$window==win, ]
  y <- ref[ref$group==name & ref$window==win, ]
  d <- x[c("group","window","channel","chr","pos","strict","y","cpd")]
  d$strict <- as.integer(d$strict)
  for (strict in 0:1) for (method in c("none","density","p7","wt")) {
    ok <- x$strict>=strict
    w <- rep(NA_real_,nrow(d))
    w[ok] <- event_weights(x[ok, ],method)$w
    d[[paste0(method,strict)]] <- w
  }
  fields <- names(d)[9:16]
  result[[key]] <- compare_tables(d,y,key,NULL,fields,4e-15,4e-15)
  stopifnot(all((as.matrix(d[fields])>0)== (as.matrix(y[fields])>0),na.rm=TRUE))
}
obs <- read_tsv(file.path(prefix_tables,"raw_support.tsv.gz"))
ref <- read_tsv("../investigations/tet_reference/results/raw_support.tsv.gz")
keys <- c("group","window","strict","match","adjust","mark")
limits <- c("estimate","lo","hi")
result$effects <- compare_tables(obs,ref,"adjusted comparisons",keys,limits,2e-11)
eff <- "min_effective_n"
result$effects <- result$effects[result$effects$field!=eff, ]
result$counts <- compare_tables(obs[c(keys,eff)],ref[c(keys,eff)],"effective support",keys,eff,2e-11,1e-12)
obs[limits] <- lapply(obs[limits],sign)
ref[limits] <- lapply(ref[limits],sign)
result$sign <- compare_tables(obs[c(keys,limits)],ref[c(keys,limits)],"signs",keys)
save_comparison(do.call(rbind,result),"verification/external/73c.tsv")
