# 29_position/scale_outcomes.R
# Compute both share and order for each K36 pair on integer
# fragment totals. Compare the counted share with the density
# formula and retain the weighted frequency of exact ties.
source("29_position/position_scales.R")
measure_extremes <- function(table,data,counts) {
  d <- data$blocks
  h <- match(table$high,d$block)
  l <- match(table$low,d$block)
  stopifnot(!anyNA(h),!anyNA(l),identical(d$id[h],table$id),identical(d$id[l],table$id),all(h!=l))
  gene_rows <- h[table$split==0L]
  genes <- d[gene_rows,.(id,name,chrom)]
  index <- match(table$id,genes$id)
  stopifnot(identical(index,rep(seq_len(nrow(genes)),36L)),!anyDuplicated(genes$id))
  w <- table$weight/36
  stopifnot(min(w)>0,max(abs(rowsum(w,table$split)-1/36))<1e-10)
  draws <- chromosome_draws(genes$chrom)
  assays <- ties <- list()
  for (age in age_names) {
    pair <- count_fraction(counts[[age]],d$bp,h,l)
    check <- pair_fraction(data$signal[[age]],h,l)$percent
    stopifnot(max(abs(pair$share-check))<1e-10)
    ties[[age]] <- as.numeric(crossprod(w,pair$upper==pair$lower))
    for (measure in c("share","ordering")) {
      y <- if (measure=="share") pair$share else pair$order
      fit <- fit_pairs(y,w,index,data$samples[[age]],genes,draws)$fit
      assays[[measure]][[age]] <- fit
    }
  }
  list(assays=assays,ties=ties,genes=genes)
}
