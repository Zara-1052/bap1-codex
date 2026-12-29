# From research/R   Rscript verification/rna/check_62r.R
source("verification/rna/mixture_tables.R")
old <- read62("plotted.tsv",reference62)
fields <- c("F1","M1","F2","M2")
expected <- do.call(rbind,lapply(which(!is.na(old$F1)),function(i) {
  data.frame(pct=old$pct[i],source=old$source[i],pool=fields,
             difference=as.numeric(old[i,fields]),y=-((i-1L)%%13L)+c(.28,.15,-.15,-.28))
}))
ranges <- read62("plotted_span.tsv")
for (j in 1:2) {
  x <- old$contrast[old$pct==c(100,10)[j] & old$source %in% seven]
  stopifnot(max(abs(range(x)-c(ranges$lo[j],ranges$hi[j])))<1e-9)
}
write_checks(rbind(check62("plotted.tsv",fitted=TRUE),
             check62("plotted_pools.tsv",expected=expected,fitted=TRUE)),"verification/rna/62r.tsv")
