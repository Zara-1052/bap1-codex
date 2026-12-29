# 29_marker_signals/section_29ms12_individual_count_terms.R
# Which individual-library terms distinguish a reference mask effect from measured chromatin?
# Unit    one 4,001 bp summit or left/right tile band per assay library
# Inputs  29w03 hidden bases, 29ms05 center counts and 29c12 side measurements
# Outputs 29_marker_signals/tables/ individual_count_terms.rds and content by region and assay
# From research/R in mariner_env run
# Rscript 29_marker_signals/section_29ms12_individual_count_terms.R

library(data.table)
setDTthreads(1L)
source("29_marker_signals/count_balance.R")
out <- marker_root
d <- marker_profiles()
flanks <- side_key()
mask <- as.data.table(tsv_decimal("29_polycomb/tables/window_rna/mask_units.tsv.gz"))
width <- c(center=4001L,inner=2000L,near=8000L,outer=40000L)

# 29ms12.1  Centered coverage and paired-side asymmetry differ ----
# Only full paired regions enter the side estimates. Hidden sequence
# is the extra hard-masked fraction within each measured segment.
fraction <- function(x,band,label) {
  z <- mask[panel==label & region==band]
  i <- match(x$landmark,z$key)
  stopifnot(!anyNA(i),!anyDuplicated(z$key),all(z$bp==width[[band]]),all(z$chrom[i]==x$chrom),
            max(abs(z$hidden_fraction-z$masked/z$bp))<1e-8)
  z$hidden_fraction[i]
}
center <- fraction(d,"center","summit")
fields <- list(center=list(visibility=cbind(hidden=center,hidden_sq=center^2)))
for (band in bands) {
  left <- fraction(flanks,band,"left")
  right <- fraction(flanks,band,"right")
  fields[[band]] <- list(visibility=cbind(hidden=right-left,hidden_sq=right^2-left^2))
}

# 29ms12.2  Add one raw and one log measurement per library ----
# Raw signal is CPM in the identical MAPQ 30 count definition.
# For a side, log each measurement before subtracting left from right.
for (mark in count_stages$triple) {
  x <- marker_inputs(mark)
  y <- marker_sides(mark,flanks)
  stopifnot(identical(x$meta$key,y$meta$key))
  raw <- x$measurements$map30$rate
  columns <- assay_columns(mark,y$meta$key)
  fields$center[[mark]] <- cbind(raw,historical_log(raw+.25))
  colnames(fields$center[[mark]]) <- columns
  for (band in bands) {
    signal <- flank_cpm(y,"map30",band)
    a <- signal$left
    b <- signal$right
    values <- cbind(b-a,historical_log(b+.25)-historical_log(a+.25))
    colnames(values) <- columns
    fields[[band]][[mark]] <- values
  }
}
trace <- list()
for (band in names(fields)) for (term in names(fields[[band]])) {
  y <- fields[[band]][[term]]
  stopifnot(all(is.finite(y)))
  trace[[length(trace)+1L]] <- data.table(region=band,term=term,variable=colnames(y),n=nrow(y),
                                         mean=colMeans(y),sd=apply(y,2L,sd))
}
summary <- rbindlist(trace)
print(summary[,.(sites=first(n),variables=.N),by=.(region,term)])
write_precise(summary,file.path(out,"count_term_summary.tsv"))
saveRDS(list(center=d$landmark,flanks=flanks$landmark,fields=fields),file.path(out,"individual_count_terms.rds"))
cat("Saved measurements for",nrow(summary),"terms in",out,"\n")
