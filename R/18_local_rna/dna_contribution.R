# 18_local_rna/dna_contribution.R
# Estimate genomic contributions at fixed library and DNA selections.
# From research/R run   Rscript 18_local_rna/section_18o_silent_dna.R

# y is the mutant minus control DNA level in percentage points. Selecting
# positive effects can reduce the net deficit. Keep signs in both sums.
dna_contribution <- function(y,w,selected) {
  total <- sum(w*y)
  part <- sum(w[selected]*y[selected])
  a <- weighted.mean(y[selected],w[selected])
  b <- weighted.mean(y[!selected],w[!selected])
  c(signed_fraction = if (total != 0) part/total else NA_real_,
    mean_DNA_selected = a,mean_DNA_others = b,mean_difference = a-b)
}

# Delete one represented chromosome at a time. Unequal chromosome sizes and
# overlapping DNA screens make these descriptive genomic sensitivity intervals.
# If one side disappears in an omission, do not silently drop the chromosome.
chromosome_contribution <- function(chrom,y,w,selected) {
  stopifnot(all(is.finite(y)),all(is.finite(w)),all(w > 0),any(selected),any(!selected))
  full <- dna_contribution(y,w,selected)
  chromosomes <- sort(unique(chrom),method = "radix")
  omitted <- vapply(chromosomes,function(c) {
    keep <- chrom != c
    dna_contribution(y[keep],w[keep],selected[keep])
  },numeric(4))
  n <- length(chromosomes)
  se <- sqrt((n-1)/n*rowSums((omitted-rowMeans(omitted))^2))
  half <- qt(.975,n-1L)*se
  data.frame(metric = names(full),effect = full,lo = full-half,hi = full+half,row.names = NULL)
}
