# Rscript verification/external/check_68nd0104.R
# Pair counts, eligibility, all individual and joint sign totals are
# integers. Chromosome weighted sums have 1e-9 absolute and 1e-11
# relative for BLAS summation. Ten-digit summaries allow half a
# last decimal place plus 1e-9 points at zero for differencing.
source("verification/external/nano_compare.R")
source("68_pairs/joint_signs.R")
keys <- c("group","kind","feature","sample")
fields <- names(read_tsv(file.path(pair_tables,"pairs_chrom.tsv.gz")))
weighted <- setdiff(fields,c("chrom",keys,"split",pair_counts))
co <- c("group","score","min_mod")
cases <- list(
  compare_nano(pair_tables,"pairs_chrom.tsv.gz",c(keys,"split","chrom"),weighted,1e-9,1e-11),
  compare_nano(pair_tables,"pair_counts.tsv",c(keys,"split")),
  compare_nano(pair_tables,"pairs.tsv.gz",c(keys,"metric"),interval_fields,1e-9,5.1e-10),
  compare_nano(pair_tables,"cooccurrence_chrom.tsv.gz",c(co,"split","chrom")),
  compare_nano(pair_tables,"cooccurrence_counts.tsv",c(co,"split")),
  compare_nano(pair_tables,"cooccurrence.tsv.gz",c(co,"metric"),interval_fields,1e-9,5.1e-10))
# Directly recover the two joint signs from each count array in the
# example. Compare integer signs again for every strong site, including
# zero denominators before the share filter.
sites <- read_tsv(file.path(pair_tables,"loss_signs_11.tsv.gz"))
for (chr in autosomes) {
  s <- sites[sites$chrom==chr,]
  d <- linked_chrom(chr)
  i <- match(s$pos,d$pos)
  stopifnot(!anyNA(i),!anyDuplicated(i))
  for (j in 1:2) {
    y <- d$raw[i,2*j-1,,]+d$raw[i,2*j,,]
    h <- y[,,1]
    t <- h+y[,,2]
    v <- t+y[,,3]
    stopifnot(all(sign(h[,1]*v[,2]-h[,2]*v[,1])*sign(s$gap)==s[[paste0("H",j+1)]]),
              all(sign(h[,1]*t[,2]-h[,2]*t[,1])*sign(s$gap)==s[[paste0("share",j+1)]]))
  }
}
save_comparison(do.call(rbind,cases),"verification/external/68nd0104.tsv")
