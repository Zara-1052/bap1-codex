# 45_acquisition/genomic_intervals.R
# Compute full-genome and leave-one-autosome-out means from chromosome
# numerators and denominators. Reindex absent chromosomes to zero, even
# for uncommon classes that appear on very few chromosomes.
autosomes <- paste0("chr",1:19)
jack_totals <- function(x) {
  x <- as.matrix(x)
  stopifnot(nrow(x)==19)
  total <- colSums(x)
  out <- rbind(total,-sweep(x,2L,total,"-"))
  rownames(out) <- c("full",autosomes)
  out
}
fill_autosomes <- function(rows, fields) {
  i <- match(rows$chrom,autosomes)
  stopifnot(!anyNA(i),!anyDuplicated(i))
  x <- matrix(0,19L,length(fields),dimnames=list(autosomes,fields))
  x[i, ] <- as.matrix(rows[fields])
  x
}
# Fixed measured animals and fixed analysis parameters. Assess the
# variability in the genomic contribution via the 19 chromosome omissions.
genomic_interval <- function(estimates) {
  estimates <- as.matrix(estimates)
  stopifnot(nrow(estimates)==20L)
  omit <- estimates[-1,,drop=FALSE]
  se <- sqrt(18/19 * colSums(sweep(omit,2L,colMeans(omit))^2))
  half <- qt(.975,18) * se
  value <- estimates[1, ]
  data.frame(measure=colnames(estimates),value,lo=value-half,hi=value+half,row.names=NULL)
}
# One list entry per discovery assignment. Compute a matched difference
# within each assignment before averaging. Do not treat assignments as n=4.
fold_interval <- function(estimates) {
  stopifnot(length(estimates)==4,all(vapply(estimates,nrow,0L)==20L))
  mean <- Reduce("+",estimates) / 4
  result <- genomic_interval(mean)
  full <- do.call(rbind,lapply(estimates,function(x) x[1,,drop=FALSE]))
  result$min_split <- apply(full,2L,min)
  result$max_split <- apply(full,2L,max)
  result
}

# Return denominators and estimates for one group and one split. A group
# with no observations after omission has an undefined estimate there.
fold_totals <- function(rows, measures, unit) {
  sums <- jack_totals(fill_autosomes(rows,c(tile_units,measures)))
  denominator <- sums[,unit]
  mean <- sums[,measures,drop=FALSE] / ifelse(denominator>0,denominator,NA_real_)
  list(mean=mean,counts=sums[,tile_units,drop=FALSE],numerator=sums[,measures,drop=FALSE])
}
