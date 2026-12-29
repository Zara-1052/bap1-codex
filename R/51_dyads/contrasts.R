# 51_dyads/contrasts.R
# Weight vectors for the four matched adult strata, F1, F2, M1, M2.
# Multiplication by a 16-vector of measurements gives the signed effect.
sample_unit <- diag(16)
pairs <- sample_unit[13:16,]-sample_unit[9:12,]
adult <- colMeans(pairs)
p12 <- colMeans(sample_unit[5:8,]-sample_unit[1:4,])
maturation <- colMeans(sample_unit[9:12,]-sample_unit[1:4,])
by_batch <- rbind(colMeans(pairs[c(1,3),]),colMeans(pairs[c(2,4),]))
by_sex <- rbind(colMeans(pairs[1:2,]),colMeans(pairs[3:4,]))
both_directions <- function(a,b,disjoint=TRUE) {
  if (disjoint) stopifnot(all(a*b==0))
  (outer(a,b)+outer(b,a))/2
}

# Summation over the 19 autosomes precedes division. Drop a chromosome's
# observations as well as its share of the denominator on each rerun.
pool_chromosomes <- function(rows,packed) {
  terms <- sort(unique(rows$metric),method="radix")
  values <- list()
  for (term in terms) {
    items <- rows[rows$metric==term,]
    items <- items[match(autosomes,items$chrom),]
    stopifnot(identical(items$chrom,autosomes))
    numerators <- lapply(1:19,function(i)
      packed[[items$chrom[i]]][[items$kind[i]]][[items$offset[i]+1L]])
    wide <- do.call(rbind,lapply(numerators,as.vector))
    n <- omit_sum(items$n)
    all <- omit_sum(wide)/n
    values[[term]] <- if (term=="mean") all else array(t(all),dim=c(32,32,20))
  }
  list(header=data.frame(rows[1,c("panel","window","series")],n=n[1],n_site=sum(items$n_site),
                         n_input=sum(items$n_input),row.names=NULL),
       means=values$mean,gram=values[setdiff(names(values),"mean")])
}

# Collect a matrix over one full genome and 19 omissions, with one
# column per fitted quantity. Return one row with named interval limits.
interval_row <- function(x) {
  x <- as.matrix(x)
  stopifnot(nrow(x)==20,!is.null(colnames(x)))
  estimates <- lapply(seq_len(ncol(x)),function(i) {
    column <- genomic_interval(x[,i])
    names(column) <- paste0(colnames(x)[i],c("","_lo","_hi","_omit_min","_omit_max"))
    column
  })
  do.call(cbind,estimates)
}
