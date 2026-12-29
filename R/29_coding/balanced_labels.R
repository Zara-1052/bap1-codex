# 29_coding/balanced_labels.R
# Enumerate every distinct choice of mutant libraries preserving each
# stratum's case count, in the historical lexical stratum order.
alternative_labels <- function(samples,fields) {
  n <- nrow(samples)
  mutant <- samples$condition=="mut"
  stopifnot(n%%2L==0L,identical(mutant,seq_len(n)>n/2L))
  groups <- samples[,.(positions=list(.I)),by=fields]
  setorderv(groups,fields)
  allowed <- lapply(groups$positions,function(i) {
    stopifnot(2L*sum(mutant[i])==length(i))
    combn(i,length(i)/2L,simplify=FALSE)
  })
  grid <- expand.grid(rev(lapply(allowed,seq_along)))
  grid <- as.matrix(grid[,rev(seq_along(allowed)),drop=FALSE])
  yes <- matrix(FALSE,nrow(grid),n)
  for (i in seq_len(nrow(grid))) {
    take <- unlist(lapply(seq_along(allowed),function(j) allowed[[j]][[grid[i,j]]]))
    yes[i,take] <- TRUE
  }
  stopifnot(all(rowSums(yes)==sum(mutant)),all(yes==!yes[nrow(yes):1,,drop=FALSE]))
  labels <- data.table(code=apply(yes,1L,function(k) paste(ifelse(k,"M","C"),collapse="")),
      retained_mutants=rowSums(yes[,mutant,drop=FALSE]),
      original=apply(yes,1L,function(k) all(k==mutant)))
  stopifnot(!anyDuplicated(labels$code),sum(labels$original)==1L)
  list(labels=labels,coefficients=(2*yes-1)/sum(mutant))
}
# The observed value is one of the enumerated assignments and ties
# at 1e-9 count as at least as extreme in either direction.
label_extremes <- function(assay,measure,original,effects) {
  actual <- effects[original]
  stopifnot(length(actual)==1L)
  data.table(assay,measure,actual,n=length(effects),
       lower_or_equal=sum(effects<=actual+1e-9),upper_or_equal=sum(effects>=actual-1e-9),
       abs_at_least=sum(abs(effects)>=abs(actual)-1e-9),minimum=min(effects),maximum=max(effects))
}
