# 25_assays/excess_share.R
# Carry the sampled territory alongside library shares. The ratio of
# excesses assumes that nonspecific signal follows the given background.
# Near the background expectation even a small mismatch is unstable.
excess_ratio <- function(control,mutant,expected) (mutant-expected)/(control-expected)
positive_log_ratio <- function(numerator,denominator) {
  ratio <- numerator/denominator
  ratio[numerator<=0 | denominator<=0] <- NA_real_
  log2(ratio)
}
# Historical file boundaries used significant digits. Use this only where
# the original downstream computation reread that rounded table.
reported <- function(x,n) {
  good <- !is.na(x)
  x[good] <- as.numeric(sprintf(paste0("%.",n,"g"),x[good]))
  x
}
displayed <- function(d,fields,n) {
  value <- copy(d)
  value[,(fields):=lapply(.SD,reported,n),.SDcols=fields]
  value
}

# One observation per pair with a shared effect and a raw log ratio in
# each class. In depleted quiet chromatin both excesses are negative,
# while their ratio can still be positive.
compare_fractions <- function(control,mutant,territory) {
  expected <- territory[names(control)]
  stopifnot(identical(names(control),names(mutant)),!anyNA(expected))
  ratio <- excess_ratio(control,mutant,expected)
  raw <- positive_log_ratio(mutant,control)
  adj <- positive_log_ratio(ratio,ratio["quiet"])
  enrichment <- control/expected
  data.table(quantity=names(control),ctrl=as.numeric(control),mut=as.numeric(mutant),
             expected=as.numeric(expected),raw=as.numeric(raw),R=as.numeric(ratio),
             R_quiet=unname(ratio["quiet"]),adj=as.numeric(adj),e_ctrl=as.numeric(enrichment),
             stable=as.numeric(enrichment)>=1.5)
}

# Return a matrix of row indices. Holding earlier elements fixed preserves
# the same ordering as enumerating permutations in the original label order.
all_permutations <- function(v) {
  if (length(v)==1L) return(matrix(v,nrow=1L))
  do.call(rbind,lapply(seq_along(v),function(i)cbind(v[i],all_permutations(v[-i]))))
}
within_date_pairs <- function(d,dates=sort(unique(d$date))) {
  blocks <- lapply(dates,function(dt) {
    controls <- d[date==dt & genotype=="ctrl",sample]
    mutants <- d[date==dt & genotype=="mut",sample]
    stopifnot(length(controls)==length(mutants),length(controls)>0L)
    orderings <- all_permutations(mutants)
    lapply(seq_len(nrow(orderings)),function(i)
      data.table(date=dt,ctrl=controls,mut=as.character(orderings[i,])))
  })
  result <- list(data.table())
  for (block in blocks) {
    result <- unlist(lapply(result,function(earlier)
      lapply(block,function(here)rbind(earlier,here))),recursive=FALSE)
  }
  result
}

# Extract a named vector of mean shares from either one preparation or
# the explicit control group to which a test preparation is compared.
mean_profile <- function(d,fields) {
  if (!nrow(d)) stop("Empty profile")
  colMeans(as.matrix(d[,..fields]))
}
