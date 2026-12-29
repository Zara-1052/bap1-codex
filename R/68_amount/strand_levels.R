# 68_amount/strand_levels.R
# Estimate the two strands of one biological sample separately.
source("68_sites/linked_counts.R")
nano_metrics <- c("T","M","H","untyped","valid","failed","no_call","different","deleted","min_H","max_H")
nano_outcomes <- c(nano_metrics,"amount","composition","share","share_weighted")
tech_ids <- paste0("tech_",library_ids)
lab_ids <- c("P12_control","P12_mutant","adult_control","adult_mutant")
amount_tables <- "68_amount/tables"

# Zero is an algebraic placeholder only when the denominator is zero.
# For the share regression these records have exactly zero weight.
ratio_or_zero <- function(numerator,denominator) {
  result <- numerator/denominator
  result[denominator<=0] <- 0
  result
}
# Input columns are raw counts on one strand. Rates use valid calls
# for DNA, valid plus failed for failure, and all attempts for the
# other three exclusions. min_H and max_H bound confidence failures.
strand_rates <- function(counts) {
  h <- counts[,1]
  m <- counts[,2]
  valid <- h+m+counts[,3]
  base <- valid+counts[,5]
  attempts <- base+counts[,4]+counts[,6]+counts[,7]
  stopifnot(all(valid>0))
  cbind(T=(h+m)/valid,M=m/valid,H=h/valid,untyped=0,valid=valid,
        failed=counts[,5]/base,no_call=counts[,7]/attempts,different=counts[,6]/attempts,
        deleted=counts[,4]/attempts,min_H=h/base,max_H=(h+counts[,5])/base)
}
# Input rows are sites and columns are lab pools. Take the arithmetic
# mean across pools, weighting each pool equally regardless of depth.
# The last six columns have no evoC measurement and are omitted at export.
laboratory_rates <- function(raw,idx,pools) {
  t <- raw[idx,pools,"total",drop=FALSE]
  h <- raw[idx,pools,"H",drop=FALSE]
  m <- raw[idx,pools,"M",drop=FALSE]
  v <- t+raw[idx,pools,"C",drop=FALSE]
  stopifnot(min(v)>0L,all(m+h<=t))
  y <- matrix(0,length(idx),length(nano_metrics),dimnames=list(NULL,nano_metrics))
  y[,1:5] <- cbind(rowMeans(t/v),rowMeans(m/v),rowMeans(h/v),rowMeans((t-m-h)/v),rowMeans(v))
  y
}
# Keep the orientation of the DNA in mm10. Use the forward lookup
# on the reverse complement as in the historical strand regression.
sequence_matrix <- function(profile,code,kind,version="primary") {
  scores <- profile$profiles
  if (kind=="dyad") {
    style <- if (version=="geometric") "geometric" else "primary"
    lookup <- scores[style,,]
  } else {
    stopifnot(kind=="strand")
    lookup <- scores["forward",,]-scores["forward",profile$complement+1L,]
    stopifnot(max(abs(lookup[,8:9]))<1e-10)
  }
  rownames(lookup) <- NULL
  lookup[code+1L,,drop=FALSE]
}
