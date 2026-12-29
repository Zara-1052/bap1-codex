# 29_contacts/neighbor_precision.R
# The original focal and response fields used float32, unlike the
# partner columns and forecasts. Recreate their arithmetic explicitly.
source("shared/measurements.R")
# Sum repeated group entries in input order. Keep the compensated
# addition within each group at the original single precision.
group_sum_single <- function(x,id) {
  rows <- split(seq_along(id),id)
  sizes <- lengths(rows)
  total <- residual <- numeric(length(rows))
  by_depth <- split(seq_along(id),sequence(sizes))
  ordered <- unlist(rows,use.names=FALSE)
  groups <- rep.int(seq_along(rows),sizes)
  for (i in by_depth) {
    j <- groups[i]
    term <- float32(x[ordered[i]]-residual[j])
    updated <- float32(total[j]+term)
    residual[j] <- float32(float32(updated-total[j])-term)
    total[j] <- updated
  }
  total
}
# At the final sum over the observed chromosomes and when combining
# model errors the source used the native NumPy float32 reduction.
np <- reticulate::import("numpy",convert=FALSE)
sum_single <- function(v) as.numeric(reticulate::py_to_r(np$sum(np$asarray(v,dtype="float32"))))
