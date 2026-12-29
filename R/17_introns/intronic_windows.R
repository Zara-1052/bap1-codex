# 17_introns/intronic_windows.R
# Sum measured tenths into transcription-oriented windows. Used by 17g
# and the external FANS comparison in 17h. Deciles are zero-based.
end_windows <- list(main = list(first = 0:2,last = 7:9),
                    interior = list(first = 1:3,last = 6:8),
                    halves = list(first = 0:4,last = 5:9),
                    outer_fifth = list(first = 0:1,last = 8:9))

# One annotation row per observed gene and tenth. The matrix has measured
# tenths as rows and biological libraries as columns. Keep unrepresented
# regions at zero bp and zero fragments. A minimum opportunity filter is
# applied later. This convention never invents measured DNA percentages.
sum_tenths <- function(annotation,counts,gids,deciles) {
  stopifnot(identical(annotation$GeneID,rownames(counts)),!anyDuplicated(annotation[c("gid","decile")]))
  use <- annotation$decile %in% deciles
  key <- match(annotation$gid[use],gids)
  stopifnot(!anyNA(key))
  totals <- rowsum(cbind(bp = annotation$length[use],counts[use, ,drop = FALSE]),key)
  result <- matrix(0,nrow = length(gids),ncol = ncol(totals),dimnames = list(gids,colnames(totals)))
  result[as.integer(rownames(totals)), ] <- totals
  list(bp = result[,1],counts = result[,-1,drop = FALSE])
}
window_log_counts <- function(counts,prior,size,logarithm = log2) {
  values <- sweep(counts+prior,2,size,"/")
  values[values <= 0] <- NA_real_
  logarithm(values)
}
