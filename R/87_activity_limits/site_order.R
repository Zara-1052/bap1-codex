# 87_activity_limits/site_order.R
# Weighted chance that a high site outranks a low one. Collapse
# sites with tied counts, then assign half of each tie to either order.
chance_higher <- function(count,w) {
  stopifnot(all(count>=0),all(count==as.integer(count)))
  mass <- rowsum(w,count,reorder=TRUE)
  low_below <- cumsum(mass[,2])-mass[,2]/2
  sum(mass[,1]*low_below)
}
evaluate_sites <- function(n,w,m,rank=TRUE) {
  keep <- rowSums(w)>0
  y <- n[keep,,drop=FALSE]
  weights <- w[keep,,drop=FALSE]
  out <- measured(y,weights,m)$summary
  if (rank) {
    chance <- apply(y,2,chance_higher,w=weights)
    ctrl <- m$genotype=="ctrl"
    effect <- contrast(chance,m)
    out$prob_ctrl <- mean(chance[ctrl])
    out$prob_mut <- mean(chance[!ctrl])
    out$prob_diff <- effect$delta
    out$prob_lower <- effect$lo
    out$prob_upper <- effect$hi
  }
  out
}
