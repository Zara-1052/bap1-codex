# 73_prefix_comparisons/transfer_groups.R
# Anchor tail selection to the original zero-based vM25 gene IDs.
source("72_tet_changes/gene_groups.R")
transfer_tables <- "73_prefix_comparisons/tables"
transfer_panel <- function() readRDS(file.path(transfer_tables,"eligible_genes.rds"))
transfer_pairs <- function() readRDS(file.path(transfer_tables,"gene_pairs.rds"))

# Right-closed bins share a cut point with the lower group. Exact
# equality of adjacent quantiles invalidates the requested split.
cut_gene_values <- function(x,number) {
  boundaries <- quantile(x,seq(0,1,length.out=number+1L),names=FALSE,type=7L)
  if (anyDuplicated(boundaries)) stop("Repeated gene cut at ",boundaries[anyDuplicated(boundaries)])
  inner <- boundaries[-c(1L,length(boundaries))]
  list(code=findInterval(x,inner,left.open=TRUE),breaks=boundaries,
       at_edge=vapply(boundaries,function(b) sum(x==b),integer(1)))
}
# The lower quarter has the most negative Bap1 mutant minus control
# 5hmCG change. Assign equal numbers to each tail, breaking ties
# by panel order. The held-out change never enters this ordering.
gene_tails <- function(panel,train,hold) {
  index <- panel$id+1L
  panel$train <- train$baKO_h[index]
  panel$test <- hold$baKO_h[index]
  panel$train_pc <- train$pcKO_h[index]
  panel$test_pc <- hold$pcKO_h[index]
  panel$gc_base <- train$aC_h[index]
  panel$pc_base <- train$wt_h[index]
  stopifnot(!anyNA(panel$train),!is.unsorted(index),!anyDuplicated(index))
  by_cell <- split(seq_len(nrow(panel)),panel$group)
  panel$rank_in_cell <- panel$size <- integer(nrow(panel))
  for (i in by_cell) {
    panel$rank_in_cell[i] <- rank(panel$train[i],ties.method="first")
    panel$size[i] <- length(i)
  }
  take <- panel$size %/% 4L
  panel$tail <- ifelse(panel$rank_in_cell<=take,"strong_loss",
                   ifelse(panel$rank_in_cell>panel$size-take,"weak_loss","middle"))
  tab <- table(panel$group,panel$tail)
  stopifnot(all(tab[,"strong_loss"]==tab[,"weak_loss"]))
  panel
}

# Use the training measurements only. The two lab signals for each
# age are averages across mutant and control, so this matching choice
# can attenuate true Bap1 effects as well as baseline differences.
matching_features <- function(panel,train) {
  t <- train[panel$id+1L, ]
  data.frame(log_length=log(panel$length),log_density=log(panel$n/panel$length),
       log_gc=log1p(panel$gc56),log_pc=log1p(panel$pc56),
       wt_m=t$wt_m,wt_h=t$wt_h,p7_m=t$p7_m,p7_h=t$p7_h,
       a_m=(t$aC_m+t$aK_m)/2,a_h=(t$aC_h+t$aK_h)/2,
       e_m=(t$eC_m+t$eK_m)/2,e_h=(t$eC_h+t$eK_h)/2)
}
