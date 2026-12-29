# 65_methylation_context/balanced_splits.R
# Every four-against-four comparison occurs with its reverse. Keep the
# sign containing the first pool as positive for absolute effects.
source("65_methylation_context/information.R")
balanced_splits <- function(meta) {
  terms <- pool_contrasts(meta)
  positive <- combn(1:8,4)
  positive <- positive[,positive[1,]==1L]
  panel <- apply(positive,2,function(i) ifelse(seq_len(8) %in% i,1,-1))
  labels <- vapply(seq_len(ncol(panel)),function(j) {
    matching <- which(abs(crossprod(panel[,j],terms))==8)
    if(length(matching)) colnames(terms)[matching] else NA_character_
  },character(1))
  text <- apply(positive,2,function(i)
    paste(sub("evoC-Bap1-","",meta$sample_id[i],fixed=TRUE),collapse=","))
  contribution <- as.vector(crossprod(panel,terms[,"G"])/8)
  stopifnot(ncol(panel)==35L,sum(!is.na(labels))==7L,sum(contribution==0)==18L,
            sum(abs(contribution)==.5)==16L)
  info <- data.frame(partition=seq_len(35)-1L,label=labels,plus_pools=text,
                     genotype_loading=contribution)
  list(design=panel,info=info)
}
# Every entry is a pool mean difference in the units of the input.
split_effects <- function(y,splits) {
  vapply(seq_len(35),function(i) {
    pos <- splits$design[,i]>0
    average_four(y[,pos])-average_four(y[,!pos])
  },numeric(nrow(y)))
}
# Retain the original tie ordering in the first review. The second
# review gave equal values the best rank at that value. Both are saved.
review_rank <- function(x) {
  np <- reticulate::import("numpy",convert=FALSE)
  index <- as.integer(array_from_file(np$argsort(-x)))+1L
  match(seq_along(x),index)
}
# Use exact coordinates on both sides. The v2 extract order is leftmost
# in this join, whereas v4 matched on the BED's first occurrence.
tested_fractions <- function(ctx,mark,bed) {
  data <- regional_extract(ctx,mark)
  key <- arm_key(data$rows)
  i <- which(!duplicated(key) & key %in% arm_key(bed))
  stopifnot(!anyDuplicated(key[i]))
  list(rows=data$rows[i,],fraction=data$fraction[i,,drop=FALSE],index=i)
}
