# 65_histones/06_development/fixed_contrasts.R
# Shared developmental contrasts. The full-peak adult opportunity
# and context are attributes of the developmental parent even when
# the outcome is measured only at its summit.

attach_opportunity <- function(counts,pairs) {
  index <- match(counts$dev_id,pairs$dev_id)
  stopifnot(!anyNA(index),!anyDuplicated(pairs$dev_id),identical(counts$state,pairs$state[index]),
            identical(counts$group,pairs$group[index]))
  cbind(counts,pairs[index,c("adult_any","adult_paired","pair_id","pair_label","pair_logFC")])
}
population_masks <- function(d) {
  list(all=rep(TRUE,nrow(d)),ac_only=d$state=="ac_only",me3_only=d$state=="me3_only",
       neither=d$state=="neither",paired=d$adult_paired,no_adult_test=!d$adult_any)
}
# The comparison includes below-threshold peaks except for up_vs_dn.
group_masks <- function(d,key) {
  gain <- d$group=="up"
  loss <- d$group=="dn"
  switch(key,up=list(group=gain,others=!gain),dn=list(group=loss,others=!loss),
         up_vs_dn=list(group=gain,others=loss))
}
# Match columns one for one. Each control has an age-, sex- and
# collection-matched mutant. The numbering comes from public labels.
sample_order <- function(samples,series) {
  index <- switch(series,lab_six=samples$reference=="lab",
    lab_three=samples$reference=="lab" & samples$pair %in% c(1,2,6),
    full_three=samples$reference=="full")
  m <- samples[index,]
  m <- m[order(m$condition,m$pair),]
  a <- m[m$condition=="control",]
  b <- m[m$condition=="mutant",]
  stopifnot(!anyDuplicated(a$pair),identical(a$pair,b$pair),all(a$age==b$age),
            all(a$sex==b$sex),all(a$collection_date==b$collection_date))
  m
}
relative_counts <- function(d,samples) {
  sweep(1e6*as.matrix(d[samples$sample]),2,samples$unique,"/")
}
