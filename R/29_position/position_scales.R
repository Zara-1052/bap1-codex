# 29_position/position_scales.R
# Reuse the same block-pairing and orientation rules on three
# alternative measures of H3K36me2. All keep original row order.
source("29_position/pair_effects.R")
source("29_position/count_ties.R")
scales <- c("usual","pure_log","rank")
scale_root <- file.path(position_root,"exposure")
scale_file <- function(version="common") {
  file.path(if (version=="common") scale_root else file.path(scale_root,"earlier"),"position_scales_")
}
mid_percentile <- function(x) (rank(x,ties.method="average")-.5)/length(x)
k36_scale <- function(values,method) {
  stopifnot(min(values)>0)
  switch(method,usual=historical_log(1+values),pure_log=historical_log(values),
         rank=apply(values,2L,mid_percentile))
}
rounded_change <- function(x) round(x*1e10)/1e10
# Select extreme changes, then match orientation using only
# another pair's control levels and position and sequence terms.
fit_scale <- function(d,values,index) {
  choice <- nominate_blocks(list(blocks=d,logs=list(k36=values)),"internal","k36",index)
  fields <- c("midpoint","GC","CG","hidden","unresolved","bp","first","last")
  x <- features(d,fields,choice$control)
  fit <- orientation_summary(d,choice$pair,x)
  h <- choice$pair$h
  l <- choice$pair$l
  w <- fit$weights[h,1L]
  list(choice=choice,h=h,l=l,weight=w,info=fit$info,
       gap=choice$assigned[h]-choice$assigned[l],
       validation=choice$validation[h]-choice$validation[l])
}
# Recover the original integer fragments from density and
# check the inverse operation against direct block counts.
age_counts <- function(data) {
  units <- data$blocks
  answer <- list()
  for (age in age_names) {
    meta <- data$samples[[age]]
    rate <- data$signal[[age]]
    file <- file.path(study_tables,paste0("me1_blocks_",age,"_counts.tsv.gz"))
    q <- fread(file)[mode=="map30"]
    stopifnot(all(q$block==units$block & q$bp==units$bp))
    counts <- as.matrix(q[,meta$key,with=FALSE])
    restored <- sweep(rate,2L,meta$map30,"*")*units$bp/1e9
    stopifnot(max(abs(restored-round(restored)))<1e-6,all(counts==round(restored)))
    answer[[age]] <- counts
  }
  answer
}
