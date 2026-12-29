# 29_me1_design/library_panel.R
# Keep the historical 15-digit R export for the original
# normalization and selection decisions, while retaining full
# fitted values in 29md02. Do not round eligibility or labels.
source("29_me1_design/collection_models.R")
source("29_coding/block_measurements.R")
as_transferred <- function(x,fields) {
  formatted <- as.data.frame(lapply(x[,fields,with=FALSE],function(y)sprintf("%.15g",y)),check.names=FALSE)
  x[,(fields):=as.data.table(reparse_decimal(formatted))]
  x
}
me1_models <- function(region) {
  x <- fread(file.path(me1_root,paste0("me1_",region,"_estimates.tsv.gz")),dec=".")
  stopifnot(!anyDuplicated(x,by=c("model","id")))
  as_transferred(x,c("logFC","p","q","q_above_half"))
}
# Return the aligned full roster and explicit masks for all
# positions, the count threshold and the two FDR screens.
me1_selection <- function(region) {
  data <- me1_input(region)
  d <- data$d
  y <- data$counts
  s <- data$meta
  offsets <- fread(file.path(me1_root,paste0("me1_",region,"_offsets.tsv")),dec=".")
  offsets <- as_transferred(offsets,c("effective","factor"))
  norm <- list(raw=rep(1,ncol(y)))
  for (scale in scales) {
    current <- offsets[model==paste(region,scale,"main",sep="_")][match(s$key,key)]
    stopifnot(identical(current$key,s$key),all(current$depth==s$map30))
    adjusted <- current$effective
    norm[[scale]] <- adjusted/exp(mean(log(adjusted)))
  }
  positive <- rowSums(y==0L)==0L
  stopifnot(sum(positive)>1000L)
  z <- log(y[positive,])
  norm$median_ratio <- exp(apply(z-rowMeans(z),2L,median))
  all <- me1_models(region)
  key <- all[model==paste0(region,"_depth_main")][match(d$id,id)]
  tested <- rowSums(y)>=15L
  stopifnot(all(tested==is.finite(key$logFC)))
  prior <- !is.na(d$FDR) & d$FDR<.05 & is.finite(d$Fold)
  selections <- data.table(id=d$id,all=TRUE,tested=tested,archive=prior,
             date_adjusted_calls=is.finite(key$q) & key$q<.05,positive=positive)
  list(x=d,counts=y,samples=s,size=norm,sets=selections,estimates=all)
}
