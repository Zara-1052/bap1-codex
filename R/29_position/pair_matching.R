# 29_position/pair_matching.R
# The high side is the more positive H3K36me2 genotype change.
# Each split supplies one disjoint high-low pair per eligible gene.
source("29_position/position_profiles.R")
pair_stages <- c("initial","all")
pair_settings <- function(stage) {
  stopifnot(stage %in% pair_stages)
  markers <- list(sequence=character(),ac="ac",me1="me1",both=c("ac","me1"))
  full <- "both"
  if (stage=="all") {
    markers$activity <- c("ac","ub")
    markers$combined <- c("ac","me1","ub")
    markers$complete <- c("ac","me1","ub","normal")
    full <- "complete"
  }
  grid <- rbind(data.table(rule=names(markers),baseline="none",share_adjustment=names(markers)!="sequence"),
         data.table(rule=full,baseline=rep(c("A","B"),each=2L),share_adjustment=rep(c(FALSE,TRUE),2L)))
  grid[,setting:=paste(rule,baseline,ifelse(share_adjustment,"fractions","raw"),sep="_")]
  setcolorder(grid,c("setting","rule","baseline","share_adjustment"))
  list(terms=markers,grid=grid)
}
pair_fraction <- function(y,h,l) {
  total <- y[h,,drop=FALSE]+y[l,,drop=FALSE]
  value <- y[h,,drop=FALSE]/total
  value[total==0] <- .5
  stopifnot(min(value)>=0,max(value)<=1)
  list(percent=100*value,present=total>0)
}
# The matching design needs both positions. Preserve their
# relative transcriptional order, which determines the sign of
# the near-minus-far contrast in the logistic model.
compact_pair <- function(data,choice) {
  h <- choice$pair$h
  l <- choice$pair$l
  i <- sort(c(h,l))
  stopifnot(length(h)==1451L,length(l)==length(h),!anyDuplicated(i))
  pair <- list(h=match(h,i),l=match(l,i))
  stopifnot(all((h<l)==(pair$h<pair$l)))
  list(d=data$blocks[i],index=i,pair=pair,control=choice$control[i],
       signal=lapply(data$signal,function(y)y[i,,drop=FALSE]))
}
# In a share-adjusted fit, the two selected positions carry
# complementary percentages. Equal means then force the high
# side to average 50% in every matched sample.
matching_columns <- function(compact,plan,markers) {
  fields <- c("midpoint","GC","CG","hidden","unresolved","bp","first","last")
  half <- plan$baseline
  if (half!="none") fields <- c(fields,paste0(c("early_ctrl_","adult_ctrl_"),half))
  for (mark in markers) fields <- c(fields,paste0(mark,c("_ctrl","_effect")))
  core <- features(compact$d,fields,compact$control)
  if (plan$rule=="sequence") return(core)
  extra <- list()
  h <- compact$pair$h
  l <- compact$pair$l
  for (mark in c(if (half!="none") age_names,markers)) {
    y <- compact$signal[[mark]]
    if (mark %in% age_names) y <- y[,halves[[half]][1:2]]
    logs <- historical_log(.025+y)
    for (id in colnames(y)) {
      extra[[paste0(id,"_raw")]] <- y[,id]
      extra[[paste0(id,"_log")]] <- logs[,id]
    }
    if (plan$share_adjustment) {
      share <- pair_fraction(y,h,l)$percent
      for (id in colnames(y)) {
        vector <- numeric(nrow(core))
        vector[h] <- share[,id]
        vector[l] <- 100-share[,id]
        extra[[paste0(id,"_share")]] <- vector
      }
    }
  }
  x <- cbind(core,do.call(cbind,extra))
  stopifnot(!anyDuplicated(colnames(x)),all(is.finite(x)))
  x
}
# Keep the positive pair probability, plus raw and achieved
# covariate differences, so each fit can be inspected directly.
match_pairs <- function(compact,design) {
  fit <- orientation_summary(compact$d,compact$pair,design)
  w <- fit$weights
  h <- compact$pair$h
  l <- compact$pair$l
  stopifnot(max(abs(w[h,1L]-w[l,2L]))<1e-12)
  gap <- as.vector(crossprod(w[,1L]-w[,2L],design))
  share <- endsWith(colnames(design),"_share")
  maximum <- max(c(0,abs(gap[share])))
  stopifnot(maximum<1e-7)
  direct <- colMeans(design[h,,drop=FALSE]-design[l,,drop=FALSE])
  diagnostics <- data.table(variable=colnames(design),unweighted=direct,difference=gap)
  list(mass=w[h,1L],support=fit$info,diagnostics=diagnostics,share_gap=maximum)
}
