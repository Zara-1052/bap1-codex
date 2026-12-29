# 29_me1_design/effect_comparisons.R
# Match on region ID *before* requiring two complete fits.
source("29_me1_design/library_panel.R")
fit_profiles <- function(region) {
  panel <- me1_input(region)
  estimates <- me1_models(region)
  d <- panel$d
  stopifnot(!anyDuplicated(d$id),all(estimates$id %in% d$id))
  models <- split(estimates,by="model")
  names(models) <- substring(names(models),nchar(region)+2L)
  profiles <- lapply(models,function(x) {
    stopifnot(!anyDuplicated(x$id),nrow(x)>10000L)
    x[match(d$id,id)]
  })
  profiles$archive <- d[,.(id,logFC=Fold,q=FDR)]
  list(d=d,profiles=profiles,y=panel$counts,s=panel$meta)
}
# Calculate the same five comparisons after dropping a whole
# chromosome. No sample or interval is exchanged between models.
model_agreement <- function(x,y,chrom) {
  measure <- function(a,b) c(pearson=cor(a,b),spearman=cor(a,b,method="spearman"),
        agreement=mean(a*b>0),mean_abs=mean(abs(a-b)),mean_shift=mean(b-a))
  estimate <- measure(x,y)
  labels <- sort(unique(chrom),method="radix")
  omitted <- vapply(labels,function(chr)measure(x[chrom!=chr],y[chrom!=chr]),estimate)
  n <- length(labels)
  radius <- qt(.975,n-1L)*sqrt((n-1L)/n*rowSums((omitted-rowMeans(omitted))^2))
  values <- c(estimate,setNames(estimate-radius,paste0(names(estimate),"_low")),
            setNames(estimate+radius,paste0(names(estimate),"_high")))
  list(summary=as.data.table(as.list(values)),drop=cbind(chrom=labels,as.data.table(t(omitted))))
}
# A direction is defined only when the source calls it. Count
# missing low-count observations separately in each later target.
selected_calls <- function(profiles,norm) {
  records <- list()
  for (label in c("main","P63","P78","archive","group")) {
    key <- if (label=="archive") label else paste(norm,label,sep="_")
    model <- profiles[[key]]
    for (direction in c("gain","loss")) {
      sign <- if (direction=="gain") 1 else -1
      use <- which(model$q<.05 & model$logFC*sign>0)
      if (length(use))
        records[[length(records)+1L]] <- list(label=label,direction=direction,sign=sign,use=use)
    }
  }
  records
}
# The last two P78 male pairs permit either crossing of the
# control indices. At a single date the mean change is invariant.
# Preserve the two arithmetic orders before tying roundoff.
paired_changes <- function(y,offset) {
  z <- historical_log(sweep(y+.5,2L,offset,"/"))
  early <- z[,5:6]-z[,1:2]
  late <- z[,7:8]-z[,3:4]
  reverse <- z[,7:8]-z[,4:3]
  averages <- cbind(rowMeans(early),rowMeans(late))
  check <- cbind(rowMeans(z[,5:6])-rowMeans(z[,1:2]),rowMeans(reverse))
  stopifnot(max(abs(averages-check))<1e-12)
  before <- cbind(early,late,reverse,averages)
  colnames(before) <- c("P63_male","P63_female","P78_3","P78_4","P78_m3_c4","P78_m4_c3","P63","P78")
  after <- before
  after[abs(after)<1e-12] <- 0
  list(before=before,after=after,check=check,failed=abs(averages-check)>1e-7*abs(check))
}
