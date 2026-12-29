# 29_ub_dependence/h3k27me3_contrasts.R
# Use the same sixteen H3K27me3 columns at each stage. Each
# comparison has one value per sample. Split choices do not
# increase this sample size.
source("29_ub_dependence/site_definitions.R")
source("29_sides/oriented_me3.R")
exposure_panel <- function(panel) readRDS(file.path(exposure_root,paste0(panel,"_measurements.rds")))
read_assays <- function(assay) readRDS(file.path(exposure_root,paste0(assay,"_readouts.rds")))

# For pooled ratios log the weighted means *after* pooling.
# The stored four levels remain unlogged in that case so the
# ratio can be checked independently from the sample table.
k36_contrasts <- function(level) {
  low <- level[2L,]-level[1L,]
  high <- level[4L,]-level[3L,]
  difference <- high-low
  stopifnot(max(abs(difference-(level[4L,]-level[2L,]-level[3L,]+level[1L,])))<1e-8)
  list(lower_ub=low,higher_ub=high,interaction=difference)
}
estimate_four <- function(signal,w,ids,chrom,metric,draws,model) {
  stopifnot(all(w>=0),max(abs(colSums(w)-1))<1e-8,nrow(w)==length(chrom),ncol(signal)==16L)
  mass <- chromosome_totals(w,chrom,draws)
  stopifnot(min(mass)>0)
  values <- crossprod(w,signal)
  levels <- values
  simulations <- lapply(1:4,function(i)chromosome_totals(signal*w[,i],chrom,draws)/mass[,i])
  if (metric=="ratio") {
    stopifnot(min(values)>0,min(unlist(simulations))>0)
    levels <- log2(values)
    simulations <- lapply(simulations,log2)
  }
  point <- k36_contrasts(levels)
  boot <- list(lower_ub=simulations[[2L]]-simulations[[1L]],higher_ub=simulations[[4L]]-simulations[[3L]])
  boot$interaction <- boot$higher_ub-boot$lower_ub
  estimates <- lapply(names(point),function(contrast) {
    v <- point[[contrast]]
    test <- age_effect(v[1:8],v[9:16])
    ci <- side_age_limits(boot[[contrast]],9:16)
    cbind(model,contrast=contrast,test,ci)
  })
  labels <- data.table(sample=ids,stage=rep(c("P12","adult"),each=8L),
                 condition=rep(rep(c("ctrl","mut"),each=4L),2L),rep=rep(1:4,4L))
  sample <- cbind(model,labels,as.data.table(t(values)),low=point$lower_ub,high=point$higher_ub,
                  difference=point$interaction)
  list(samples=sample,estimates=rbindlist(estimates))
}
# Keep all numeric data and the role of the two per-site
# transformations explicit. Use the 29r12 median denominator
# only where the same normalization was measured.
rates <- function(counts,depth,reference=NULL) {
  cpm <- sweep(counts*1e6,2L,depth,"/")
  values <- list(ratio=cpm,meanlog=historical_log(cpm+.25))
  if (!is.null(reference)) values$relative_level <- sweep(counts,2L,reference,"/")
  values
}
