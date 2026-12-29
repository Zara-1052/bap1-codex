# 59_masking/bin_overlap.R
# Equalize the two arms' contributions to each two-dimensional bin.
# A bin present in only one arm has no common mass. Keep its rows
# with zero weight so that losses can be inspected after the adjustment.
source("59_masking/rematching.R")
common_mass <- function(x,axis,dc,df) {
  control <- floor(x[[paste0(axis,"_logc")]]/dc)
  change <- floor(x[[paste0(axis,"_logFC")]]/df)
  bin <- paste(control,change)
  start <- x$weight
  totals <- rowsum(cbind(Ac=start*(x$arm=="Ac"),KR=start*(x$arm=="KR")),bin,reorder=FALSE)
  i <- match(bin,rownames(totals))
  shared <- pmin(totals[,"Ac"],totals[,"KR"])
  own <- totals[cbind(i,match(x$arm,colnames(totals)))]
  stopifnot(all(own>0))
  adjusted <- start*shared[i]/own
  amounts <- rowsum(cbind(Ac=adjusted*(x$arm=="Ac"),KR=adjusted*(x$arm=="KR")),bin,reorder=FALSE)
  stopifnot(max(abs(amounts[,"Ac"]-amounts[,"KR"]))<1e-12)
  data.frame(control,change,Ac=totals[i,"Ac"],KR=totals[i,"KR"],shared=shared[i],
             adjusted,row.names=NULL)
}
# The previous calculation subtracted each chromosome total. Here,
# subset the observations and recalculate directly, without refitting.
direct_means <- function(x,w,fields) {
  y <- as.matrix(x[fields])
  averages <- lapply(c("full",autosomes),function(omit) {
    use <- x$chrom!=omit
    stopifnot(sum(w[use])>0)
    colSums(y[use, ,drop=FALSE]*w[use])/sum(w[use])
  })
  ans <- do.call(rbind,averages)
  rownames(ans) <- c("full",autosomes)
  ans
}
# Compute both CDFs at the exact plotted cut points. Include observations
# on the boundary and retain points outside the zoom shown in the figure.
weighted_curves <- function(x,w,meta,arm) {
  cuts <- list(lab_logFC=seq(0,2,length.out=321),total_adult=seq(-40,40,length.out=321))
  dplyr::bind_rows(lapply(names(cuts),function(variable) {
    value <- x[[variable]]
    probability <- vapply(cuts[[variable]],function(t) sum(w[value<=t]),0.0)
    stopifnot(all(diff(probability)>=0))
    data.frame(pair=meta$pair,early=meta$early,arm,variable,cut=cuts[[variable]],cdf=probability)
  }))
}
# Compare both groups in one assignment. The weight before normalizing
# records how much of the original comparison still has a counterpart.
score_bins <- function(x,setting,fields) {
  meta <- data.frame(setting,early=x$early[1],adult=x$adult[1],test_sex=x$test_sex[1],
                     pair=paste0(x$test_sex[1],3L-x$adult[1]))
  weight <- x$weight
  if (setting$adjustment!="original")
    weight <- common_mass(x,setting$axis,setting$bin_logc,setting$bin_logFC)$adjusted
  bin_weights <- data.frame(meta,site=x$site,arm=x$arm,bin_weight=weight,row.names=NULL)
  support <- curves <- changes <- list()
  for (arm in c("Ac","KR")) {
    take <- x$arm==arm & weight>0
    z <- x[take, ]
    mass <- sum(weight[take])
    w <- weight[take]/mass
    changes[[arm]] <- direct_means(z,w,fields)
    support[[arm]] <- data.frame(meta,arm,n=nrow(z),mass,ess=1/sum(w^2),max_weight=max(w),
         below5=sum(z$total_adult< -5-1e-6),above5=sum(z$total_adult>5+1e-6),
         as.list(changes[[arm]][1, ]))
    if (setting$tag=="ub_6" && setting$scenario=="read_only" && setting$adjustment=="original")
      curves[[arm]] <- weighted_curves(z,w,meta,arm)
  }
  changes$difference <- changes$KR-changes$Ac
  list(support=dplyr::bind_rows(support),curves=dplyr::bind_rows(curves),weights=bin_weights,
       estimates=changes,meta=meta)
}
bin_comparison <- function(x,setting) {
  fields <- c("lab_logc","lab_logFC",rematch_dna,
      if (setting$tag=="ub_3") c("full_logc","full_logFC") else c("young_logFC","older_logFC"))
  parts <- split(x,paste(x$early,x$adult,x$test_sex))
  stopifnot(length(parts)==8)
  scored <- lapply(parts,score_bins,setting=setting,fields=fields)
  profiles <- lapply(names(scored),function(key) {
    s <- scored[[key]]
    dplyr::bind_rows(lapply(c("Ac","KR"),function(arm) {
      y <- s$estimates[[arm]]
      data.frame(s$meta,arm,omit=rownames(y),y,row.names=NULL)
    }))
  })
  estimates <- lapply(c("Ac","KR","difference"),function(arm) {
    mean_profile <- Reduce("+",lapply(scored,function(s) s$estimates[[arm]]))/8
    bound <- genomic_interval(mean_profile)
    data.frame(setting,arm,term=bound$measure,value=bound$value,low=bound$lo,high=bound$hi)
  })
  collect <- function(field) dplyr::bind_rows(lapply(scored,"[[",field))
  list(support=collect("support"),curves=collect("curves"),bins=collect("weights"),
       omissions=dplyr::bind_rows(profiles),estimates=dplyr::bind_rows(estimates))
}
