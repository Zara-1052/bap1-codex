# 29_me1_design/collection_models.R
# Each fit tests the last design column. The interaction is
# the P78 genotype effect minus the P63 effect. Every other
# fit reports mutant minus control on a log2 scale.
source("shared/precision.R")
me1_root <- "29_me1_design/tables"
me1_input <- function(region) readRDS(file.path(me1_root,paste0(region,"_inputs.rds")))
me1_rules <- c("main","group","collection","interaction","P63","P78")
scales <- c("depth","TMM")
me1_design <- function(s,rule) {
  formula <- switch(rule,main=~date+female+group,group=~group,collection=~date+group,
             interaction=~date+female+group+date:group,P63=~female+group,P78=~group)
  x <- model.matrix(formula,data=s)
  rownames(x) <- s$key
  stopifnot(qr(x)$rank==ncol(x),nrow(x)>ncol(x))
  x
}
# Normalize using the full eligible panel, then filter on
# total signal for this precise set of observed libraries.
contrast_fit <- function(y,meta,region,scale,rule,tag,removed="",strong=TRUE) {
  stopifnot(identical(colnames(y),meta$key))
  depth <- meta$map30
  factor <- if (scale=="TMM") calcNormFactors(y,lib.size=depth) else rep(1,ncol(y))
  effective <- depth*factor
  keep <- rowSums(y)>=15L
  d <- DGEList(y[keep,,drop=FALSE],lib.size=effective)
  design <- me1_design(meta,rule)
  fit <- glmQLFit(d,design=design,legacy=FALSE,robust=TRUE)
  test <- glmQLFTest(fit,coef=ncol(design))$table
  stopifnot(identical(rownames(test),rownames(y)[keep]),all(is.finite(test$PValue)))
  q <- p.adjust(test$PValue,"BH",n=nrow(y))
  above <- rep(NA_real_,length(q))
  if (strong) {
    more <- glmTreat(fit,coef=ncol(design),lfc=.5,null="worst.case")$table
    stopifnot(identical(rownames(test),rownames(more)),all(is.finite(more$PValue)))
    above <- p.adjust(more$PValue,"BH",n=nrow(y))
  }
  name <- paste(region,scale,tag,sep="_")
  v <- test$logFC
  stats <- data.table(model=name,assay=region,norm=scale,design=rule,estimate=tail(colnames(design),1L),
          omit=removed,n=nrow(y),kept=sum(keep),samples=ncol(y),residual_df=nrow(design)-ncol(design),
          dispersion=fit$dispersion,ql_median=median(fit$s2.post),df_prior=median(fit$df.prior),
          median=median(v),median_abs=median(abs(v)),gain=sum(v>0 & q<.05),loss=sum(v<0 & q<.05),
          n_sig=sum(q<.05),gain_half=sum(v>0 & above<.05),loss_half=sum(v<0 & above<.05))
  cat(name,sum(keep),"fits,",sum(q<.05),"calls\n")
  values <- data.table(model=name,id=rownames(test),logFC=v,p=test$PValue,q=q,q_above_half=above)
  offsets <- data.table(model=name,depth,factor,effective)
  offsets[,key:=meta$key]
  list(summary=stats,estimates=values,offsets=offsets,design=design,excluded=rownames(y)[!keep])
}
