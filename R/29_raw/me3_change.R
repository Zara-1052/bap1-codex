# 29_raw/me3_change.R
# The last coefficient is always the contrast. It is mutant minus
# control at one age, or the adult contrast minus the P12 contrast.
source("29_raw/me3_panels.R")
me3_design <- function(s,model) {
  if (model=="interaction") {
    # Each collection belongs to one age, so separate intercepts
    # already absorb the mean age difference. Only P12 has both sexes.
    date <- factor(s$collection_date)
    stopifnot(nlevels(date)==5L)
    x <- cbind(model.matrix(~0+date),earlyMale=as.numeric(s$stage=="early" & s$sex=="male"),
         mutant=as.numeric(s$condition=="mut"),extraAdult=as.numeric(s$stage=="adult" & s$condition=="mut"))
    effect <- "extraAdult"
  } else {
    x <- switch(model,date=model.matrix(~date+condition,s),date_sex=model.matrix(~date+sex+condition,s),
                pair=model.matrix(~pair+condition,s),unpaired=model.matrix(~condition,s),
                stop("Unknown design ",model))
    effect <- "conditionmut"
  }
  rownames(x) <- s$key
  stopifnot(qr(x)$rank==ncol(x),ncol(x)<nrow(x),tail(colnames(x),1L)==effect)
  x
}
# One count matrix and exposure vector define a complete test family.
# A row excluded from fitting still counts in the BH denominator.
me3_change <- function(y,s,exposure,model,filter,stage,mode,population,scale) {
  stopifnot(identical(colnames(y),s$key),all(is.finite(exposure)),all(exposure>0))
  x <- me3_design(s,model)
  keep <- switch(filter,pooled=rowSums(y)>=15L,positive=rowSums(y)>0L,
     strict=edgeR::filterByExpr(y,group=s$condition,lib.size=exposure),stop("Unknown filter ",filter))
  if (model=="interaction") {
    keep <- keep & rowSums(y[,s$stage=="early"])>=15L & rowSums(y[,s$stage=="adult"])>=15L
  }
  stopifnot(sum(keep)>100L)
  counts <- edgeR::DGEList(y[keep,,drop=FALSE],lib.size=exposure)
  fit <- edgeR::glmQLFit(counts,design=x,legacy=FALSE,robust=TRUE)
  usual <- edgeR::glmQLFTest(fit,coef=ncol(x))
  # A second test asks whether the effect exceeds one log2 unit.
  # Its FDR is computed separately over the original family.
  large <- edgeR::glmTreat(fit,coef=ncol(x),lfc=1,null="worst.case")
  stopifnot(identical(rownames(usual$table),rownames(y)[keep]),all(is.finite(large$table$PValue)),
        max(abs(large$table$logFC-usual$table$logFC))<1e-5)
  meta <- data.table(stage,mode,population,scale,model,filter)
  result <- as.data.table(usual$table,keep.rownames="landmark")
  result[,FDR:=p.adjust(PValue,method="BH",n=nrow(y))]
  result[,p_twofold:=large$table$PValue]
  result[,fdr_twofold:=p.adjust(p_twofold,method="BH",n=nrow(y))]
  result[,df:=usual$df.total]
  result[,ql:=fit$s2.post]
  counts <- result[,.(n_total=nrow(y),positive=sum(logFC>0),
       gain=sum(logFC>0 & FDR<.05),loss=sum(logFC<0 & FDR<.05),
       gain2=sum(logFC>0 & fdr_twofold<.05),loss2=sum(logFC<0 & fdr_twofold<.05))]
  qc <- cbind(meta,panel_diagnostics(fit,usual),counts)
  list(table=cbind(meta,result),qc=qc,design=x,exposure=exposure,excluded=rownames(y)[!keep])
}
save_changes <- function(results,name) {
  tables <- rbindlist(lapply(results,"[[","table"))
  qc <- rbindlist(lapply(results,"[[","qc"))
  saveRDS(results,file.path(raw_space,paste0(name,".rds")))
  write_me3_results(tables,paste0(name,".tsv.gz"))
  write_me3_results(qc,paste0(name,"_qc.tsv"))
  cat("Saved",length(results),"models and",nrow(tables),"tested rows for",name,"\n")
}
