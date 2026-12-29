# 29_coding/gene_comparisons.R
# Load eligible rows before imposing a model-specific coverage cutoff.
# A missing reported flag means the reciprocal mapping was ambiguous
# or absent. It must not enter either reported or missing strata.
source("29_coding/gene_regions.R")
primary_model <- "coding_map30_depth_main"
coding_tables <- "29_coding/tables"
gene_table <- function(label,model=primary_model) {
  folder <- if (label=="ub") file.path(coding_tables,"extension") else coding_tables
  if (startsWith(model,"ref_")) {
    parent <- fread(file.path(coding_tables,"coding_references.tsv.gz"),na.strings="NA")
    d <- if (startsWith(model,"ref_clean")) parent[eligible==TRUE] else parent[reported==TRUE]
  } else d <- fread(file.path(coding_tables,"coding_genes.tsv.gz"),na.strings="NA")[eligible==TRUE]
  prefix <- file.path(folder,paste0("coding_",label,"_"))
  which_model <- model
  fits <- fread(paste0(prefix,"models.tsv.gz"))[model==which_model]
  counts <- fread(paste0(prefix,"overview.tsv"))[model==which_model]
  stopifnot(nrow(counts)==1L,nrow(d)==counts$n,nrow(fits)==counts$fitted,!anyDuplicated(fits$id),
            all(fits$id %in% d$id),sum(fits$logFC>0 & fits$q<.05)==counts$gain,
            sum(fits$logFC<0 & fits$q<.05)==counts$loss)
  merge(d,fits,by="id",all.x=TRUE,sort=FALSE)
}

gene_populations <- function(x) {
  expressed <- x$expressed
  long <- x$gene_bp>=100000L
  yes <- x$reported %in% TRUE
  no <- x$reported %in% FALSE
  list(all=x$eligible,intact=x$intact,partial= !x$intact,no_coding_overlap= !x$overlapping_gene,
       matched_ref_reported=yes,matched_ref_missing=no,in701=x$in_701,paired_rna=x$paired_rna,
       expressed=expressed,expressed_intact=expressed & x$intact,long=long,long_expressed=long & expressed,
       long_expressed_absent=long & expressed & no,long_expressed_present=long & expressed & yes,
       long_expressed_effect_down=long & expressed & x$adult_lfc< -.5,
       long_expressed_effect_up=long & expressed & x$adult_lfc>.5,
       long_expressed_unresolved=long & expressed & abs(x$adult_lfc)<=.5,short_expressed= !long & expressed)
}

# Leave one chromosome out of both the slope and the reference mean.
# Prediction R2 uses pooled error over held-out observations, unlike
# r-squared in the entire sample. The interval uses chromosome jackknife
# variability on the original correlation scale.
gene_association <- function(x,y,chrom) {
  stopifnot(all(is.finite(x+y)),sd(x)>0,sd(y)>0,uniqueN(chrom)>=5L)
  by_chr <- sort(unique(chrom),method="radix")
  predictions <- baseline <- rep(NA_real_,length(y))
  deleted <- list()
  for (chr in by_chr) {
    keep <- chrom!=chr
    fit <- lm.fit(cbind(1,x[keep]),y[keep])
    predictions[!keep] <- fit$coefficients[1]+x[!keep]*fit$coefficients[2]
    baseline[!keep] <- mean(y[keep])
    deleted[[chr]] <- data.table(held=chr,n=sum(!keep),intercept=fit$coefficients[1],
      slope=fit$coefficients[2],mse=mean((y[!keep]-predictions[!keep])^2),
      baseline_mse=mean((y[!keep]-baseline[!keep])^2),
      pearson=cor(x[keep],y[keep]),rho=cor(x[keep],y[keep],method="spearman"))
  }
  folds <- rbindlist(deleted)
  n <- length(by_chr)
  interval <- function(r,d) r+c(-1,1)*qt(.975,n-1L)*sqrt((n-1L)/n*sum((d-mean(d))^2))
  r <- cor(x,y)
  rho <- cor(x,y,method="spearman")
  ci <- interval(r,folds$pearson)
  rank_ci <- interval(rho,folds$rho)
  summary <- data.table(n=length(x),n_chr=n,pearson=r,low=ci[1],high=ci[2],r2=r^2,
    rho=rho,rho_low=rank_ci[1],rho_high=rank_ci[2],x_median=median(x),y_median=median(y),
    opposite=sum(x*y<0),same=sum(x*y>0),R2cv=1-sum((y-predictions)^2)/sum((y-baseline)^2),
    min_slope=min(folds$slope),max_slope=max(folds$slope))
  list(summary=summary,folds=folds,prediction=predictions,baseline=baseline)
}
