# 29_parmar_method/adult_comparisons.R
# Each fit uses a separate variance estimate and multiple-testing
# family. Results retain the original order, including duplicate
# coordinates identified by .1, .2, ... in order of appearance.
source("29_parmar_method/moderated_effects.R")
region_id <- function(x) make.unique(paste0(x$chrom,":",x$start,"-",x$end))

# Estimate mutant minus control with the 12 adult samples unpaired.
# A row without a measurement in one genotype has no estimable
# coefficient. It remains in the table and may have an infinite ratio.
adult_effect <- function(x,design) {
  stopifnot(identical(colnames(x),rownames(design)),!anyDuplicated(rownames(x)),!anyNA(x))
  contrast <- limma::makeContrasts(mut-ctrl,levels=design)
  tested <- moderated_effect(log_signal(x),design,contrast)
  ratio <- log_ratio_of_means(x,design[,"mut"]==1)
  tested[,c("region","FC_ratio_of_means","n_zero"):=list(rownames(x),ratio,rowSums(x<=0))]
  tested[,significant:=!is.na(adj.P.Val) & adj.P.Val<.05]
  tested[,decision:=fifelse(is.na(adj.P.Val),"untested",
    fifelse(!significant,"no call",fifelse(FC_ratio_of_means<0,"down",
       fifelse(FC_ratio_of_means>0,"up","tie"))))]
  tested[,strong:=significant & abs(FC_ratio_of_means)>=log2(1.5)]
  tested
}

# The first review used direction from the plotted ratio. Preserve
# the coefficient definition separately for the later verification.
call_summary <- function(d,x,panel,label) {
  control <- startsWith(colnames(x),"Ctrl")
  stopifnot(identical(d$region,rownames(x)))
  ratio_sums <- log2(sum(x[,!control])/sum(x[,control]))
  d[,.(regions=panel,scale=label,n_tested=sum(!is.na(adj.P.Val)),
        n_rows_with_zero=sum(n_zero>0),down_adjP05=sum(decision=="down"),
        up_adjP05=sum(decision=="up"),down_adjP05_FC1.5=sum(decision=="down" & strong),
        up_adjP05_FC1.5=sum(decision=="up" & strong),
        median_FC_ratio_of_means=median(FC_ratio_of_means,na.rm=TRUE),
        frac_FC_negative=mean(FC_ratio_of_means<0,na.rm=TRUE),
        median_limma_logFC=median(logFC,na.rm=TRUE),
        aggregate_log2_ratio_of_sums=ratio_sums,prior_df=prior_df[1],s2_prior=s2_prior[1])]
}
coefficient_summary <- function(d,x,panel,label) {
  first <- call_summary(d,x,panel,label)
  data.table(set=panel,scale=label,n_tested=first$n_tested,
      down=sum(d$significant & d$logFC<0),up=sum(d$significant & d$logFC>0),
      down_1.5x=first$down_adjP05_FC1.5,up_1.5x=first$up_adjP05_FC1.5,
      median_FC=first$median_FC_ratio_of_means,frac_FC_neg=first$frac_FC_negative,
      median_limma_logFC=first$median_limma_logFC,log2_ratio_summed=first$aggregate_log2_ratio_of_sums)
}

# Return rows in the original BED order and scale each library
# by its reciprocal readable total, centered at the geometric mean.
plot_matrix <- function(signal,regions,panel) {
  i <- which(regions$set==panel & regions$keep)
  x <- signal[i,,drop=FALSE]
  rownames(x) <- region_id(regions[i])
  x
}

