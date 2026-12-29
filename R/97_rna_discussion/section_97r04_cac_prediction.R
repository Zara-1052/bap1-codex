# 97_rna_discussion/section_97r04_cac_prediction.R
# How much prediction of GST change does the CAC measurement add?
# Unit    One interval held out with its entire chromosome.
# Inputs  66l4 GST intervals, 66g2 features, 66q6 original predictor names.
# Outputs 97_rna_discussion/tables/gst_{eligibility.tsv.gz,predictions.rds,
#         model_scores.tsv,score_change.tsv,chromosome_errors.tsv}.
# From research/R in mariner_env run   Rscript 97_rna_discussion/section_97r04_cac_prediction.R

suppressPackageStartupMessages(library(data.table))
source("66_noncg/prediction_inputs.R")
source("66_noncg/chromosome_prediction.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "97_rna_discussion/tables"
input <- "66_noncg/tables"
observations <- readRDS(file.path(input,"GST401_inputs.rds"))
legacy <- readRDS(file.path(input,"legacy_predictors.rds"))$change$both
marks <- paired_columns("adult",pilot_histones)
features <- read_features("GST401",c("row","GCpct","nref",marks))
i <- match(observations$row,features$row)
stopifnot(!anyNA(i),!anyDuplicated(features$row),!anyDuplicated(observations$row))
d <- cbind(observations,features[i,!"row"])

# 1. The updated comparison contains two CG changes, their densities,
# sequence, coverage and paired change and level measurements of seven
# chromatin signals. CAC sequence count can enter before CAC modification.
d[,common:=fifelse(is.na(cg_coverage),0,cg_coverage)]
for (name in c("adult_mCG_diff","adult_hCG_diff")) {
  # A window with zero reference CpGs has no possible CpG contribution.
  # Preserve missingness when a reference CpG exists but was unmeasured.
  delta <- ifelse(d$nref==0L,0,d[[name]])
  density <- float32(delta*10)*d$nref/d$width
  d[,(paste0(name,c("_full","_sites"))):=.(delta,density)]
}
updated <- c("GCpct","nref","common","n_CAC","adult_mCG_diff_full","adult_mCG_diff_sites",
             "adult_hCG_diff_full","adult_hCG_diff_sites",marks)
models <- list(old=legacy,new=updated,new_CAC=c(updated,"CAC_delta"),
               new_CH=c(updated,"CA_delta","CAC_delta","CTC_delta","CC_delta"))
print(setdiff(models$new_CAC,models$new))

# 2. All four models use the same eligible intervals. This adds signal
# and completeness checks after the raw direction comparison in 97r03.
variables <- unique(unlist(models,use.names=FALSE))
d[,complete_predictors:=complete.cases(.SD),.SDcols=variables]
d[,used:=signal_ok & complete_predictors]
flagged <- d[,.(chr,start,end,row,group,Fold,fold5,CAC_n,signal_ok,complete_predictors,used)]
print(flagged[,.N,by=.(group,used,signal_ok,complete_predictors)])
stopifnot(!anyNA(flagged$used),all(flagged$fold5==(d$chrom-1L)%%5L))
write_precise(flagged,file.path(out,"gst_eligibility.tsv.gz"))
eligible <- d[used==TRUE]

# 3. Fit in five groups of chromosomes. For each held-out group,
# 66i's crossfit_genome learns centers, scales and regression slopes
# only from the training chromosomes. R² uses one pooled outcome mean.
# The second analysis refits inside the nonsignificant GST subset.
populations <- list(clean=eligible,below_threshold=eligible[group=="invariant"])
models_by_set <- predictions <- changes <- errors <- list()
for (population in names(populations)) {
  x <- populations[[population]]
  fit <- crossfit_genome(x,models,"Fold")
  y <- fit$y
  total <- sum((y-mean(y))^2)
  predictions[[population]] <- list(keys=x[,.(row,chr,start,end,fold5)],observed=y,
                                      predicted=fit$predicted,training=fit$audit)
  records <- list()
  for (model in names(models)) {
    residual <- y-fit$predicted[[model]]
    error <- residual^2
    records[[model]] <- data.frame(population,model,n=length(y),predictors=length(models[[model]]),
             squared_error=sum(error),total,R2=1-sum(error)/total,rmse=sqrt(mean(error)))
    errors[[length(errors)+1L]] <- data.frame(population,model,chrom=1:19,
      sites=tabulate(x$chrom,19L),squared_error=as.vector(rowsum(error,x$chrom)))
  }
  values <- do.call(rbind,records)
  models_by_set[[population]] <- values
  print(values)

  # 4. An increase in retained variation, its ratio, and a proportional
  # reduction in squared prediction error are three different summaries.
  baseline <- records$new
  with_cac <- records$new_CAC
  changes[[population]] <- data.frame(population,n=length(y),base_R2=baseline$R2,
      CAC_R2=with_cac$R2,increase=with_cac$R2-baseline$R2,ratio=with_cac$R2/baseline$R2,
      relative_mse_gain=1-with_cac$squared_error/baseline$squared_error)
}
comparison <- do.call(rbind,changes)
print(comparison)
write_precise(do.call(rbind,models_by_set),file.path(out,"gst_model_scores.tsv"))
write_precise(comparison,file.path(out,"gst_score_change.tsv"))
write_precise(do.call(rbind,errors),file.path(out,"gst_chromosome_errors.tsv"))
saveRDS(predictions,file.path(out,"gst_predictions.rds"))
cat("Saved cross-chromosome predictions and denominators under",out,"\n")
# Chromosomes assess generalization to additional regions in these data.
# The same biological preparations supply all five folds.
