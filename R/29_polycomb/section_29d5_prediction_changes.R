# 29_polycomb/section_29d5_prediction_changes.R
# Which predictions change if the early antibodies are exchanged or omitted?
# Unit    a model and outcome evaluated twice on identical test chromosomes
# Inputs  29d3 tree, 29d4 ridge fits and the original invalidly labelled omissions
# Outputs 29_polycomb/tables/prediction/ test scores, changes in predictions and correction audit
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29d5_prediction_changes.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/active_loci.R")
out <- prediction_root
fit_types <- c("ridge","tree")
studies <- c("training","holdout")

# 29d5.1  Compare full and reduced models on identical evaluation sites ----
# A change in Q2 measures the change in squared prediction error divided
# by the common null squared error. A positive increment means that
# adding the omitted family helped that evaluation set.
read_fit <- function(kind,version,study) readRDS(file.path(out,kind,version,paste0(study,".rds")))
baseline <- read_fit("ridge","recorded","holdout")
print(baseline$scores[outcome=="me3_d" & model %in% c("H2Aub","H2Aub_ac","all","all_minus_history")])
compare_predictions <- function(kind,study) {
  recorded <- read_fit(kind,"recorded",study)
  first <- recorded$scores
  all_versions <- lapply(identity_options,function(version) {
    alternative <- if (version=="recorded") recorded else read_fit(kind,version,study)
    stopifnot(identical(recorded$traces$landmark,alternative$traces$landmark))
    same <- c("model","outcome")
    index <- alternative$scores[first,on=same,which=TRUE]
    estimates <- copy(first)
    estimates[,refitted:=!is.na(index)]
    for (field in c("q2","rho","mae"))
      set(estimates,i=which(!is.na(index)),j=field,value=alternative$scores[[field]][na.omit(index)])
    estimates[,c("version","kind","evaluation"):=list(version,kind,study)]
    estimates[,change_q2:=q2-first$q2]
    estimates[,change_rho:=rho-first$rho]
    estimates[,change_mae:=mae-first$mae]
    estimates[,added_to_full:=q2[model=="all"]-q2,by=outcome]
    estimates[!startsWith(model,"all_minus_"),added_to_full:=NA_real_]
    ids <- paste(estimates$model,estimates$outcome,sep="__")
    differences <- lapply(ids,function(field) {
      a <- recorded$traces[[field]]
      b <- alternative$traces[[field]]
      if (is.null(b)) b <- a
      c(largest=max(abs(b-a)),sign_changes=sum(sign(b)!=sign(a)))
    })
    cbind(estimates,as.data.table(do.call(rbind,differences)))
  })
  rbindlist(all_versions)
}
summaries <- list()
for (kind in fit_types) for (study in studies)
  summaries[[paste(kind,study)]] <- compare_predictions(kind,study)
report <- rbindlist(summaries)
print(report[evaluation=="holdout" & model=="all" & outcome=="me3_d",
             .(kind,version,n,q2,change_q2,rho,sign_changes)])
print(report[evaluation=="holdout" & model=="all_minus_history" & outcome=="me3_d",
             .(kind,version,added_to_full)])
write_precise(report,file.path(out,"identity_predictions.tsv.gz"))

# 29d5.2  Quantify the effect of suppressing invalid early comparisons ----
# The old all-minus-combination row removed nine actual predictors and
# one absent name. Preserve it for audit, outside the substantive rankings.
old <- readRDS(file.path(out,"ridge/historical_only.rds"))
fit <- read_fit("ridge","recorded","training")
first <- merge(old$scores,fit$scores[model=="all",.(outcome,full_features=nf,full_q2=q2)],by="outcome")
first[,apparent_increment:=full_q2-q2]
print(first[outcome=="me3_d"])
write_precise(first,file.path(out,"historical_changes.tsv"))
cat("Saved model differences and historical-only comparisons under",out,"\n")
