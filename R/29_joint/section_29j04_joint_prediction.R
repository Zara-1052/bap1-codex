# 29_joint/section_29j04_joint_prediction.R
# Does a product of early H3K27me3 and adult H3K36me2 responses predict more than both linear terms?
# Unit    an omitted chromosome, or all five held-out chromosomes, among the matched active gains
# Inputs  29j01 primary sites, 29d1 alternative early antibody fields and 29d2–4 ridge specification
# Outputs 29_joint/tables/ joint_model, chromosome summaries, unrounded estimates and identity sensitivity
# From research/R in mariner_env run
# Rscript 29_joint/section_29j04_joint_prediction.R

library(data.table)
setDTthreads(1L)
source("29_joint/relative_acquisition.R")
source("29_polycomb/chromosome_prediction.R")
source("29_polycomb/regularized_fit.R")
out <- joint_root
penalty <- .03
targets <- c("me3_d","focal_d")
features <- readRDS(file.path(prediction_root,"predictors.rds"))$ridge[c("all","core","begin")]

# 29j04.1  Hold the eligible rows constant across model comparisons ----
# The full model already includes both individual terms. Adding their
# product alone is a separate test. It cannot establish direct physical
# competition between modifications.
for (baseline in c("begin","core","all")) {
  predictor <- unique(c(features[[baseline]],"e_me3_d","k36me2_d"))
  features[[paste0(baseline,"_two")]] <- predictor
  features[[paste0(baseline,"_two_product")]] <- c(predictor,"product")
}
print(lengths(features))
recorded <- joint_sites()
recorded[,product:=float32(e_me3_d*k36me2_d)]
print(head(recorded[,.(landmark,e_me3_d,k36me2_d,product,me3_d)]))
stopifnot(identical(features$all,features$all_two))
write_precise(rbindlist(lapply(features,function(field) data.table(field)),idcol="model"),
              file.path(out,"joint_predictors.tsv"))

# 29j04.2  Learn coefficients on the training chromosomes alone ----
# Use the 3,907 training and 845 held-out sites. The pooled
# sensitivity holds out one entire chromosome at a time on all 19.
# The alternative early antibody assignments affect only the full model.
early_update <- function(d,version) {
  changes <- readRDS(file.path(prediction_root,paste0(version,"_fields.rds")))
  i <- match(d$landmark,changes$landmark)
  stopifnot(!anyNA(i))
  labels <- setdiff(names(changes),"landmark")
  d[,(labels):=changes[i,labels,with=FALSE]]
  d
}
all_results <- list()
for (version in identity_options) {
  d <- copy(recorded)
  if (version!="recorded") d <- early_update(d,version)
  tested <- if (version=="recorded") names(features) else grep("^all",names(features),value=TRUE)
  all_fields <- unique(c(unlist(features),targets))
  stopifnot(all(complete.cases(d[,all_fields,with=FALSE])))
  for (scope in c("training","holdout","all")) {
    study <- if (scope=="holdout") "holdout" else "training"
    train <- if (scope=="all") d else d[held==FALSE]
    data <- list(training=train,holdout=d[held==TRUE],features=features,targets=targets,blocks=train$chrom)
    estimates <- lapply(tested,function(name) {
      y <- prediction_for_model(data,name,study,ridge_forecast)
      prediction_summary(data,name,study,y)
    })
    result <- collect_predictions(data,study,estimates)
    all_results[[paste(scope,version)]] <- cbind(data.table(scope,version),result$scores)
    if (version=="recorded") {
      write_precise(result$scores,file.path(out,paste0("joint_model_",scope,".tsv")))
      write_precise(result$by_chrom,file.path(out,paste0("joint_model_chrom_",scope,".tsv")))
      saveRDS(result$traces,file.path(out,paste0("joint_model_predictions_",scope,".rds")))
    }
  }
}
scores <- rbindlist(all_results)
print(scores[scope=="holdout" & version=="recorded" & outcome=="me3_d"])
increments <- scores[grepl("^all",model),.(initial=q2[model=="all_two"],
       with_product=q2[model=="all_two_product"],gain=q2[model=="all_two_product"]-q2[model=="all_two"]),
       by=.(scope,version,outcome)]
print(increments[scope=="holdout" & outcome=="me3_d"])
write_precise(increments,file.path(out,"interaction_changes.tsv"))
cat("Saved original predictions and the product-term sensitivity under",out,"\n")
