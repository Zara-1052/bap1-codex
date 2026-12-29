# 29_specificity/section_29sp17_public_prediction.R
# Do normal developmental profiles improve predictions of adult H3K27me3 response at the selected sites?
# Unit    an unseen chromosome in training or all sites, or a position on the reserved five chromosomes
# Inputs  29sp16 normal ranks, 29j01 active data, 29d1–4 model features and antibody alternatives
# Outputs 29_specificity/tables/ laas_models.tsv, prediction traces, chromosome contributions and identity sensitivity
# From research/R in mariner_env run
# Rscript 29_specificity/section_29sp17_public_prediction.R

library(data.table)
setDTthreads(1L)
source("29_joint/relative_acquisition.R")
source("29_polycomb/chromosome_prediction.R")
source("29_polycomb/regularized_fit.R")
out <- "29_specificity/tables"
sites <- joint_sites()
ranks <- readRDS(file.path(out,"normal_ranks.rds"))
known <- readRDS(file.path(prediction_root,"predictors.rds"))$ridge
targets <- c("me3_d","focal_d")
penalty <- .03
public <- c("H3K36me2","H3K36me3","H3K9me3","H3K27ac","H3K27me3")

# 29sp17.1  Freeze the same two public rank columns for each mark ----
# Compare their predictive contribution on their own, above
# basic covariates and above the earlier pair of responses.
extra <- setNames(lapply(public,function(mark)paste0(mark,"_adj_",c("P7","P21"))),public)
extra$all_public <- unname(unlist(extra))
initial <- known$begin
pair <- c(initial,"e_me3_d","k36me2_d")
fields <- list(begin=initial,begin_two=pair,all=known$all)
for (marker in names(extra)) {
  fields[[marker]] <- extra[[marker]]
  fields[[paste0("base_",marker)]] <- c(initial,extra[[marker]])
  fields[[paste0("pair_",marker)]] <- c(pair,extra[[marker]])
}
fields$all_but_K36me3 <- known$all[!grepl("k36me3",known$all)]
fields$all_plus_public <- c(known$all,extra$all_public)
print(lengths(fields))
write_precise(rbindlist(lapply(fields,function(v)data.table(field=v)),idcol="model"),
              file.path(out,"laas_predictors.tsv"))
i <- match(ranks$landmark,sites$landmark)
stopifnot(!anyNA(i),!anyDuplicated(i),identical(ranks$chrom,sites$chrom[i]))
recorded <- cbind(sites[i],ranks[,!c("landmark","chrom")])

# 29sp17.2  Fit the ridge weights on the training chromosomes only ----
# Re-estimate each column mean and standard deviation on the
# same training sample as the slope. Keep the original holdout
# trace and the training-only and pooled leave-one-out traces.
raw <- alternatives <- list()
for (version in identity_options) {
  d <- copy(recorded)
  tested <- names(fields)
  if (version!="recorded") {
    values <- readRDS(file.path(prediction_root,paste0(version,"_fields.rds")))
    link <- match(d$landmark,values$landmark)
    changed <- setdiff(names(values),"landmark")
    stopifnot(!anyNA(link))
    d[,(changed):=values[link,changed,with=FALSE]]
    tested <- names(fields)[vapply(fields,function(x)any(x %in% changed),TRUE)]
  }
  include <- complete.cases(d[,unique(c(unlist(fields),targets)),with=FALSE])
  if (any(!include)) print(d[!include,.(chrom,landmark)])
  for (scope in c("training","holdout","all")) {
    training <- if (scope=="all") d[include] else d[include & !held]
    evaluation <- if (scope=="holdout") "holdout" else "training"
    panel <- list(training=training,holdout=d[include & held],features=fields,targets=targets,
                  blocks=training$chrom)
    predictions <- lapply(tested,function(label) {
      estimated <- prediction_for_model(panel,label,evaluation,ridge_forecast)
      prediction_summary(panel,label,evaluation,estimated)
    })
    fit <- collect_predictions(panel,evaluation,predictions)
    report <- cbind(fit$scores,cohort=scope)
    if (version=="recorded") {
      raw[[scope]] <- report
      write_precise(fit$by_chrom,file.path(out,paste0("laas_model_blocks_",scope,".tsv.gz")))
      saveRDS(fit$traces,file.path(out,paste0("laas_predictions_",scope,".rds")))
    }
    alternatives[[paste(scope,version)]] <- cbind(report,version=version)
  }
}
results <- rbindlist(raw)
print(results[cohort=="holdout" & outcome=="me3_d",.(model,n,nf,q2,rho)])
write_precise(results,file.path(out,"laas_models.tsv"))
write_precise(rbindlist(alternatives),file.path(out,"laas_alternative_antibodies.tsv"))
cat("Saved",nrow(results),"original model outcomes and alternative assignments in",out,"\n")
