# 29_polycomb/section_29d4_ridge_predictions.R
# How much does each assay improve linear forecasts on omitted chromosomes?
# Unit    a training or held-out summit and five H3K27me3 outcomes
# Inputs  29d1 candidate measurements and 29d2 feature lists and partitions
# Outputs 29_polycomb/tables/prediction/ridge/ forecasts, slopes for the full fit and earlier invalid comparison
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29d4_ridge_predictions.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/chromosome_prediction.R")
out <- file.path(prediction_root,"ridge")
versions <- identity_options
chosen <- Sys.getenv("BAP1_HISTONE_VERSION")
if (nzchar(chosen)) versions <- match.arg(chosen,versions)
population <- match.arg(Sys.getenv("BAP1_GAIN_POPULATION","active"),c("active","ub_any","ub_in_ac_loss"))
if (population!="active") {
  versions <- "recorded"
  out <- file.path(prediction_root,"additional",population,"ridge")
}
dir.create(out,recursive=TRUE,showWarnings=FALSE)
penalty <- .03

# 29d4.1  Fit a standardized ridge model entirely in the training sample ----
# The standard deviation denominator is n. A constant column stays zero
# after centering. Leave the intercept unpenalized. The same predictor
# matrix is used for all five outcomes on that fold.
source("29_polycomb/regularized_fit.R")

# 29d4.2  Trace one response from H2AK119ub alone to the larger models ----
for (version in versions) {
  data <- prediction_tables(population,"ridge",version)
  print(table(data$training$chrom))
  design <- as.matrix(data$training[,data$features$all,with=FALSE])
  response <- as.matrix(data$training[,data$targets,with=FALSE])
  full <- ridge_fit(design,response)
  print(head(full$slopes))
  destination <- file.path(out,version)
  dir.create(destination,showWarnings=FALSE)
  saveRDS(full,file.path(destination,"model_all.rds"))
  fwrite(data$folds,file.path(destination,"folds.tsv"),sep="\t")
  refit <- data.table(model=names(data$features),refit=names(data$features) %in% data$affected)
  fwrite(refit,file.path(destination,"models.tsv"),sep="\t")
  if (version=="recorded") {
    baseline <- prediction_for_model(data,"H2Aub","training",ridge_forecast)
    print(head(cbind(data$training[,.(landmark,chrom,me3_d)],prediction=baseline[,"me3_d"])))
  }
  for (study in c("training","holdout")) {
    results <- list()
    for (name in data$affected) {
      values <- prediction_for_model(data,name,study,ridge_forecast)
      result <- prediction_summary(data,name,study,values)
      results[[name]] <- result
    }
    if (!length(results)) next
    tables <- collect_predictions(data,study,results)
    print(tables$scores[outcome=="me3_d" & model %in% c("H2Aub","H2Aub_ac","history","all","all_minus_history")])
    saveRDS(tables,file.path(destination,paste0(study,".rds")))
    write_precise(tables$scores,file.path(destination,paste0(study,"_scores.tsv")))
    write_precise(tables$by_chrom,file.path(destination,paste0(study,"_chrom.tsv")))
  }
}
cat("Saved ridge predictions and full-model inputs under",out,"\n")

# 29d4.3  Historical comparison, excluded from current model selection ----
# The first export tried two omissions involving k27me1_m, absent as
# a direct predictor. Removing only that column repeated the full
# fit. The attempted combination removed nine other columns. Repeat
# both and keep their estimates separate from the corrected release.
if ("recorded" %in% versions && population=="active") {
  first <- prediction_tables("active","first","recorded")
  current <- readRDS(file.path(out,"recorded","training.rds"))
  extra <- setdiff(names(first$features),unique(current$scores$model))
  print(extra)
  results <- list()
  for (name in extra) {
    values <- prediction_for_model(first,name,"training",ridge_forecast)
    results[[name]] <- prediction_summary(first,name,"training",values)
  }
  initial <- collect_predictions(first,"training",results)
  print(initial$scores)
  saveRDS(initial,file.path(out,"historical_only.rds"))
  write_precise(initial$scores,file.path(out,"historical_only.tsv"))
  cat("Saved the two original invalidly labelled comparisons separately\n")
}
