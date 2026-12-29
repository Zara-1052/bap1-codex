# 29_polycomb/section_29d3_nonlinear_predictions.R
# Do nonlinear combinations predict H3K27me3 beyond the H2AK119ub signal?
# Unit    a summit evaluated once on an omitted training block or a wholly held-out chromosome
# Inputs  29d1 measured inputs and 29d2 predictors, astra scikit-learn estimator
# Outputs 29_polycomb/tables/prediction/tree/ historical and sensitivity fits with per-summit predictions
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29d3_nonlinear_predictions.R

library(data.table)
setDTthreads(1L)
Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
source("29_polycomb/chromosome_prediction.R")
out <- file.path(prediction_root,"tree")
versions <- identity_options
chosen <- Sys.getenv("BAP1_HISTONE_VERSION")
if (nzchar(chosen)) versions <- match.arg(chosen,versions)
population <- match.arg(Sys.getenv("BAP1_GAIN_POPULATION","active"),c("active","ub_any","ub_in_ac_loss"))
if (population!="active") {
  versions <- "recorded"
  out <- file.path(prediction_root,"additional",population,"tree")
}
dir.create(out,recursive=TRUE,showWarnings=FALSE)
tree <- reticulate::import("sklearn.ensemble",convert=FALSE)$HistGradientBoostingRegressor
np <- reticulate::import("numpy",convert=FALSE)

# 29d3.1  Use the archived numerical fitting engine for a single target ----
# R supplies each observed input matrix, response, fold and tuning value.
# No validation split is used to choose a stopping iteration.
boosted_forecast <- function(train,response,test) {
  x <- np$ascontiguousarray(train)
  z <- np$ascontiguousarray(test)
  values <- matrix(NA_real_,nrow(test),ncol(response))
  for (k in seq_len(ncol(response))) {
    estimator <- tree(random_state=1408L,early_stopping=FALSE,max_leaf_nodes=10L,
         min_samples_leaf=45L,learning_rate=.08,max_iter=110L,l2_regularization=2)
    estimator$fit(x,np$array(response[,k]))
    values[,k] <- array_from_file(estimator$predict(z))
  }
  values
}

# 29d3.2  Inspect predictions for one genotype contrast before comparing models ----
for (version in versions) {
  data <- prediction_tables(population,"tree",version)
  print(table(data$training$chrom,data$blocks))
  print(data$features$H2Aub)
  destination <- file.path(out,version)
  dir.create(destination,recursive=TRUE,showWarnings=FALSE)
  fwrite(data$folds,file.path(destination,"folds.tsv"),sep="\t")
  assign <- data.table(model=names(data$features),refit=names(data$features) %in% data$affected)
  fwrite(assign,file.path(destination,"models.tsv"),sep="\t")
  cat(version,nrow(data$training),"training and",nrow(data$holdout),"test sites\n")

  # Independent training-block forecasts and the final five-chromosome
  # test have separate output objects. On a sensitivity run, unchanged
  # features and predictions are inherited from the recorded version.
  for (study in c("training","holdout")) {
    results <- list()
    for (name in data$affected) {
      predicted <- prediction_for_model(data,name,study,boosted_forecast)
      if (name==data$affected[1L]) print(head(predicted))
      result <- prediction_summary(data,name,study,predicted)
      results[[name]] <- result
      cat(version,study,name,"me3 Q2",result$scores$q2[1L],"\n")
    }
    if (!length(results)) next
    tables <- collect_predictions(data,study,results)
    saveRDS(tables,file.path(destination,paste0(study,".rds")))
    write_precise(tables$scores,file.path(destination,paste0(study,"_scores.tsv")))
    write_precise(tables$by_chrom,file.path(destination,paste0(study,"_chrom.tsv")))
  }
}
cat("Saved tree predictions and assessment under",out,"\n")
