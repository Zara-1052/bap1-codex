# 85_window_prediction/section_85d_predict_other_sex.R
# Can the model predict the change at unseen sites in a different DNA pool?
# Unit: a held window, sex, screen and outcome, with 18 fitted forecasts.
# Inputs: 85b matrix, 85c feature sets and held pool definitions.
# Outputs: 85_window_prediction/predictions/screen<1|2>_<sex>_<outcome>_<block>.rds,
#          tables/{tree_settings,model_training}.tsv
# Working directory: research/R
# Rscript 85_window_prediction/section_85d_predict_other_sex.R

suppressPackageStartupMessages(library(dplyr))
source("85_window_prediction/held_windows.R")
Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",JOBLIB_MULTIPROCESSING="0")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
folder <- Sys.getenv("BAP1_WINDOW_FITS",window_fits)
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
data.table::setDTthreads(1L)
models <- window_models()
sites <- study_inputs()
selected <- lapply(1:2,function(screen) one_screen(sites,screen))
settings <- list(max_iter=90L,learning_rate=.08,max_leaf_nodes=16L,min_samples_leaf=100L,
                 l2_regularization=1,early_stopping=FALSE,random_state=8901L)
write_precise(as.data.frame(settings),file.path(window_tables,"tree_settings.tsv"))

# 1. In the first screen train on males, excluding chromosomes 5, 10
# and 15 for the first test. Female responses on those chromosomes
# enter only when scoring. The other-sex value at the same row is
# carried for the cross-sex comparison in 85e.
sample <- selected[[1]]
mask <- training_masks(sample,0L)
inputs <- models$cpg_k36
print(head(sample[mask$all,c("site","chrom",inputs,"core_M")]))
print(head(sample[mask$held,c("site","chrom",inputs,"core_F")]))
print(table(sample$chrom,mask$held))

# 2. Fit a histogram-based regression tree ensemble to the measured
# response. Keep missing atlas features as NaN so the estimator learns
# which branch receives them. The source response was stored as
# float32. All columns in X enter the fit as double precision.
predict_window <- function(features,response,train,test,learner,np) {
  x <- as.matrix(features)
  storage.mode(x) <- "double"
  if (any(is.infinite(x))) stop("Infinite value in ",colnames(x)[which(is.infinite(x),arr.ind=TRUE)[1,2]])
  x[is.na(x)] <- NaN
  model <- do.call(learner,settings)
  y <- np$array(response[train],dtype="float32")
  model$fit(np$ascontiguousarray(x[train,,drop=FALSE]),y)
  forecast <- array_from_file(model$predict(np$ascontiguousarray(x[test,,drop=FALSE])))
  stopifnot(reticulate::py_to_r(model$n_iter_)==settings$max_iter,all(is.finite(forecast)))
  forecast
}

# 3. Compare complete training with training outside the two marker
# groups. Predict the very same held sites in both cases. Do not
# restrict the training set to high ubiquitin windows.
fit_chromosomes <- function(screen,sex,outcome) {
  np <- reticulate::import("numpy",convert=FALSE)
  learner <- reticulate::import("sklearn.ensemble",convert=FALSE)$HistGradientBoostingRegressor
  u <- selected[[screen]]
  train_sex <- if (sex=="F") "M" else "F"
  y <- u[[paste0(outcome,"_",train_sex)]]
  observed <- u[[paste0(outcome,"_",sex)]]
  report <- list()
  for (block in 0:4) {
    masks <- training_masks(u,block)
    test <- masks$held
    forecasts <- data.frame(u[test,cohort_keys],screen,test_sex=sex,outcome,
                            response=observed[test],other_sex=y[test])
    for (name in names(models)) {
      features <- u[models[[name]]]
      training <- if (name %in% unmarked_models) c("all","other") else "all"
      for (use in training) {
        train <- masks[[use]]
        column <- if (use=="other") paste0(name,"_other") else name
        prediction <- predict_window(features,y,train,test,learner,np)
        forecasts[[column]] <- prediction
        report[[length(report)+1L]] <- data.frame(screen,block,train_sex,test_sex=sex,outcome,
                   model=column,fields=ncol(features),training=sum(train),held=sum(test),
                   missing_training=sum(is.na(features[train, ])),missing_held=sum(is.na(features[test, ])))
      }
    }
    path <- prediction_file(screen,sex,outcome,block,folder)
    stopifnot(!anyNA(forecasts),!anyDuplicated(forecasts$site))
    saveRDS(forecasts,path)
    stopifnot(identical(readRDS(path),forecasts))
    cat("Screen",screen,"test",sex,outcome,"chromosome group",block,nrow(forecasts),"windows in",path,"\n")
  }
  bind_rows(report)
}

# 4. Repeat for both sexes, predicting either the core alone or core
# minus outer. Each test unit belongs to exactly one of five blocks.
jobs <- expand.grid(screen=1:2,sex=c("F","M"),outcome=c("core","shape"),stringsAsFactors=FALSE)
runs <- parallel::mclapply(seq_len(nrow(jobs)),function(i)
   fit_chromosomes(jobs$screen[i],jobs$sex[i],jobs$outcome[i]),mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(runs,is.data.frame,TRUE))
if (length(bad)) { print(jobs[bad[1], ]); stop(runs[[bad[1]]]) }
training <- bind_rows(runs)
print(training %>% group_by(model) %>% summarise(fits=n(),smallest=min(training),tested=sum(held),.groups="drop"))
write_precise(training,file.path(window_tables,"model_training.tsv"))
cat(nrow(training),"boosted models and",sum(training$held),"predictions in",folder,"\n")
