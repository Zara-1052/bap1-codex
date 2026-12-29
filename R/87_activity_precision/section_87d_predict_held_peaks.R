# 87_activity_precision/section_87d_predict_held_peaks.R
# Is an activity change at the measured position useful on a different chromosome?
# Unit: one of 13,221 control peaks in one of five chromosome groups.
# Inputs: 87c transfer matrix, features and targets.
# Outputs: 87_activity_precision/forecasts/{ridge,tree}_batch<j>_<band>.rds
#          and tables/{forecast_design,forecast_example}.tsv
# Working directory: research/R
# Rscript 87_activity_precision/section_87d_predict_held_peaks.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_precision/peak_predictors.R")
Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",JOBLIB_MULTIPROCESSING="0")
dir.create(transfer_fits,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
x <- read_activity("transfer")
terms <- read.delim(file.path(activity_tables,"transfer_terms.tsv"))
settings <- list(max_iter=90L,max_leaf_nodes=15L,min_samples_leaf=100L,early_stopping=FALSE,
                 learning_rate=.08,l2_regularization=1,random_state=2071L)
penalty <- .02
fold <- (x$chr_n-1L)%%5L
print(table(x$chr_n,fold))

# 1. Estimate each mean and scale only on training peaks. In normalized
# units the diagonal penalty is .02 per training peak. Restore the
# response mean so forecasts are in percentage points.
ridge_prediction <- function(a,y,train) {
  center <- colMeans(a[train,,drop=FALSE])
  centered <- sweep(a,2L,center)
  scale <- sqrt(colMeans(centered[train,,drop=FALSE]^2))
  scale[scale==0] <- 1
  z <- sweep(centered,2L,scale,"/")
  X <- z[train,,drop=FALSE]
  intercept <- mean(y[train])
  rhs <- crossprod(X,y[train]-intercept)
  upper <- chol(crossprod(X)+diag(penalty*sum(train),ncol(X)))
  beta <- backsolve(upper,forwardsolve(t(upper),rhs))
  intercept+drop(z[!train,,drop=FALSE]%*%beta)
}
fields <- strsplit(terms$features[1],",",fixed=TRUE)[[1]]
first <- ridge_prediction(as.matrix(x[fields]),x$batch1_core,fold!=0L)
example <- data.frame(x[fold==0L,c("ref","chr_n","batch1_core")],estimate=first)
print(head(example))
write_precise(head(example,20L),file.path(activity_tables,"forecast_example.tsv"))

# 2. Compare the ridge and tree models using identical train and
# test rows. Test membership depends only on chromosome. Model
# selection and design columns were fixed before fitting in 87c.
forecast <- function(method,target) {
  selected <- terms[terms$target==target, ]
  y <- x[[target]]
  estimates <- list()
  if (method=="tree") {
    np <- reticulate::import("numpy",convert=FALSE)
    learner <- reticulate::import("sklearn.ensemble",convert=FALSE)$HistGradientBoostingRegressor
  }
  for (i in seq_len(nrow(selected))) {
    cols <- strsplit(selected$features[i],",",fixed=TRUE)[[1]]
    a <- as.matrix(x[cols])
    stopifnot(!target %in% cols,all(is.finite(a)),all(is.finite(y)))
    prediction <- rep(NA_real_,nrow(a))
    for (k in 0:4) {
      train <- fold!=k
      stopifnot(!length(intersect(x$chr_n[train],x$chr_n[!train])))
      if (method=="ridge") {
        estimate <- ridge_prediction(a,y,train)
      } else {
        model <- do.call(learner,settings)
        model$fit(np$ascontiguousarray(a[train,,drop=FALSE]),np$array(y[train],dtype="float32"))
        estimate <- array_from_file(model$predict(np$ascontiguousarray(a[!train,,drop=FALSE])))
        stopifnot(reticulate::py_to_r(model$n_iter_)==settings$max_iter)
      }
      prediction[!train] <- estimate
    }
    stopifnot(all(is.finite(prediction)))
    estimates[[selected$spec[i]]] <- prediction
  }
  results <- data.frame(estimates,truth=y,ref=x$ref,chr_n=x$chr_n)
  path <- file.path(transfer_fits,paste0(method,"_",target,".rds"))
  saveRDS(results,path)
  cat(method,target,nrow(results),"forecasts for each of",length(estimates),"models\n")
  data.frame(method,target,n=nrow(results),specifications=length(estimates),folds=5,
             penalty=if (method=="ridge") penalty else NA_real_,
             trees=if (method=="tree") settings$max_iter else NA_integer_)
}

# 3. Repeat for both DNA batches, keeping the prediction tables in peak order.
jobs <- expand.grid(target=unique(terms$target),method=c("tree","ridge"),stringsAsFactors=FALSE)
outputs <- parallel::mclapply(seq_len(nrow(jobs)),function(i) forecast(jobs$method[i],jobs$target[i]),
                              mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(outputs,is.data.frame,TRUE))
if (length(bad)) { print(jobs[bad[1], ]); stop(outputs[[bad[1]]]) }
summary <- bind_rows(outputs)
write_precise(summary,file.path(activity_tables,"forecast_design.tsv"))
cat(sum(summary$n*summary$specifications),"held predictions saved in",transfer_fits,"\n")
