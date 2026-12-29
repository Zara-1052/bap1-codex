# 80_discordance/section_80i_tree_forecasts.R
# Do nonlinear relationships change the apparent contribution of each mark?
# Unit: a fixed 25 kb bin on a held-out group of chromosomes.
# Inputs: 80e ordered signals, 80f regional data, 80g raw predictor sets.
# Outputs: 80_discordance/trees/<cohort>_<outcome>_<fold>.rds,
# tables/tree_settings.tsv and tree_membership.tsv.gz
# Working directory: research/R
# Rscript 80_discordance/section_80i_tree_forecasts.R

suppressPackageStartupMessages(library(dplyr))
source("80_discordance/regional_predictions.R")
source("shared/precision.R")
Sys.setenv(JOBLIB_MULTIPROCESSING="0",OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1")
out <- Sys.getenv("BAP1_REGIONAL_TREES","80_discordance/trees")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
x <- model_input()
outcomes <- regional_targets[1:3]
cohorts <- c("all","local")
settings <- list(max_iter=110L,max_leaf_nodes=20L,min_samples_leaf=100L,
          l2_regularization=1,early_stopping=FALSE,learning_rate=.08,random_state=2071L)
write_precise(as.data.frame(settings),file.path(discord_tables,"tree_settings.tsv"))

# 1. Take whole chromosomes out together. In contrast to the linear
# study there are five test groups. Chr1 is always held with 6, 11
# and 16. The original interruption left one completed target. Start
# from fresh models here, keeping a separate file for each held group.
plan <- bind_rows(lapply(cohorts,function(cohort) {
  sets <- prediction_sets("raw",cohort,"adult_T")
  z <- region_cohort(x,cohort,sets$fields,sets$outcomes)
  transmute(z,cohort=cohort,chrom,start,fold=(chr_n-1L)%%5L)
}))
print(table(plan$cohort,plan$fold))
write_precise(plan,file.path(discord_tables,"tree_membership.tsv.gz"))
example <- prediction_sets("raw","all","adult_T")
print(example$models$no_histone_U)
print(setdiff(example$models$all,example$models$no_histone_U))

# 2. Use the same histogram boosting estimator as in 34, with the
# depth, penalty, iteration and split settings specific to this study.
# Model fitting uses only training chromosomes. The full label and
# every fitted estimate stay attached to a test position.
one_outcome <- function(cohort,target) {
  np <- reticulate::import("numpy",convert=FALSE)
  learner <- reticulate::import("sklearn.ensemble",convert=FALSE)$HistGradientBoostingRegressor
  sets <- prediction_sets("raw",cohort,target)
  z <- region_cohort(x,cohort,sets$fields,target)
  stopifnot(!target %in% sets$fields,all(is.finite(as.matrix(z[c(sets$fields,target)]))))
  fold <- (z$chr_n-1L)%%5L
  y <- z[[target]]
  for (part in 0:4) {
    held <- fold==part
    prediction <- z[held,c("chrom","start",target)]
    for (name in names(sets$models)) {
      input <- as.matrix(z[sets$models[[name]]])
      model <- do.call(learner,settings)
      model$fit(np$ascontiguousarray(input[!held,,drop=FALSE]),np$array(y[!held]))
      result <- array_from_file(model$predict(np$ascontiguousarray(input[held,,drop=FALSE])))
      stopifnot(length(result)==sum(held),all(is.finite(result)),
                reticulate::py_to_r(model$n_iter_)==settings$max_iter)
      prediction[[name]] <- result
    }
    path <- file.path(out,paste0(cohort,"_",target,"_",part,".rds"))
    saveRDS(prediction,path)
    stopifnot(identical(prediction,readRDS(path)))
    cat(cohort,target,"held group",part,nrow(prediction),"bins and",length(sets$models),"models\n")
  }
  TRUE
}

# 3. For the other targets, keep the same chromosomes in each
# test group. Only the CG outcomes allow an additional CAC term.
jobs <- expand.grid(target=outcomes,cohort=cohorts,stringsAsFactors=FALSE)
tasks <- parallel::mclapply(seq_len(nrow(jobs)),function(i) one_outcome(jobs$cohort[i],jobs$target[i]),
                     mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(tasks,isTRUE,TRUE))
if (length(bad)) stop(jobs$target[bad[1]]," ",tasks[[bad[1]]])
cat("Held-out predictions for",nrow(jobs),"tests in",out,"\n")
