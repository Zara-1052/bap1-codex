# Rscript verification/external/check_85d.R
# The raw Ub_size field comes from 59h's independent double reductions.
# Allow 1e-13 only there. Every fit, forecast, assignment, observed
# outcome, model term, held block and marker label must match exactly.
source("verification/core/compare.R")
source("85_window_prediction/score_windows.R")
data.table::setDTthreads(1L)
old <- "../investigations/discordance/results"
## Each source cohort retains its exact fold IDs and all prediction columns.
folder <- Sys.getenv("BAP1_WINDOW_FITS",window_fits)
tests <- list()
support <- read_tsv(file.path(window_tables,"screen_support.tsv"))
trained <- read_tsv(file.path(window_tables,"model_training.tsv"))
stopifnot(nrow(trained)==720L,!anyDuplicated(trained[c("screen","test_sex","outcome","block","model")]),
          all(trained$train_sex!=trained$test_sex),setequal(trained$model,prediction_names()))
i <- match(paste(trained$screen,trained$block),paste(support$screen,support$block))
stopifnot(all(trained$training==ifelse(endsWith(trained$model,"_other"),support$other[i],support$train[i])),
          all(trained$held==support$test[i]))
total <- 0L
for (s in 1:2) for (sex in c("F","M")) for (key in c("core","shape")) {
  label <- paste0("pred_",s,sex,"_",key)
  joined <- read_parquet(file.path(old,paste0(label,".parquet")))
  stopifnot(!anyDuplicated(joined$site),all(joined$x_fold %in% 0:4))
  for (k in 0:4) {
    d <- readRDS(prediction_file(s,sex,key,k,folder))
    id <- paste(s-1L,sex,key,k,sep="_")
    y <- joined[joined$x_fold==k,]
    tests[[id]] <- compare_tables(d,y,id,NULL,"Ub_size",1e-13)
    total <- total+nrow(d)*length(prediction_names())
  }
  cohort <- held_cohort(s,sex,key,folder)
  tests[[label]] <- compare_tables(cohort,joined,label,NULL,"Ub_size",1e-13)
}
stopifnot(total==sum(trained$held))
cat(total,"held estimates across",nrow(trained),"tree ensembles\n")
save_comparison(do.call(rbind,tests),"verification/external/85d_rebuilt.tsv")
