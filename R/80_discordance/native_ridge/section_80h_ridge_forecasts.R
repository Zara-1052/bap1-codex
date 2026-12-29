# 80_discordance/native_ridge/section_80h_ridge_forecasts.R
# Historical numerical comparison. Do the native R cross-products
# give the same held-chromosome scores as the source-order analysis?
# The recommended fit is ../section_80h_ridge_forecasts.R. Four sums
# of squared errors in this version miss the original strict tolerance.
# Unit: the change in a 25 kb test bin and each chromosome's squared error.
# Inputs: 80e ordered chromatin, 80f regional measurements and 80g model definitions.
# Outputs: native_ridge/rerun/ridge/*.rds, {linear_results,scaling_checks}.tsv,
# linear_blocks.tsv.gz and chr1_predictions.tsv.gz
# Working directory: research/R
# Rscript 80_discordance/native_ridge/section_80h_ridge_forecasts.R

suppressPackageStartupMessages(library(dplyr))
source("80_discordance/native_ridge/regional_ridge.R")
source("shared/precision.R")
# Keep the earlier fit and the principal fit intact.
destination <- Sys.getenv("BAP1_NATIVE_RIDGE", "80_discordance/native_ridge/rerun")
out <- file.path(destination,"ridge")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
penalty <- .02
minimum_variation <- 1e-8
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
t <- model_input()

# 1. Fit the full and reduced models for one target and test
# chromosome. A gain means smaller squared error after including
# the two ubiquitin signals. The other features are kept the same.
design <- read_design("raw")
terms <- design$models[c("no_histone_U","all")]
x <- as.matrix(t[terms$all])
y <- as.matrix(t["adult_T"])
held <- t$chrom=="chr1"
example <- ridge_chromosome(x,y,terms,held,penalty,minimum_variation)
forecasts <- predict_centers(x[held, ,drop=FALSE],example)
first <- data.frame(t[held,c("chrom","start","adult_T")],
               without=forecasts$no_histone_U[,1],with_ub=forecasts$all[,1])
first$gain <- (first$adult_T-first$without)^2-(first$adult_T-first$with_ub)^2
print(head(first))
cat("Difference in test squared error on chr1:",sum(first$gain),"\n")
write_precise(first,file.path(destination,"chr1_predictions.tsv.gz"))

# 2. Use the training sums of squares for every nested fit. Skip
# essentially constant columns before solving. Save training means,
# coefficients and variable names to allow a single prediction to
# be revisited without fitting again.
fit_cohort <- function(mode,cohort,extra) {
  set <- prediction_sets(mode,cohort,"linear",include_CAC=extra)
  z <- region_cohort(t,cohort,set$fields,set$outcomes)
  x <- as.matrix(z[set$fields])
  y <- as.matrix(z[set$outcomes])
  stopifnot(all(is.finite(x)),all(is.finite(y)))
  models <- diagnostics <- list()
  estimates <- lapply(set$models,function(q) matrix(NA_real_,nrow(y),ncol(y),dimnames=dimnames(y)))
  for (chr in autosomes) {
    held <- z$chrom==chr
    model <- ridge_chromosome(x,y,set$models,held,penalty,minimum_variation)
    observed <- predict_centers(x[held, ,drop=FALSE],model)
    models[[chr]] <- model
    for (name in names(observed)) estimates[[name]][held, ] <- observed[[name]]
    if (chr=="chr1") {
      for (name in intersect(names(observed),c("all","no_histone_U","no_activity"))) {
        diff <- compare_scaling(x,y,held,model,observed,name,penalty)
        diagnostics[[name]] <- data.frame(mode,cohort,extra,name,n=sum(held),max_diff=diff)
        if (diff>2e-6) stop(cohort," ",name," standardized check failed: ",diff)
      }
    }
  }
  stem <- paste(mode,cohort,if (extra) "CAC" else "main",sep="_")
  saveRDS(models,file.path(out,paste0(stem,".rds")))

  # 3. Compute the gain in Q² and its chromosome omission range.
  # The reference mean and fitted test predictions remain fixed
  # while each chromosome's contributions are removed in turn.
  scores <- errors <- list()
  for (target in set$outcomes) {
    predictions <- lapply(estimates,function(y) y[,target])
    summary <- compare_forecasts(z,y[,target],predictions,set$pairs)
    scores[[target]] <- data.frame(outcome=target,summary$results,mode,cohort,method="linear")
    errors[[target]] <- data.frame(outcome=target,summary$blocks,mode,cohort,method="linear")
  }
  cat(stem,nrow(z),"bins and",length(estimates),"models\n")
  list(results=bind_rows(scores),blocks=bind_rows(errors),scaling=bind_rows(diagnostics))
}

# 4. The outside-peak H2AK119ub replacement is a rank sensitivity.
# Compare the added CAC signal separately to prevent predicting itself.
studies <- bind_rows(lapply(c("raw","rank"),function(scale)
             data.frame(mode=scale,cohort=if (scale=="raw") setdiff(region_studies,"outside") else region_studies)))
jobs <- bind_rows(lapply(seq_len(nrow(studies)),function(i) {
  study <- studies[i, ]
  extra <- if (study$cohort %in% c("all","local","outside")) c(FALSE,TRUE) else FALSE
  data.frame(mode=study$mode,cohort=study$cohort,extra)
}))
fits <- parallel::mclapply(seq_len(nrow(jobs)),function(i) {
    job <- jobs[i, ]
    fit_cohort(job$mode,job$cohort,job$extra)
  },mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(fits,is.list,TRUE))
if (length(bad)) {print(jobs[bad, ]);stop(fits[[bad[1]]])}
results <- bind_rows(lapply(fits,"[[","results"))
blocks <- bind_rows(lapply(fits,"[[","blocks"))
compare <- bind_rows(lapply(fits,"[[","scaling"))
print(filter(results,mode=="raw",cohort=="all",comparison=="added_histone_U"))
write_precise(results,file.path(destination,"linear_results.tsv"))
write_precise(blocks,file.path(destination,"linear_blocks.tsv.gz"))
write_precise(compare,file.path(destination,"scaling_checks.tsv"))
cat(nrow(results),"comparisons in",destination,"\n")
