# Rscript verification/external/check_85r0711.R
# Exact ordered observations, designs, signs, fold identities and
# membership. Allow 1e-9 in direct ridge predictions, 2e-8 for the
# sums of tens of thousands of squared residuals and 1e-10 for
# correlations, jackknifes and scores. Use original 13g text limits.
suppressPackageStartupMessages(library(dplyr))
source("verification/external/region_review.R")
source("85_region_review/standardized_ridge.R")
tests <- list()
empty <- saved("empty_rna.tsv.gz")
ties <- saved("zero_signs.tsv")
stopifnot(nrow(empty)==21997L,all(empty$n==0),all(empty$exact==0),
          all(empty$reported<0),all(round(empty$refit,22)==round(empty$reported,22)),
          all(ties$changed_rank[ties$field=="cov_change"]==0L))
pc <- saved("pc_roundoff.tsv")
stopifnot(all(pc$integer_sum==0L),sum(pc$earlier!=0)==4L)
for (f in c("ridge_zero_changes.tsv","rank_zero_changes.tsv")) {
  change <- saved(f)
  fields <- grep("_changed$",names(change),value=TRUE)
  stopifnot(!any(as.matrix(change[fields])))
}
keys <- c("population","female_CG","predictor1","predictor2","second_outcome")
membership <- saved("populations.tsv.gz")
tests$sets <- compare_tables(membership[c("population","sex","index")],captured("populations"),
                              "selected populations")
tests <- c(tests,review_tables("response_rank",keys,c("r1_total","r1_second","r2_total","r2_second","det",
               "genome_lo","genome_hi","min_chrom","max_chrom"),components),
     review_tables("response_rank_chrom",c(keys,"chrom"),c("other_chrom_det","this_chrom_det"),components))
x <- saved("response_rank.tsv")
b <- captured("response_rank")
stopifnot(all(sign(x$det)==sign(b$det)),all(sign(x$genome_lo)==sign(b$genome_lo)),
          all(sign(x$genome_hi)==sign(b$genome_hi)))
gains <- saved("model_gains.tsv")
old_gains <- captured("model_gains",forecasts)
tests$features <- compare_tables(saved("variables.tsv"),captured("variables",forecasts),"features")
tests$variables <- compare_tables(saved("variables.tsv"),file.path(tab,"variables.tsv"),"published features")
key <- c("panel","comparison","outcome")
tests <- c(tests,review_tables("model_gains",key,c("before","after","delta","genome_lo","genome_hi")),
           review_tables("refit_chrom",c(key,"chrom"),c("smaller_sse","larger_sse","sst"),limit=2e-8))
flags <- function(x) data.frame(x[key],direction=sign(x$delta),lo=sign(x$genome_lo),hi=sign(x$genome_hi))
tests$limits <- compare_tables(flags(gains),flags(old_gains),"intervals",key)
wins <- function(x) data.frame(x[c(key,"chrom")],better=x$smaller_sse>x$larger_sse)
tests$wins <- compare_tables(wins(saved("refit_chrom.tsv")),wins(captured("refit_chrom",forecasts)),
                             "loss directions",c(key,"chrom"))

# Reconstruct each held prediction from the saved fit. Verify predictor
# order against the actual design at the estimator, separately from
# matching the 19 individual chromosome sums of squared errors.
sets <- read_review("refit_sets")
all <- review_design()
pilots <- review_design(TRUE)
n <- 0
for (name in names(sets)) {
  plan <- sets[[name]]
  source_id <- paste("ridge",plan$panel,plan$targets[1],sep="_")
  ordered <- readLines(file.path(forecasts,paste0(source_id,".txt")))
  stopifnot(identical(vapply(plan$models,paste,"",collapse=","),ordered))
  y <- captured(source_id,forecasts)
  z <- if (startsWith(plan$panel,"pilot")) pilots else all
  stopifnot(all(z$chrom==y$chrom),all(z$start==y$start))
  fit <- readRDS(file.path(review_fits,paste0("ridge_",name,".rds")))
  estimates <- matrix(NA_real_,nrow(z),ncol(y)-2,dimnames=list(NULL,names(y)[-(1:2)]))
  for (chr in names(fit)) {
    held <- z$chrom==chr
    x <- as.matrix(z[held,plan$fields])
    predictions <- predict_standardized(x,fit[[chr]])
    for (k in seq_along(predictions)) estimates[held,paste0(k-1L,"_",plan$targets)] <- predictions[[k]]
  }
  stopifnot(!anyNA(estimates))
  n <- n+length(estimates)
  tests[[name]] <- compare_tables(as.data.frame(estimates),y[colnames(estimates)],paste(name,"forecast"),
                                   NULL,colnames(estimates),1e-9)
}
cat(n,"independent ridge forecasts checked\n")

# Cross-check the 66 comparisons shared with 80h and 85r05. Their
# historical precision was limited by a rounded t constant.
ref <- read_tsv(file.path(discord_tables,"linear_results.tsv"))
ref <- filter(ref,mode=="raw",cohort=="all")
other <- filter(saved("disjoint_predictions.tsv"),cohort=="all")
summary <- list()
for (source in c("primary","pilots","no_K36")) {
  panels <- switch(source,primary=c("full","full_CAC"),pilots="pilot",no_K36="pilot_without_k36")
  old <- switch(source,primary=ref,pilots=filter(other,setting=="standard"),no_K36=filter(other,setting=="remove_K36"))
  d <- inner_join(filter(gains,panel %in% panels),old,by=c("comparison","outcome"),relationship="one-to-one",
                  suffix=c("_new","_old"))
  stopifnot(nrow(d)==switch(source,primary=34L,pilots=22L,no_K36=10L))
  for (field in c("n","before","after","delta","genome_lo","genome_hi","better")) {
    gap <- max(abs(d[[paste0(field,"_new")]]-d[[paste0(field,"_old")]]))
    tol <- if (startsWith(field,"genome_")) 1e-8 else 1e-10
    stopifnot(gap<tol,!(field %in% c("n","better")) || gap==0)
    summary[[length(summary)+1L]] <- data.frame(source,metric=field,comparisons=nrow(d),
                                               max_abs_error=gap,tolerance=tol)
  }
}
agreement <- bind_rows(summary)
write_precise(agreement,"verification/external/85r_refit_checks.tsv")
tests$shared <- compare_tables(agreement,file.path(tab,"refit_checks.tsv"),"refit comparison",
                               c("source","metric"),"max_abs_error",1e-10)
tests <- c(tests,review_tables("metric_sensitivity",c("population","x","y"),c("pearson","spearman")),
   review_tables("quantile_means",c("exposure","outcome","low_percent","high_percent"),
              c("smallest_x","largest_x","mean_x","mean_y","genome_lo","genome_hi","contribution_to_r")))
save_comparison(do.call(rbind,tests),"verification/external/85r0711.tsv")
