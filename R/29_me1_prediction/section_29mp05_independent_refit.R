# 29_me1_prediction/section_29mp05_independent_refit.R
# Do ordinary weighted regressions and direct count thresholds give the same results?
# Unit    one expressed long gene or a block at least one position from either end
# Inputs  29mp02 gene features, 29mp04 predictions and terms, 29c15 measured blocks and 29c21 event totals
# Outputs 29_me1_prediction/tables/ validation scores, threshold decisions and restored block covariate
# From research/R in mariner_env run
# Rscript 29_me1_prediction/section_29mp05_independent_refit.R

library(data.table)
setDTthreads(1L)
source("29_me1_prediction/assay_inputs.R")
out <- prediction_root
rates <- fread(file.path(study_tables,"coding_methyl_rates.tsv"),dec=".")[predictor=="me1" & subset=="long_expressed"]
targets <- c("me1","k36","both","core","core_me1","core_k36","complete")
genes <- fread(file.path(out,"me1_gene_initial_features.tsv.gz"),dec=".")
long <- genes[gene_bp>=100000L & expressed]
stopifnot(nrow(long)==1471L,!anyDuplicated(long$id),all(is.finite(long$adult_fit)))

# 29mp05.1  Confirm the comparison of the two me1 extremes ----
# The denominator includes all 368 selected genes on each side.
# A large change alone does not make an FDR-supported call.
cutoffs <- as.numeric(quantile(long$me1_fit,c(.25,.75)))
tail <- long[,.(id,name,me1_fit,adult_fit,q_adult)]
tail[,quarter:=ifelse(me1_fit<=cutoffs[1L],"low",ifelse(me1_fit>=cutoffs[2L],"high","middle"))]
tail[,gain:=adult_fit>0 & q_adult<.05]
tail[,loss:=adult_fit<0 & q_adult<.05]
tail[,c("above_half","below_half","positive","negative"):=
         list(adult_fit>.5,adult_fit< -.5,adult_fit>0,adult_fit<0)]
events <- c("gain","loss","above_half","below_half","positive","negative")
counts <- tail[,c(list(n=.N),lapply(.SD,sum)),by=quarter,.SDcols=events]
print(counts)
for (name in events) {
  use <- counts[match(c("low","high"),quarter)]
  prior <- rates[endpoint==name]
  stopifnot(nrow(prior)==1L,all(use$n==368L),all(use[[name]]==c(prior$events_case,prior$events_other)))
}
write_precise(tail,file.path(out,"quarter_decisions.tsv.gz"))

# 29mp05.2  Recover interior rows independently of the stored roster ----
# The first validation attempt omitted log measured length for
# the blocks. Its lookup failed on the first model needing
# ln_clean. Compute log(bp) here before evaluating the model.
interior_rows <- function(phase) {
  blocks <- block_features(phase)
  x <- blocks[expressed & internal]
  x[,ln_clean:=log(bp)]
  x[,size:=.N,by=id]
  x <- x[size>=2L]
  stopifnot(nrow(x)==11509L,uniqueN(x$id)==1451L)
  x
}
restored <- interior_rows("initial")
write_precise(restored[,.(id,block,bp,ln_clean)],file.path(out,"restored_length.tsv.gz"))

# 29mp05.3  Fit formula models without standardizing predictors ----
# Use the same per-gene total weight and the same chromosome
# exclusions. The new coefficients should already have the
# original log or fraction units of 29mp04.
refit <- function(d,target,fields,center) {
  z <- as.data.frame(d[,c(target,fields),with=FALSE])
  if (center) z[] <- lapply(z,function(x)as.numeric(x)-ave(as.numeric(x),d$id))
  size <- ave(seq_len(nrow(d)),d$id,FUN=length)
  z$weight <- 1/size
  model <- reformulate(fields,response=target)
  train <- lm(model,data=z,weights=weight)
  predicted <- null <- rep(NA_real_,nrow(z))
  for (chr in unique(d$chrom)) {
    test <- d$chrom==chr
    fit <- lm(model,data=z[!test,,drop=FALSE],weights=weight)
    predicted[test] <- predict(fit,newdata=z[test,,drop=FALSE])
    null[test] <- weighted.mean(z[[target]][!test],z$weight[!test])
  }
  score <- 1-sum(z$weight*(predicted-z[[target]])^2)/sum(z$weight*(null-z[[target]])^2)
  list(score=score,predicted=predicted,slope=unname(coef(train)[-1L]))
}
for (phase in c("initial","all")) {
  prefix <- file.path(out,paste0("me1_prediction_",phase,"_"))
  predictions <- fread(paste0(prefix,"predictions.tsv.gz"),dec=".")
  coefficients <- fread(paste0(prefix,"coefficients.tsv"),dec=".")
  scores <- fread(paste0(prefix,"summary.tsv"),dec=".")
  inputs <- fread(file.path(out,paste0("me1_gene_",phase,"_features.tsv.gz")),dec=".")
  selected <- inputs[gene_bp>=100000L & expressed]
  stopifnot(identical(selected$id,long$id))
  tests <- scores[outcome=="adult" & ((scope=="long" & version %in% c("pooled","fit")) |
                    (scope=="within_inner" & version=="pooled")) &
                   model %in% c(targets,if (phase=="all") "reference_complete")]
  results <- list()
  for (i in seq_len(nrow(tests))) {
    test <- tests[i]
    center <- test$scope=="within_inner"
    d <- if (center) interior_rows(phase) else selected
    co <- coefficients[scope==test$scope & version==test$version & outcome=="adult" & model==test$model]
    known <- predictions[scope==test$scope & version==test$version & outcome=="adult"]
    stopifnot(identical(d$id,known$id),!center || all(d$block==known$block))
    fit <- refit(d,test$endpoint,co$feature,center)
    errors <- c(abs(fit$score-test$Q2),max(abs(known[[test$model]]-fit$predicted)),
            max(abs(co$coefficient-fit$slope)))
    if (max(errors)>=1e-7) stop("Refit disagrees at ",test$scope," ",test$model)
    results[[i]] <- cbind(test[,.(scope,version,model,n)],Q2=fit$score,
                  score_error=errors[1L],point_error=errors[2L],coefficient_error=errors[3L])
  }
  checked <- rbindlist(results)
  print(checked[,.(models=.N,max_score=max(score_error),max_forecast=max(point_error),
                  max_term=max(coefficient_error)),by=scope])
  write_precise(checked,file.path(out,paste0("me1_validation_",phase,"_scores.tsv")))
}
cat("Saved fixed threshold and formula-based model checks in",out,"\n")
