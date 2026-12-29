# 29_me1_prediction/section_29mp04_held_predictions.R
# How much prediction does H3K27me1 add for a new chromosome?
# Unit    a held gene or gene-centered block, with a separate test fold for each autosome
# Inputs  29mp02 features and 29mp03 membership, predictors and 5,000 chromosome draws
# Outputs 29_me1_prediction/tables/ all coefficients, fold errors, predictions, Q² scores and nested contrasts
# From research/R in mariner_env run
# Rscript 29_me1_prediction/section_29mp04_held_predictions.R

library(data.table)
setDTthreads(1L)
source("29_me1_prediction/held_chromosomes.R")
out <- prediction_root
roster <- readRDS(file.path(out,"memberships.rds"))
studies <- fread(file.path(out,"prediction_studies.tsv"))
draws <- readRDS(file.path(out,"chromosome_draws.rds"))
autosomes <- colnames(draws)
prior <- fread(file.path(study_tables,"coding_methyl_associations.tsv"),dec=".")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
published <- c("me1","k36","early","both","controls","core","core_me1","core_k36","complete","reference_complete")

# 29mp04.1  Fit one gene model with chromosome 1 reserved ----
# Weight genes equally. In the block models the weights instead
# sum to the same mass in each retained gene. Positive Q² means
# less held-out error than the corresponding training mean.
genes <- fread(file.path(out,"me1_gene_initial_features.tsv.gz"),dec=".")
long <- prediction_data("initial","long",genes,NULL,roster)
x <- as.matrix(long$d[,.(me1_effect)])
y <- long$d$adult_effect
hold <- long$d$chrom=="chr1"
model <- training_fit(x[!hold,,drop=FALSE],y[!hold],long$w[!hold])
forecast <- as.vector(x[hold,,drop=FALSE]%*%model$slope)+model$intercept
print(model)
print(head(cbind(long$d[hold,.(id,name,chrom,me1_effect,adult_effect)],forecast=forecast)))
check <- held_prediction(x,y,long$w,long$d$chrom,autosomes)
stopifnot(max(abs(check$predicted[hold]-forecast))<1e-12)
error <- weighted_errors(y,check$predicted,long$w,long$d$chrom,autosomes)
null <- weighted_errors(y,check$null,long$w,long$d$chrom,autosomes)
print(quality(error,null,draws))

# 29mp04.2  Repeat the same folds for each eligible model ----
# Each response can have different predictors, including time
# and assay restrictions. Center the response and predictors
# on the same within-gene positions. Keep every fitted value.
one_study <- function(test,phase,genes,blocks) {
  frame <- prediction_data(phase,test$scope,genes,blocks,roster)
  d <- frame$d
  w <- frame$w
  specification <- prediction_terms(test$scope,test$outcome,test$version,phase)
  endpoint <- specification$endpoint
  models <- specification$models
  fields <- unique(c(endpoint,unlist(models)))
  z <- fold_matrix(d,fields,frame$within)
  observed <- z[,endpoint]
  key <- cbind(test,n=nrow(d),genes=uniqueN(d$id),endpoint=endpoint)
  summary <- coefficients <- folds <- comparisons <- errors <- fits <- list()
  predictions <- matrix(NA_real_,nrow(d),length(models),dimnames=list(d$id,names(models)))
  for (label in names(models)) {
    terms <- models[[label]]
    fit <- held_prediction(z[,terms,drop=FALSE],observed,w,d$chrom,autosomes)
    if (frame$within) stopifnot(max(abs(fit$null))<1e-8)
    predictions[,label] <- fit$predicted
    e <- weighted_errors(observed,fit$predicted,w,d$chrom,autosomes)
    b <- weighted_errors(observed,fit$null,w,d$chrom,autosomes)
    if (label=="me1") {
      baseline <- b
      reference <- fit$null
    } else stopifnot(max(abs(baseline-b))<1e-8)
    errors[[label]] <- e
    fits[[label]] <- fit[c("omitted","intercept")]
    summary[[label]] <- cbind(key,model=label,features=length(terms),quality(e,b,draws))
    coefficients[[label]] <- cbind(test,model=label,fit$terms)
    folds[[label]] <- cbind(test,model=label,chrom=autosomes,
            n=tabulate(match(d$chrom,autosomes),19L),error=e,null=b)
  }

  # 29mp04.3  Compare nested models on the same genomic resamples ----
  # Estimate the improvement in Q² from a difference in errors.
  # Keep the entire design fixed, including folds that get worse.
  pairs <- nested_models(models)
  for (i in seq_len(nrow(pairs))) {
    change <- errors[[pairs$reduced[i]]]-errors[[pairs$full[i]]]
    draws_delta <- as.vector(draws%*%change)/as.vector(draws%*%baseline)
    interval <- quantile(draws_delta,c(.025,.975),names=FALSE)
    comparisons[[i]] <- cbind(key,pairs[i],delta=sum(change)/sum(baseline),lower=interval[1L],
                         upper=interval[2L],better=sum(change>0),worse=sum(change<0))
  }
  if (test$version=="fit") {
    population <- c(long="long_expressed",short="short_expressed",measured="all")[[test$scope]]
    original <- prior[model=="coding_map30_depth_main" & group==population &
                     predictor=="me1" & outcome=="adult",R2cv]
    stopifnot(length(original)==1L,abs(original-summary$me1$Q2)<1e-10)
  }
  rows <- d[,.(id,chrom)]
  if (frame$within) rows[,block:=d$block]
  rows[,c("observed","weight","held_mean"):=list(observed,w,reference)]
  detail <- list(test=test,units=rows,predictions=predictions,models=fits)
  export <- NULL
  if (test$scope %in% c("long","within","within_inner") && test$version %in% c("pooled","fit")) {
    selected <- intersect(names(models),published)
    export <- cbind(rows,as.data.table(predictions[,selected]),test)
  }
  cat(phase,test$scope,test$outcome,test$version,nrow(d),"rows",length(models),"models\n")
  list(summary=rbindlist(summary),coefficients=rbindlist(coefficients),
       comparisons=rbindlist(comparisons),folds=rbindlist(folds),predictions=export,detail=detail)
}

# 29mp04.4  Add normal development and H2AK119ub in separate branches ----
for (phase in phases) {
  genes <- fread(file.path(out,paste0("me1_gene_",phase,"_features.tsv.gz")),dec=".")
  blocks <- block_features(phase)
  results <- parallel::mclapply(seq_len(nrow(studies)),function(i)one_study(studies[i],phase,genes,blocks),
                        mc.cores=workers,mc.preschedule=FALSE)
  failed <- which(vapply(results,inherits,TRUE,"try-error"))
  if (length(failed)) stop("Inspect ",phase," comparison ",failed[1L],": ",results[[failed[1L]]])
  prefix <- file.path(out,paste0("me1_prediction_",phase,"_"))
  for (label in c("summary","coefficients","comparisons","folds","predictions")) {
    table <- rbindlist(lapply(results,"[[",label),use.names=TRUE,fill=TRUE)
    suffix <- if (label %in% c("predictions","folds")) ".tsv.gz" else ".tsv"
    write_precise(table,paste0(prefix,label,suffix))
  }
  saveRDS(lapply(results,"[[","detail"),paste0(prefix,"details.rds"))
  cat("Saved",phase,"prediction results in",out,"\n")
}
