# 29_k36_context/section_29kc07_held_chromosomes.R
# How well can independent normal profiles and Bap1 responses predict an omitted chromosome?
# Unit    one scored gain site, one outcome-library split and one model
# Inputs  29kc06 measurements, feature list, adult targets and sample identities
# Outputs 29_k36_context/tables/prediction/ held chromosome scores, coefficients and rank checks
# From research/R in mariner_env run
# Rscript 29_k36_context/section_29kc07_held_chromosomes.R

library(data.table)
setDTthreads(1L)
source("29_k36_context/forecast_terms.R")
out <- forecast_root
y <- readRDS(file.path(out,"adult_log.rds"))
penalty <- .03
models <- families()
fields <- unique(unlist(models,use.names=FALSE))

# 29kc07.1  Learn external ChIP percentiles only on training sites ----
# Count the number lower and half the number tied. A held
# site below all training values gets zero. A site above all
# gets one. Each omitted chromosome has a new reference.
training_percentile <- function(value,keep) {
  observed <- sort(value[keep])
  lower <- findInterval(value,observed,left.open=TRUE)
  upper <- findInterval(value,observed)
  result <- (lower+upper)*.5/length(observed)
  stopifnot(all(result>=0 & result<=1),
           max(abs(result[keep]-(rank(value[keep])-.5)/length(observed)))<1e-12)
  result
}
training_design <- function(panel,keep) {
  x <- as.matrix(panel[,..fields])
  storage.mode(x) <- "double"
  for (label in rank_columns) x[,label] <- training_percentile(x[,label],keep)
  x
}
example <- readRDS(file.path(out,"propensity_normal_inputs.rds"))
keep <- example$chrom!="chr1"
x <- training_design(example,keep)
print(head(data.table(landmark=example$landmark[!keep],ip=example$P21_H3K36me2_adj[!keep],
                training_rank=x[!keep,"P21_H3K36me2_adj"])))

# 29kc07.2  Predict both targets from one training matrix ----
# Scale each input by its training population standard
# deviation. The ridge penalty is 0.03 per training site,
# with a separate unpenalized intercept for each outcome.
fit_score <- function(x,training,keep,terms) {
  fit <- ridge_fit(x[keep,terms,drop=FALSE],training[keep,,drop=FALSE])
  standardized <- sweep(x[!keep,terms,drop=FALSE],2L,fit$center,"-")
  standardized <- sweep(standardized,2L,fit$spread,"/")
  predicted <- sweep(standardized%*%fit$slopes,2L,fit$target,"+")
  list(score=predicted,coefficient=fit$slopes)
}
first <- fit_score(x,targets(y,"all"),keep,models$normal)
print(head(first$coefficient))
print(head(first$score))

# 29kc07.3  Reverse the adult library halves and omit all chromosomes ----
# A and B hold different outcome libraries. The predictor
# measurements stay fixed. The null prediction always uses
# the training mean from the other 18 chromosomes.
for (stage in stages) {
  prefix <- file.path(out,paste0("propensity_",stage,"_"))
  d <- readRDS(paste0(prefix,"inputs.rds"))
  stopifnot(identical(example$landmark,d$landmark))
  coefficients <- scores <- ranks <- list()
  for (source_set in names(test_sets)) {
    held_set <- test_sets[[source_set]]
    train <- targets(y,source_set)
    test <- targets(y,held_set)
    estimates <- array(NA_real_,c(nrow(d),2L,length(models)),
        dimnames=list(d$landmark,colnames(train),names(models)))
    baseline <- matrix(NA_real_,nrow(d),2L)
    for (chr in autosomes) {
      keep <- d$chrom!=chr
      x <- training_design(d,keep)
      if (source_set=="all")
        ranks[[chr]] <- cbind(d[!keep,.(landmark,chrom)],as.data.table(x[!keep,rank_columns]))
      baseline[!keep,] <- matrix(colMeans(train[keep,]),nrow=sum(!keep),ncol=2L,byrow=TRUE)
      for (model in names(models)) {
        terms <- models[[model]]
        fit <- fit_score(x,train,keep,terms)
        estimates[!keep,,model] <- fit$score
        coefficients[[length(coefficients)+1L]] <- data.table(training=source_set,testing=held_set,
              omitted=chr,model=model,target=rep(colnames(test),each=length(terms)),
              feature=rep(terms,2L),coefficient=as.vector(fit$coefficient))
      }
    }
    stopifnot(all(is.finite(estimates)),all(is.finite(baseline)))
    for (j in 1:2) {
      scores[[length(scores)+1L]] <- cbind(d[,.(landmark,chrom)],training=source_set,
          testing=held_set,target=colnames(test)[j],baseline=baseline[,j],observed=test[,j],
          as.data.table(estimates[,j,]))
    }
    cat(stage,source_set,"to",held_set,prod(dim(estimates)),"predictions\n")
  }
  values <- rbindlist(scores)
  write_precise(values,paste0(prefix,"prediction.tsv.gz"))
  write_precise(rbindlist(coefficients),paste0(prefix,"coefficients.tsv.gz"))
  write_precise(rbindlist(ranks),paste0(prefix,"test_percentiles.tsv.gz"))
  saveRDS(values,paste0(prefix,"prediction.rds"))
}
cat("Saved score and feature records in",out,"\n")
