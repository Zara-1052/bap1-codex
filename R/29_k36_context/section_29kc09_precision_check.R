# 29_k36_context/section_29kc09_precision_check.R
# Can the separate R verifier reconstruct all forecasts after a single-precision text export?
# Unit    one adult target, held-library split, model and cross-language read convention
# Inputs  29kc06–08 model definitions and predictions, direct 29r18 counts
# Outputs 29_k36_context/tables/prediction/ corrected refit, historical drift, validation and impact records
# From research/R in mariner_env run
# Rscript 29_k36_context/section_29kc09_precision_check.R

library(data.table)
setDTthreads(1L)
source("29_k36_context/independent_refit.R")
out <- "29_k36_context/tables/prediction"
raw <- "29_raw/tables/precision"
samples <- fread(file.path(raw,"raw_adult_samples.tsv"))[order(condition,rep)]
counts <- fread(file.path(raw,"raw_adult_active_map30.tsv.gz"))
tolerance <- 1e-8
checks <- impact <- precision <- list()
stopifnot(all(samples$condition==rep(c("ctrl","mut"),each=4L)),all(samples$rep==rep(1:4,2L)))

# 29kc09.1  Recreate the old text boundary and its correction ----
# The matrix used in fitting had several single precision
# fields. Their decimal export is shorter than that of the
# same value promoted to double. Read them at their stored
# precision before conversion to double for the corrected fit.
for (stage in c("normal","ub")) {
  prefix <- file.path(out,paste0("propensity_",stage,"_"))
  d <- fread(paste0(prefix,"inputs.tsv.gz"),dec=".")
  features <- fread(paste0(prefix,"features.tsv"))
  predictions <- fread(paste0(prefix,"prediction.tsv.gz"),dec=".")
  metrics <- fread(paste0(prefix,"quality.tsv"),dec=".")
  variable <- unique(features$feature)
  ranked <- unique(features[rank_training==TRUE,feature])
  terms <- split(features$feature,factor(features$model,levels=unique(features$model)))
  float_fields <- c("gc","atac_c","ring_c","z_c","e_ub_c","e_ac_c")
  if (stage=="normal") float_fields <- c(float_fields,"ub_base","ub_response")
  x <- as.matrix(d[,..variable])
  storage.mode(x) <- "double"
  historical <- restored <- x
  for (name in float_fields) {
    historical[,name] <- single_token(x[,name])
    restored[,name] <- float32(historical[,name])
    difference <- abs(historical[,name]-x[,name])
    precision[[length(precision)+1L]] <- data.table(stage,feature=name,changed=sum(difference>0),
           landmark=d$landmark[which.max(difference)],largest=max(difference),
           restored_max=max(abs(restored[,name]-x[,name])))
  }
  stopifnot(max(abs(restored-x))<1e-12,length(ranked)==10L,nrow(d)==4752L,sum(d$new_site)==54L)
  print(head(data.table(landmark=d$landmark,token=historical[,"gc"],restored=restored[,"gc"],
            difference=historical[,"gc"]-restored[,"gc"])))

  # 29kc09.2  Recompute targets using just the eight adult counts ----
  matched <- counts[match(d$landmark,landmark)]
  stopifnot(identical(matched$landmark,d$landmark),all(matched$center==d$center))
  y <- log2(sweep(as.matrix(matched[,samples$key,with=FALSE]),2L,samples$map30,"/")*1e6+.25)
  hash <- vapply(d$landmark,digest::digest,"",algo="sha256",serialize=FALSE)
  for (set in c("all","A","B")) {
    held <- switch(set,all="all",A="B",B="A")
    train <- refit_target(y,set)
    test <- refit_target(y,held)
    selected <- predictions[training==set & testing==held]
    earlier <- refit_all(historical,train,d$chrom,terms,ranked)
    corrected <- refit_all(restored,train,d$chrom,terms,ranked)

    # 29kc09.3  Count the impact beyond the verifier's first failure ----
    # The historical program stops at its first discrepancy.
    # Continue those calculations here only to quantify the
    # sensitivity to the decimal reader. Retain the 1e-8 limit.
    for (j in 1:2) {
      response <- colnames(test)[j]
      panel <- selected[target==response]
      stopifnot(identical(panel$landmark,d$landmark),
          max(abs(corrected$mu[,j]-panel$baseline))<=tolerance,
          max(abs(test[,j]-panel$observed))<=tolerance)
      null <- sum((test[,j]-corrected$mu[,j])^2)
      for (label in names(terms)) {
        expected <- metrics[training==set & testing==held & target==response & model==label]
        recorded <- panel[[label]]
        score <- corrected$fitted[,j,label]
        prior <- earlier$fitted[,j,label]
        error <- abs(score-recorded)
        previous <- abs(prior-recorded)
        q <- 1-sum((score-test[,j])^2)/null
        auc <- rank_auc(recorded,d$new_site)
        allowed <- cutoff_range(recorded,d$new_site,713L)
        stopifnot(nrow(expected)==1L,max(error)<=tolerance,abs(q-expected$Q2)<=tolerance,
            abs(auc-expected$peak_auc)<=tolerance,allowed[1L]==expected$min_top15,
            allowed[2L]==expected$max_top15,between(expected$top15,allowed[1L],allowed[2L]))
        key <- data.table(stage,training=set,testing=held,outcome=response,model=label)
        checks[[length(checks)+1L]] <- cbind(key,Q2=q,Q2_error=abs(q-expected$Q2),
              max_point_error=max(error),auc_refit=rank_auc(score,d$new_site),auc_recorded=auc,
              possible_min=allowed[1L],possible_max=allowed[2L])
        first <- which(previous>tolerance)[1L]
        a <- order(-prior,hash,method="radix")[1:713]
        b <- order(-score,hash,method="radix")[1:713]
        impact[[length(impact)+1L]] <- cbind(key,first_bad=d$landmark[first],
              largest_at=d$landmark[which.max(previous)],affected=sum(previous>tolerance),
              original_max=max(previous),corrected_max=max(error),
              delta_Q2=q-(1-sum((prior-test[,j])^2)/null),
              delta_auc=rank_auc(score,d$new_site)-rank_auc(prior,d$new_site),
              switched=length(setdiff(b,a)),extra_peaks=sum(d$new_site[b])-sum(d$new_site[a]))
      }
    }
    cat(stage,set,"to",held,"independent refit complete\n")
  }
}
refit <- rbindlist(checks)
effects <- rbindlist(impact)
print(effects[,.(failed=sum(affected>0),affected=sum(affected),before=max(original_max),
     after=max(corrected_max),changed=sum(switched),extra=sum(extra_peaks)),by=stage])
write_precise(refit,file.path(out,"refit_corrected.tsv"))
write_precise(effects,file.path(out,"refit_historical_impact.tsv"))
write_precise(rbindlist(precision),file.path(out,"refit_input_precision.tsv"))
cat("Saved the two refit comparisons in",out,"\n")
