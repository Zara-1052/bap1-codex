# 29_trimethyl/section_29tk03_prediction.R
# What does H3K36me3 add after H3K27me1 and H3K36me2 have entered the model?
# Unit    one held long gene or within-gene block, with a single total vote per gene
# Inputs  29tk02 calibrations and 29mp02–04 measured predictors, draws, memberships and earlier fits
# Outputs 29_trimethyl/tables/ both stages of predictions, coefficients, errors, model increments and peak exclusions
# From research/R in mariner_env run
# Rscript 29_trimethyl/section_29tk03_prediction.R

library(data.table)
setDTthreads(1L)
source("29_me1_prediction/held_chromosomes.R")
out <- "29_trimethyl/tables"
genes <- readRDS(file.path(out,"genes_profiles.rds"))$features
blocks <- readRDS(file.path(out,"blocks_profiles.rds"))$features
roster <- readRDS(file.path(prediction_root,"memberships.rds"))
draws <- readRDS(file.path(prediction_root,"chromosome_draws.rds"))
autosomes <- colnames(draws)
pairs <- data.table(smaller=c("core","original","control","core","other","without_k36","without_me1"),
                    larger=c("original","control","all","other","all","all","all"))
tests <- data.table(outcome=c(rep("adult",5L),rep("RNA",3L)),version=c("pooled","A","A","B","B",rep("pooled",3L)),
               proxy=c("intact","intact","B","intact","A","intact","A","B"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29tk03.1  Match the same units as the two-mark analysis ----
# Peak exclusion uses a whole gene's retained bases. Even a
# block that is distant from the peak is excluded with its gene.
measured_units <- function(phase,scope) {
  g <- fread(file.path(prediction_root,paste0("me1_gene_",phase,"_features.tsv.gz")),dec=".")
  b <- block_features(phase)
  stopifnot(identical(g$id,genes$id),identical(g$chrom,genes$chrom),all(g$retained_bp==genes$retained_bp),
            identical(b$id,blocks$id),all(b$block==blocks$block & b$bp==blocks$bp),identical(b$chrom,blocks$chrom))
  fields <- grep("^tri_",names(genes),value=TRUE)
  g <- cbind(g,genes[,..fields])
  b <- cbind(b,blocks[,..fields])
  frame <- prediction_data(phase,scope,g,b,roster)
  frame$d[,has_peak:=genes$ever[match(id,genes$id)]]
  stopifnot(!anyNA(frame$d$has_peak))
  frame
}
example <- measured_units("initial","long")
print(example$d[,.(genes=.N,mean_change=mean(tri_change_intact)),by=has_peak])
print(head(example$d[,.(id,adult_effect,k36_effect,me1_effect,tri_change_intact,tri_change_B)]))

# 29tk03.2  Fit seven models on the same omitted chromosomes ----
# For a split adult target, subtract a possible proxy only
# from the other half. The core contains control levels.
# The 'all' stage additionally includes ub and normal profiles.
forecast <- function(frame,phase,scope,test,restriction) {
  keep <- if (restriction=="all") rep(TRUE,nrow(frame$d)) else !frame$d$has_peak
  d <- frame$d[keep]
  w <- frame$w[keep]/sum(frame$w[keep])
  if (test$outcome=="adult" && test$proxy!="intact") stopifnot(test$proxy==opposite[[test$version]])
  terms <- prediction_terms(scope,test$outcome,test$version,phase)
  prefix <- if (phase=="initial") "core" else "reference"
  full <- if (phase=="initial") "complete" else "reference_complete"
  core <- terms$models[[prefix]]
  original <- terms$models[[full]]
  extra <- paste0(c("tri_base_","tri_change_"),test$proxy)
  models <- list(core=core,original=original,control=c(original,extra[1L]),
       without_me1=c(core,"k36_effect",extra),without_k36=c(core,"me1_effect",extra),
       other=c(core,extra),all=c(original,extra))
  stopifnot(!anyDuplicated(models$all),!terms$endpoint %in% models$all)
  x <- fold_matrix(d,c(terms$endpoint,models$all),frame$within)
  y <- x[,terms$endpoint]
  key <- cbind(scope=scope,test,subset=restriction,n=nrow(d),genes=uniqueN(d$id),response=terms$endpoint)
  scores <- slopes <- folds <- errors <- predictions <- list()
  for (name in names(models)) {
    fields <- models[[name]]
    fit <- held_prediction(x[,fields,drop=FALSE],y,w,d$chrom,autosomes)
    error <- weighted_errors(y,fit$predicted,w,d$chrom,autosomes)
    null <- weighted_errors(y,fit$null,w,d$chrom,autosomes)
    if (name=="core") {
      baseline <- null
      units <- d[,.(id,chrom)]
      if (frame$within) units[,block:=d$block]
      units <- cbind(units,observed=y,weight=w,baseline=fit$null)
    }
    stopifnot(max(abs(null-baseline))<1e-9)
    errors[[name]] <- error
    predictions[[name]] <- fit$predicted
    q <- quality(error,null,draws)
    if (restriction=="all" && name %in% c("core","original")) {
      prior <- if (name=="core") prefix else full
      earlier <- previous[scope==key$scope & version==key$version & outcome==key$outcome & model==prior,Q2]
      stopifnot(length(earlier)==1L,abs(q$Q2-earlier)<1e-9)
    }
    scores[[name]] <- cbind(key,model=name,n_features=length(fields),q)
    slopes[[name]] <- cbind(key,model=name,fit$terms)
    folds[[name]] <- cbind(key,model=name,chrom=autosomes,error=error,null=null)
  }
  # Pair errors before taking percentile limits.
  changes <- trials <- list()
  for (i in seq_len(nrow(pairs))) {
    left <- pairs$smaller[i]
    right <- pairs$larger[i]
    stopifnot(all(models[[left]] %in% models[[right]]),length(models[[right]])>length(models[[left]]))
    gain <- errors[[left]]-errors[[right]]
    boot <- as.vector((draws%*%gain)/(draws%*%baseline))
    interval <- quantile(boot,c(.025,.975),names=FALSE)
    changes[[i]] <- cbind(key,pairs[i],delta=sum(gain)/sum(baseline),low=interval[1L],high=interval[2L],
                      better=sum(gain>0),worse=sum(gain<0))
    trials[[i]] <- boot
  }
  list(summary=rbindlist(scores),coefficients=rbindlist(slopes),folds=rbindlist(folds),
    increments=rbindlist(changes),trials=do.call(cbind,trials),
    detail=list(key=key,units=units,features=models,predicted=predictions))
}

# 29tk03.3  Repeat without any adult peak in the gene ----
# Use the same 5,000 chromosome draws before and after exclusion.
# For a within-gene response center all columns in that gene.
for (phase in c("initial","all")) {
  previous <- fread(file.path(prediction_root,paste0("me1_prediction_",phase,"_summary.tsv")),dec=".")
  profiles <- results <- selection <- list()
  for (scope_name in c("long","within_inner")) {
    frame <- measured_units(phase,scope_name)
    scenarios <- if (scope_name=="long") tests else tests[outcome=="adult"]
    for (set in c("all","no_peak")) {
      use <- if (set=="all") rep(TRUE,nrow(frame$d)) else !frame$d$has_peak
      d <- frame$d[use]
      w <- frame$w[use]/sum(frame$w[use])
      for (proxy in c("intact","A","B")) {
        x <- d[[paste0("tri_change_",proxy)]]
        y <- d[[paste0("tri_base_",proxy)]]
        count <- d[[paste0("tri_negative_",proxy)]]
        profiles[[length(profiles)+1L]] <- data.table(scope=scope_name,subset=set,n=nrow(d),genes=uniqueN(d$id),
             proxy=proxy,negative=sum(count),fraction_negative=mean(count)/12,
             rho_original=cor(d$tri_change_intact,x,method="spearman"),mean_baseline=sum(w*y),mean_change=sum(w*x))
      }
      group <- parallel::mclapply(seq_len(nrow(scenarios)),function(i)
                 forecast(frame,phase,scope_name,scenarios[i],set),mc.cores=workers)
      if (any(vapply(group,inherits,TRUE,"try-error"))) stop("Inspect ",scope_name," ",set," fits")
      results <- c(results,group)
      if (set=="all") original <- group else for (i in seq_along(group)) {
        change <- group[[i]]$trials-original[[i]]$trials
        ci <- apply(change,2L,quantile,probs=c(.025,.975))
        a <- original[[i]]$increments$delta
        b <- group[[i]]$increments$delta
        selection[[length(selection)+1L]] <- cbind(scope=scope_name,scenarios[i],pairs,
                 original=a,no_peak=b,delta=b-a,low=ci[1L,],high=ci[2L,])
      }
      cat(phase,scope_name,set,nrow(d),"units\n")
    }
  }
  prefix <- file.path(out,paste0("tri_prediction_",phase,"_"))
  for (field in c("summary","increments","coefficients","folds")) {
    table <- rbindlist(lapply(results,"[[",field))
    if (field=="increments") print(table[subset=="all" & version=="pooled" & proxy=="intact" &
                               smaller=="original",.(scope,outcome,smaller,larger,delta,low,high)])
    suffix <- if (field %in% c("coefficients","folds")) ".tsv.gz" else ".tsv"
    write_precise(table,paste0(prefix,field,suffix))
  }
  write_precise(rbindlist(profiles),paste0(prefix,"profile.tsv"))
  write_precise(rbindlist(selection),paste0(prefix,"selection.tsv"))
  saveRDS(lapply(results,"[[","detail"),paste0(prefix,"predictions.rds"))
}
cat("Saved nested prediction comparisons in",out,"\n")
