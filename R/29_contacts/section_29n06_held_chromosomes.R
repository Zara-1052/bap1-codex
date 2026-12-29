# 29_contacts/section_29n06_held_chromosomes.R
# Does contact direction help predict the response on an omitted chromosome?
# Unit    a held-out active gain summit, one representative per observed 25 kb bin
# Inputs  29n03 directional features, 29d1 local measurements and 29d4 ridge calculation
# Outputs 29_contacts/tables/ contact_models_*, held-out predictions and individual contributions
# Working directory research/R
# Rscript 29_contacts/section_29n06_held_chromosomes.R

library(data.table)
setDTthreads(1L)
source("29_contacts/nearby_models.R")
out <- "29_contacts/tables"
dir.create(file.path(out,"forecasts"),showWarnings=FALSE)
active <- readRDS("29_polycomb/tables/prediction/matched_sites.rds")
neighborhood <- readRDS(file.path(out,"neighbor_features.rds"))
penalty <- .03
methods <- sort(unique(neighborhood$method),method="radix")
targets <- c("me3_b_d","me3_a_d")
scopes <- c("training","holdout","all")

# 29n06.1  Require a comparison at every distance before fitting ----
# Each map can exclude a different row because of an unobserved
# partner. Within a map, the same summit population is used for
# local, linear, observed, displaced and remote models.
inputs <- function(study,which_map) {
  selected <- switch(study,training=active[held==FALSE],holdout=active[held==TRUE],all=active)
  columns <- c("landmark","chrom",targets,setdiff(full_adjustment,c(required_lags,paste0("heterogeneity",bands))))
  d <- selected[,..columns]
  source <- neighborhood[method==which_map]
  stopifnot(!anyDuplicated(source$landmark),!anyDuplicated(d$landmark))
  x <- source[d,on=.(chrom,landmark),nomatch=NULL]
  x[,included:=rowSums(as.matrix(x[,..required_lags])>0L)==length(bands)]
  x
}
early <- inputs("training","P13_ice_ctrl")
print(early[,.N,by=included])
test <- early[included==TRUE]
specification <- neighbor_models(full_adjustment,"A0_diff")
outcome <- test$me3_b_d
linear <- predict_chromosomes(test,specification$linear,"me3_b_d")
preferred <- predict_chromosomes(test,specification$observed,"me3_b_d")
print(head(data.table(landmark=test$landmark,chrom=test$chrom,outcome,linear,preferred)))
print(prediction_score(outcome,linear,test$chrom)$overall)
print(prediction_score(outcome,preferred,test$chrom)$overall)

# 29n06.2  Repeat the analysis inside each genomic population ----
# Training means the original fourteen chromosomes. Holdout means
# a *new* leave-one-chromosome-out fit within the other five, with
# four chromosomes per training fold. This is not a frozen model
# from the first fourteen chromosomes.
evaluate <- function(records,method_id,fold,adjustment) {
  target <- targets[fold+1L]
  signals <- partner_signals(fold)
  terms <- adjustments[[adjustment]]
  baseline <- predict_chromosomes(records,terms,target)
  estimates <- by_chr <- traces <- fields <- list()
  for (test_name in names(signals)) {
    settings <- neighbor_models(terms,signals[[test_name]])
    for (name in names(settings)) {
      id <- paste(test_name,name)
      predictors <- settings[[name]]
      predicted <- if (name=="local") baseline else predict_chromosomes(records,predictors,target)
      result <- prediction_score(records[[target]],predicted,records$chrom)
      key <- data.table(method=method_id,fold=fold,adjust=adjustment,partner=test_name,model=name)
      estimates[[id]] <- cbind(key,result$overall)
      by_chr[[id]] <- cbind(key,result$chrom)
      traces[[id]] <- predicted
      fields[[id]] <- predictors
    }
  }
  list(scores=rbindlist(estimates),components=rbindlist(by_chr),predictions=do.call(cbind,traces),fields=fields)
}
analyze_map <- function(group,method_id) {
  d <- inputs(group,method_id)
  records <- d[included==TRUE]
  if (nrow(records)<100L) stop("Insufficient rows for ",method_id," in ",group)
  fit <- list()
  for (fold in 0:1) for (adjustment in names(adjustments)) {
    fit[[paste(fold,adjustment)]] <- evaluate(records,method_id,fold,adjustment)
  }
  projections <- list(rows=records[,.(landmark,chrom,me3_b_d,me3_a_d)],
                       predictors=lapply(fit,"[[","fields"),values=lapply(fit,"[[","predictions"))
  path <- file.path(out,"forecasts",paste0(group,"_",method_id,".rds"))
  saveRDS(projections,path)
  scores <- rbindlist(lapply(fit,"[[","scores"))
  contributions <- rbindlist(lapply(fit,"[[","components"))
  cat(group,method_id,nrow(records),"eligible summits,",nrow(scores),"forecasts\n")
  list(scores=scores,contributions=contributions,eligibility=d[,.(landmark,chrom,method,included)])
}

# 29n06.3  Keep both SST precisions and each chromosome's residual total ----
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
for (group in scopes) {
  results <- parallel::mclapply(methods,function(k) analyze_map(group,k),mc.cores=workers,mc.preschedule=FALSE)
  if (any(vapply(results,inherits,TRUE,"try-error"))) stop("A map failed for ",group)
  scores <- rbindlist(lapply(results,"[[","scores"))
  chromosome <- rbindlist(lapply(results,"[[","contributions"))
  membership <- rbindlist(lapply(results,"[[","eligibility"))
  print(scores[method=="P13_ice_ctrl" & fold==0L & adjust=="full" & partner=="change"])
  write_precise(scores,file.path(out,paste0("contact_models_",group,".tsv")))
  write_precise(chromosome,file.path(out,paste0("contact_models_chrom_",group,".tsv.gz")))
  fwrite(membership,file.path(out,paste0("neighbor_model_rows_",group,".tsv.gz")),sep="\t")
  cat("Saved contact prediction results for",group,"in",out,"\n")
}
