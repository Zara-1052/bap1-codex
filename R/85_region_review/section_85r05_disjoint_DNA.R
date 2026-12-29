# 85_region_review/section_85r05_disjoint_DNA.R
# Does CAC measured in males improve prediction of modified CG in females?
# Unit: a held-out 25 kb bin in an autosome, with the same bins in every fit.
# Inputs: 80e–g ordered features, 85r01 common pilot support and donor identities.
# Outputs: 85_region_review/fits/disjoint_*.rds, tables/disjoint_{predictions.tsv,
#          blocks.tsv.gz,variables.tsv,members.tsv.gz}
# Working directory: research/R
# Rscript 85_region_review/section_85r05_disjoint_DNA.R

suppressPackageStartupMessages(library(dplyr))
source("85_region_review/independent_models.R")
data.table::setDTthreads(1L)
dir.create(review_fits,showWarnings=FALSE)
z <- disjoint_outcomes(review_design(pilot=TRUE))
key <- c("chrom","start","end")
penalty <- .02

# 1. F1 and F2 are independent of the four male pilot donors. Only F1
# also avoids the K36 donors. In that comparison remove all four
# K36 fields, both levels and responses for me2 and me3.
sample <- pilot_models()
strict <- pilot_models(TRUE)
print(setdiff(sample$fields,strict$fields))
print(head(z[c(key,"emseq_CAC","wgbs_CAC","F_T","F_share","F1_T","F1_share")]))
print(setdiff(sample$models$pilots_U,sample$models$Ub))

# 2. Fit 14 models together on each training population. The ridge
# penalty scales with the training sum of squares per feature. Check
# that each test chromosome has no members in the training set.
fit_one <- function(setting,cohort) {
  spec <- pilot_models(setting=="remove_K36")
  d <- region_cohort(z,cohort,spec$fields,spec$targets)
  x <- as.matrix(d[spec$fields])
  y <- as.matrix(d[spec$targets])
  stopifnot(all(is.finite(x)),all(is.finite(y)))
  prediction <- lapply(spec$models,function(n) matrix(NA_real_,nrow(y),ncol(y),dimnames=dimnames(y)))
  models <- list()
  for (chr in autosomes) {
    held <- d$chrom==chr
    fit <- ridge_chromosome(x,y,spec$models,held,alpha=penalty)
    predicted <- predict_centers(x[held,,drop=FALSE],fit)
    stopifnot(fit$n+sum(held)==nrow(x))
    for (name in names(predicted)) prediction[[name]][held, ] <- predicted[[name]]
    models[[chr]] <- fit
  }
  saveRDS(models,file.path(review_fits,paste0("disjoint_",setting,"_",cohort,".rds")))
  # Compute test losses separately, then form the larger-minus-smaller
  # change in Q² and the 19 omission interval on these fixed forecasts.
  totals <- errors <- list()
  for (target in spec$targets) {
    p <- lapply(prediction,function(f) f[,target])
    scores <- compare_forecasts(d,y[,target],p,spec$comparisons)
    totals[[target]] <- data.frame(outcome=target,scores$results,setting,cohort)
    errors[[target]] <- data.frame(outcome=target,scores$blocks,setting,cohort)
  }
  terms <- data.frame(setting,cohort,model=names(spec$models),
                      fields=vapply(spec$models,paste,"",collapse=","),row.names=NULL)
  cat(setting,cohort,nrow(d),"observations and",length(prediction),"models\n")
  list(total=bind_rows(totals),error=bind_rows(errors),terms=terms,members=data.frame(d[key],setting,cohort))
}

# 3. Repeat after removing the within-megabase means from outcomes
# and predictors in neighborhoods with at least 20 joint bins. The
# male CG comparison reuses donors with the pilot and stays separate.
standard <- fit_one("standard","all")
print(filter(standard$total,comparison %in% c("Ub","pilots_after_Ub","Ub_after_pilots","merged_after_Ub")))
runs <- list(standard,fit_one("standard","local"),fit_one("remove_K36","all"),fit_one("remove_K36","local"))
combine <- function(field) bind_rows(lapply(runs,"[[",field))
summary <- combine("total")
print(filter(summary,setting=="remove_K36",comparison %in% c("Ub","pilots_after_Ub","Ub_after_pilots")))
write_precise(summary,file.path(region_tables,"disjoint_predictions.tsv"))
write_precise(combine("error"),file.path(region_tables,"disjoint_blocks.tsv.gz"))
write_precise(combine("terms"),file.path(region_tables,"disjoint_variables.tsv"))
write_precise(combine("members"),file.path(region_tables,"disjoint_members.tsv.gz"))
cat(nrow(summary),"prediction gains saved in",region_tables,"\n")
