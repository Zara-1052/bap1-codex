# Rscript verification/external/check_72f.R
# Compare all held predictions and residual ranks, not just Q².
# Means and log features allow 1e-13. Allow 2e-9 percentage points
# for quadratic ridge scores (training moments, Cholesky arithmetic,
# alpha 20) and 1e-11 for aggregate Q² and correlations. Require
# exact fold IDs, no residual rank or added-Q² sign changes.
source("verification/core/compare.R")
source("shared/precision.R")
source("72_tet_changes/gene_groups.R")
fitted <- "72_tet_changes/prediction"
old <- "verification/external/iterations/72"
key <- read_tsv(file.path(old,"fits.tsv"))
data <- readRDS(file.path(fitted,"features.rds"))
actual <- readRDS(file.path(fitted,"predictions.rds"))
coeff <- readRDS(file.path(fitted,"coefficients.rds"))
checks <- list()
feature_report <- list()
for (j in seq_len(nrow(key))) {
  spec <- key[j, ]
  name <- with(spec,paste(group,test_fold,mark,recipe,degree))
  z <- actual[[name]]
  b <- read_parquet(file.path(old,paste0("estimates",spec$fit,".parquet")))
  stopifnot(!is.null(z),nrow(z)==spec$n,all(b$fit==spec$fit))
  fields <- c("pc_pred","ba_pred","ba_extended")
  checks[[name]] <- compare_tables(z,b[names(z)],name,"id",fields,2e-9)
  for (field in fields) {
    y <- if (field=="pc_pred") "pcKO" else "baKO"
    stopifnot(all(sign(z[[field]])==sign(b[[field]])),
       identical(rank(z[[y]]-z[[field]]),rank(b[[y]]-b[[field]])))
  }
  # Confirm the held-out chromosomes and train-only scaling for
  # every model. The extended model includes the observed PC change.
  panel <- data[[paste(spec$group,spec$test_fold)]]
  features <- panel[[spec$recipe]]
  stopifnot(all(panel$id==b$id),all(panel$chrom==b$chrom),length(coeff[[name]])==spec$chromosomes)
  feature_key <- with(spec,paste(group,test_fold,recipe,sep="_"))
  if (is.null(feature_report[[feature_key]])) {
    target <- read_parquet(file.path(old,paste0("features_",feature_key,".parquet")))
    feature_report[[feature_key]] <- compare_tables(data.frame(id=panel$id,features),target,
                            feature_key,"id",names(features),1e-13)
  }
  for (chr in names(coeff[[name]])) {
    test <- panel$chrom==chr
    models <- coeff[[name]][[chr]]
    for (mode in names(models)) {
      x <- as.matrix(features[!test, ,drop=FALSE])
      if (mode=="with_tet") x <- cbind(x,pcKO=b$pcKO[!test])
      fit <- models[[mode]]
      stopifnot(sum(test)==fit$test_n,nrow(x)==fit$train_n,max(abs(colMeans(x)-fit$center))<1e-13,
             max(abs(apply(x,2,sd)*sqrt((nrow(x)-1)/nrow(x))-fit$scale))<1e-12)
    }
  }
}
save_comparison(do.call(rbind,feature_report),"verification/external/72f_features.tsv")
save_comparison(do.call(rbind,checks),"verification/external/72f_predictions.tsv")
summary <- read_tsv(file.path(tet_tables,"gene_predictions.tsv"))
reference <- read_tsv("../investigations/tet_reference/results/gene_predictions.tsv")
out <- compare_tables(summary,reference,"all ridge tests",
         c("group","test_fold","mark","recipe","degree"),c("rho","resid_rho","q2","added_q2"),1e-11)
save_comparison(out,"verification/external/72f.tsv")
stopifnot(all(sign(summary$added_q2)==sign(reference$added_q2)))
cat(length(actual),"designs,",sum(key$n)*3,"held predictions.\n")
