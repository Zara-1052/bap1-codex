# verification/chromatin/check_28ux.R
# Exact sample keys, intervals and direction decisions. Allow 1e-10
# plus 1e-12 relative for t distribution inversion and OLS (including
# df=1). Require 1e-12 absolute agreement on direct log ratios, plus
# 1e-14 relative for decimal-expanded depths. Preserved printed audit
# intervals keep the earlier five significant digits.
# Working directory: research/R
# Rscript verification/chromatin/check_28ux.R

source("verification/chromatin/compare_printed.R")
out <- "28_spike/tables"
ref <- "../investigations/ub_composition/spike/results"
review <- "../reviews/opus_audit/code_delegates_2/results"
keys <- list(preliminary_ratios=c("count","contrast"),
             per_library_log2="library",replicate_spread=c("mark","genotype"),
             replicate_duplicates=c("mark","quantity","detail"),
             date_differences=c("mark","collection_date"),suffix_pairs=c("mark","pair"),
             mark_summary="mark",pair_sensitivity=c("mark","variant"),genotype_fit_date_adjusted="mark",
             fraction_correlations="set",fraction_depth_within_date="set",ctrl3_historical="public_name")
read <- function(path) fread(path,na.strings=c("","NA"))
for (sheet in names(keys)) {
  group <- if (sheet=="preliminary_ratios") "pilot" else if (sheet %in% c("replicate_duplicates","pair_sensitivity"))
    "precision" else if (sheet %in% c("fraction_correlations","fraction_depth_within_date","ctrl3_historical"))
    "checks" else "expansion"
  file <- paste0(sheet,".tsv")
  x <- read(file.path(out,group,file))
  if (sheet=="ctrl3_historical") file <- "ctrl3_phenotype_from_primary_shares.tsv"
  y <- read(file.path(if(group=="pilot")ref else file.path(ref,"expansion"),file))
  exact <- c("n","n_dates","n_ctrl","n_mut","n_libraries","n_suffix_pairs","resid_df","df","ecoli_ctrl",
             "ecoli_mut","spots","trimmed_pairs","ecoli_pairs","ecoli_pairs_masked","ecoli_unique_masked")
  numeric <- setdiff(names(y)[vapply(y,is.numeric,TRUE)],c(exact,keys[[sheet]]))
  numeric <- numeric[!vapply(y[,..numeric],inherits,logical(1L),what="Date")]
  threshold <- setNames(lapply(numeric,function(field) {
    if (grepl("(^p$|_p$)",field)) return(.05)
    if (grepl("ratio|^lo95$|^hi95$",field)) return(1)
    0
  }),numeric)
  fit <- sheet %in% c("mark_summary","pair_sensitivity","genotype_fit_date_adjusted")
  compare_tables(paste0("28_",sheet),x,y,keys[[sheet]],numeric,
        if(fit)1e-10 else 1e-12,if(fit)1e-12 else 1e-14,thresholds=threshold)
  if (sheet=="fraction_correlations")
      stopifnot(max(abs(x$anova_date_p/y$anova_date_p-1))<1e-9)
}
x <- read(file.path(out,"expansion/date_intervals.tsv"))
earlier <- read("25_assays/tables/uncertainty/date_intervals.tsv")
compare_printed("28_five_intervals",rbind(x,earlier),file.path(review,"four_date_intervals.tsv"),
     "quantity","%.5g",exact=c("n","signflip_p","signflip_floor"))
models <- readRDS(file.path(out,"expansion/date_models.rds"))
for (name in names(models)) {
  d <- models[[name]]
  stopifnot(all(d$design[,1L]==1),all(d$design[,"genotypemut"]==(d$inputs$genotype=="mut")),
    max(abs(d$design%*%d$coefficients-d$fitted))<1e-13,
    all(abs(d$inputs$log2-d$fitted-d$residuals)<1e-13))
}
date <- read(file.path(out,"expansion/date_differences.tsv"))
tests <- readRDS(file.path(out,"expansion/signs.rds"))
for (name in names(tests)) {
  x <- tests[[name]]
  v <- date[mark==name,diff_log2_mut_minus_ctrl]
  stopifnot(nrow(x$signs)==2^length(v),all(abs(x$means-drop(x$signs%*%v)/length(v))<1e-13),
            !anyDuplicated(as.data.frame(x$signs)))
}
power <- read(file.path(out,"precision/detectable_change.tsv"))
positive <- power[mark=="H2AK119ub"]
stopifnot(all(round(100*(positive$approx_ratio-1))==c(31,27,49)))
for (i in seq_len(nrow(power))) {
  x <- power[i]
  result <- power.t.test(n=x$df+1L,delta=x$exact_log2,sd=x$se*sqrt(x$df+1L),
                         sig.level=.05,type="one.sample",strict=TRUE)
  stopifnot(abs(result$power-.80)<1e-10)
}
print(read(file.path(out,"precision/required_pair_sd.tsv")))
signal <- read(file.path(out,"checks/flagged_bin.tsv"))[library=="H2AK119ubLateCtrl1"]
stopifnot(signal$distinct_excluded==94L,signal$change<.015)
cat("Replicate models, audit sign assignments, reported power and flagged-bin counts verified.\n")
