# Rscript verification/external/check_80g.R
# Validate formulas, ordered row memberships and exact values on
# every eligible bin. Separate log-rounding changes in the native
# version from the source arithmetic. Both measurement routes start
# from fresh 80d counts. Do not round before checking tree inputs.
source("verification/core/compare.R")
source("80_discordance/regional_design.R")
source("shared/retained_file.R")
source("shared/precision.R")
old <- "../investigations/discordance/results"
terms <- compare_tables(file.path(discord_tables,"model_terms.tsv"),file.path(old,"model_terms.tsv"),
                  "ordered model pairs")
save_comparison(terms,"verification/external/80g_terms.tsv")
replay <- reticulate::import_from_path("region_source",path="verification/external",convert=FALSE)
replay$load_original(local_object(file.path(old,"regional.parquet")))
x <- model_input()
native <- model_input("R")
log_fields <- c(grep("_raw$|_level$|_rawctrl$|_date[0-9]+$",names(x),value=TRUE),"cov_size")
inputs <- list()
membership <- read_tsv(file.path(discord_tables,"cohorts.tsv.gz"))
stopifnot(all(membership$chrom==x$chrom),all(membership$start==x$start),
          all(membership$tree_fold==(x$chr_n-1L)%%5L))
for (cohort in region_studies) {
  modes <- if (cohort=="outside") "rank" else c("raw","rank")
  columns <- unique(unlist(lapply(modes,function(mode) read_design(mode)$models),use.names=FALSE))
  targets <- if (cohort %in% c("all","local")) regional_targets else regional_targets[1:4]
  reference <- reticulate::py_to_r(replay$cohort_inputs(cohort,as.list(columns),as.list(targets)))
  z <- region_cohort(x,cohort,columns,targets)
  stopifnot(all(z$chrom==membership$chrom[membership[[cohort]]]),all(z$start==membership$start[membership[[cohort]]]))
  inputs[[cohort]] <- compare_tables(z[names(reference)],reference,cohort)
  if (cohort=="all") {
    keys <- intersect(log_fields,names(reference))
    arithmetic <- compare_tables(native[keys],reference[keys],"native log differences",numeric_fields=keys,atol=2e-12)
    save_comparison(arithmetic,"verification/external/80g_native.tsv")
  }
  cat(cohort,nrow(reference),"regions and",ncol(reference),"fields\n")
}
save_comparison(do.call(rbind,inputs),"verification/external/80g.tsv")
