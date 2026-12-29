# Rscript verification/external/check_87ab.R
# Exact keys, coverage, array contents, date columns and pool roles.
# Allow up to 1e-11 in neighboring measurements only for the effect
# of any difference in a long cumulative sum.
source("verification/external/activity_compare.R")
tests <- list()
for (label in c("grid","peaks")) {
  data <- read_activity(label)
  r <- do.call(cbind,lapply(data$blocks,"[[","values"))
  colnames(r) <- paste0(rep(names(data$blocks),each=2L),"_",0:1)
  measure <- paste0(label,"_measurements")
  tests[[measure]] <- compare_tables(as.data.frame(r,check.names=FALSE),capture(measure),
                                     measure,NULL,grep("^nb",colnames(r),value=TRUE),1e-11)
  target <- paste0(label,"_outcomes")
  tests[[target]] <- compare_tables(data$outcomes,capture(target),target)
  if (label=="grid") {
    tests$neighbors <- compare_tables(data$sites[c("chrom","start","neighbors")],
                                      capture("grid_neighbors"),"neighbors")
  } else {
    for (name in c("controls","other_age")) tests[[name]] <- compare_tables(data[[name]],capture(name),name)
  }
}
for (name in c("activity_files","activity_band_files","transfer_files")) tests[[name]] <- check_source_files(name)
save_comparison(do.call(rbind,tests),"verification/external/87ab.tsv")
