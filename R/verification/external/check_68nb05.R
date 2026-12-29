# Rscript verification/external/check_68nb05.R
# The large conditional systems are normalized on their diagonals.
# Check exact support and coefficient keys. Slopes permit 2e-8 points
# for differently ordered normal equations and 10-digit release values.
# Condition numbers themselves are compared at 1e-9 relative.
source("verification/external/nano_compare.R")
source("68_response/response_models.R")
ev <- list()
for (prefix in c("phenotype","exact_words")) {
  keys <- c("version","model")
  fields <- c("value","split_min","split_max",if (prefix=="phenotype") interval_fields[-1])
  label <- paste0(prefix,"_")
  by <- list(effects=c("sample","group","variable","outcome"),
          reliability=c("group","variable"),differences=c("comparison","variable","outcome"),
          individual=c("group","sample","variable","outcome","split","sex"))
  for (suffix in names(by)) {
    file <- paste0(label,suffix,".tsv.gz")
    metrics <- if (suffix=="individual") "value" else fields
    ev[[file]] <- compare_nano(response_tables,file,c(keys,by[[suffix]]),metrics,2e-8,5.1e-10)
  }
  file <- paste0(label,"conditioning.tsv")
  ev[[file]] <- compare_nano(response_tables,file,c(keys,"group","sample"),"max_condition",1e-9,1e-9)
}
report <- dplyr::bind_rows(ev)
print(report[report$sign_changes>0,])
save_comparison(report,"verification/external/68nb05.tsv")
