# Rscript verification/external/check_83be.R
# All discrete decisions, eligibility, site data, pool identity and
# first-screen flags exact. Use 1e-10 for weighted means, sums and the
# interval reductions, 1e-13 relative for effective sample sizes.
source("verification/core/compare.R")
source("83_local_chemistry/local_effects.R")
data.table::setDTthreads(1L)
old <- "../investigations/discordance/results"
ref <- "verification/external/iterations/82/controls"
tests <- list()
for (name in c("logit","odds","cg_pair_profiles","dynamic_range","window_occurrence","first_screen","first_screen_counts")) {
  binary <- name %in% c("logit","cg_pair_profiles")
  f <- if (name %in% c("window_occurrence","first_screen")) paste0(name,".tsv.gz") else paste0(name,".tsv")
  x <- if (binary) readRDS(file.path(chemistry_tables,paste0(name,".rds"))) else read_tsv(file.path(chemistry_tables,f))
  y <- read_parquet(file.path(ref,paste0(name,".parquet")))
  keys <- switch(name,logit=c(allocation_keys,"zone"),odds=c(model_keys,"zone","contrast"),
      cg_pair_profiles=c(allocation_keys,"pair","strata"),dynamic_range=c(model_keys,"pair","strata","contrast"),
      window_occurrence=c("comparison","group","assignment","metric","subset"),
      first_screen=c("comparison","group","row"),first_screen_counts=c("comparison","group"))
  approx <- switch(name,first_screen=character(),first_screen_counts=character(),
            window_occurrence=c("retained","ess","core","mid","outer","median_gap",grep("_pct$",names(y),value=TRUE)),
            setdiff(names(y),keys))
  stopifnot(!anyDuplicated(x[keys]),!anyDuplicated(y[keys]))
  if (name=="first_screen") for (column in c("midpoint","n_atac")) {
    # These two element-only fields are absent for all transferred
    # windows. fread infers logical NA in a column containing no numbers.
    stopifnot(all(is.na(x[[column]])),all(is.na(y[[column]])))
    x[[column]] <- as.numeric(x[[column]])
  }
  tests[[name]] <- compare_tables(x,y,name,keys,approx,1e-10,1e-13)
  if (name!="logit") {
    original <- if (binary) read_parquet(file.path(old,paste0(name,".parquet"))) else read_tsv(file.path(old,f))
    if (name=="first_screen") {
      for (k in names(x)[vapply(x,is.logical,TRUE)]) original[[k]] <- as.logical(original[[k]])
      # The decimal rendering of full-precision weight and profile
      # numbers is compared separately to the exact binary check.
      approx <- c("w11F","w11M","core","outer",grep("_(T9|T11|CAC)$",names(x),value=TRUE))
    }
    tests[[paste(name,"saved")]] <- compare_tables(x,original,paste(name,"saved"),keys,approx,1e-10,1e-13)
  }
  if (name %in% c("odds","dynamic_range")) {
    j <- match(do.call(paste,x[keys]),do.call(paste,y[keys]))
    for (field in grep("_(change|lower|upper)$",names(x),value=TRUE))
      stopifnot(all(sign(x[[field]])==sign(y[[field]][j])))
  }
}
save_comparison(do.call(rbind,tests),"verification/external/83be.tsv")
