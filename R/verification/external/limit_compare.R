source("verification/core/compare.R")
source("87_activity_limits/profile_data.R")
data.table::setDTthreads(1L)
review <- "../reviews/synthesis_activity"
releases <- "verification/external/iterations/87u/releases2"
capture <- "verification/external/iterations/87u/profiles2"
path_name <- function(name) paste0(name,if(name %in% c("thinning","decile_libraries")) ".tsv.gz" else ".tsv")
limits_table <- function(name) read_tsv(file.path(limit_tables,path_name(name)))
# Require exact sampling keys, counts, masks and df. Different orders
# of accumulation and inverse-t implementations justify 2e-10 plus
# 1e-11 relative for weighted means and intervals. Test original
# display independently against the issuing code's unrounded replay.
profile_keys <- function(tab,fields) {
  columns <- lapply(tab[fields],function(x) {
    if (is.numeric(x) && !inherits(x,"Date")) sprintf("%.17g",as.numeric(x)) else as.character(x)
  })
  do.call(paste,c(columns,list(sep="|")))
}
check_profile <- function(name,keys,exact=character(),atol=2e-10,rtol=1e-11,x=limits_table(name)) {
  y <- read_parquet(file.path(capture,paste0(name,".parquet")))
  published <- file.path(review,"results",path_name(name))
  fresh <- file.path(capture,path_name(name))
  digest_plain <- function(f) {
    if (!endsWith(f,".gz")) return(tools::md5sum(f)[[1]])
    con <- gzfile(f,"rb")
    on.exit(close(con))
    digest::digest(readBin(con,"raw",1e7),algo="md5",serialize=FALSE)
  }
  stopifnot(digest_plain(published)==digest_plain(fresh),!anyDuplicated(x[keys]),!anyDuplicated(y[keys]))
  discrete <- c(keys,exact,"sample","target","age","mark","zone","group","date","denominator","status",
        "dropped","subset","genotype","parameter_name","valid","panel","rank_dates","ac_hold","locations",
        "n_high","n_low","n_sites","n_controls","n","df","k","c","h","n_valid","n_ctl_hold","first_valid",
        "low_bin","high_bin","n_train","n_lib","clearance","eligible","tiles","k_tiles","p7","p60",
        "proportion","depth","iteration","days_since_P6","replicate","nominal_postnatal_day")
  real <- setdiff(names(y)[vapply(y,is.numeric,TRUE)],discrete)
  out <- compare_tables(x,y,name,keys,real,atol,rtol)
  # Any sign reversal of an estimate or interval endpoint matters.
  j <- match(profile_keys(x,keys),profile_keys(y,keys))
  stopifnot(!anyNA(j),!anyDuplicated(j))
  for (f in intersect(real,c("lo","hi","delta","effect","gap_lower","gap_upper","prob_diff","prob_lower",
               "prob_upper","tile_delta_pp","tile_lo_pp","tile_hi_pp","min_mut_minus_max_hi",
               "max_mut_minus_min_lo","residual"))) {
    changed <- which(sign(x[[f]])!=sign(y[[f]][j]))
    if (length(changed)) {print(x[changed[1],]);stop(name," changed sign in ",f)}
  }
  out
}
