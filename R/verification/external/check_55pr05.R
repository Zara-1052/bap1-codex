# Rscript verification/external/check_55pr05.R
# Compare all bit vectors as text. Exact directions, ranks and
# tail counts. For binned results use 1e-9 points and 12-digit
# relative tolerance. For fitted effects retain the independent
# review's observed tolerances, 2e-6 absolute and 1e-7 relative,
# including recalibration. Test the remaining imbalance at 1e-9.
source("verification/core/compare.R")
source("55_pool_review/pool_assignments.R")
data.table::setDTthreads(1L)
reference <- "../reviews/final"
read_swaps <- function(root,stage) data.table::fread(file.path(root,stage),data.table=FALSE,
      colClasses=c(early_bits="character",adult_bits="character"))
checks <- list()
bits <- c("early_bits","adult_bits")
for (method in c("calibrated","binned")) {
  for (suffix in c("swaps.tsv.gz","assignments.tsv","extremes.tsv")) {
    file <- paste0(method,"_",suffix)
    keys <- switch(suffix,swaps.tsv.gz=c(bits,"P12","adult","test_sex","arm"),
        assignments.tsv=bits,extremes.tsv=c("swapped","term"))
    read <- if (suffix=="extremes.tsv") function(root,name) read_tsv(file.path(root,name)) else read_swaps
    a <- read(pool_tables,file)
    b <- read(reference,file)
    stopifnot(!anyDuplicated(a[keys]),!anyDuplicated(b[keys]))
    fields <- intersect(c(metrics,"KR","Ac","ess","value","minimum","maximum"),names(a))
    other <- setdiff(names(a),"max_imbalance")
    checks[[file]] <- compare_tables(a[other],b[other],file,keys,fields,
         if (method=="binned") 1e-9 else 2e-6,if (method=="binned") 5.1e-12 else 1e-7)
    labels <- function(m) do.call(paste,c(m[keys],sep="|"))
    hit <- match(labels(a),labels(b))
    stopifnot(!anyNA(hit))
    for (field in fields) stopifnot(all(sign(a[[field]])==sign(b[[field]][hit])))
    if ("max_imbalance" %in% names(a)) {
      checks$imbalance <- compare_tables(a[c(keys,"max_imbalance")],b[c(keys,"max_imbalance")],
            "imbalance",keys,"max_imbalance",1e-9)
    }
  }
}
save_comparison(dplyr::bind_rows(checks),"verification/external/55pr05.tsv")

# At the recorded labels cross-check 55b and the four-state
# replication on their own arm and assignment definitions.
reg <- "55_regulatory/tables"
ev <- list()
for (method in c("calibrated","binned")) {
  current <- read_swaps(pool_tables,paste0(method,"_swaps.tsv.gz"))
  actual <- subset(current,early_bits=="0000" & adult_bits=="0000")
  if (method=="calibrated") {
    a <- read_tsv(file.path(reg,"gain_quadratic_main_assignments.tsv.gz"))
    earlier <- subset(a,mode=="core" & model=="calibrated")
    earlier$arm <- c(case="KR",other="Ac",difference="KR_minus_Ac")[earlier$arm]
    earlier$P12 <- earlier$early
    keys <- c("P12","adult","test_sex","arm")
    variables <- c("total_P12_ctrl","total_adult_ctrl","total_P12","total_adult",
                   "total_interaction","mc_adult","hmc_adult")
    atol <- 2e-6
  } else {
    a <- read_tsv(file.path(reg,"replication_assignments.tsv.gz"))
    earlier <- subset(a,age=="gain" & source=="pooled" & design=="difference" & weight=="four_states")
    actual$split <- 10L*actual$P12+actual$adult
    keys <- c("split","arm")
    actual <- aggregate(actual[metrics],actual[keys],mean)
    variables <- c("p12_WT","adult_WT","p12_effect","adult_effect","interaction","M","H")
    atol <- 1e-7
  }
  # Both parent releases also store an explicit difference row.
  # Recompute it before testing all their rows with the original keys.
  case <- actual[actual$arm=="KR",c(keys,metrics)]
  control <- actual[actual$arm=="Ac",c(keys,metrics)]
  others <- setdiff(keys,"arm")
  stopifnot(all(case[others]==control[others]))
  diff <- case
  diff$arm <- "KR_minus_Ac"
  diff[metrics] <- case[metrics]-control[metrics]
  actual <- rbind(actual[c(keys,metrics)],diff)
  y <- setNames(earlier[c(keys,variables)],c(keys,metrics))
  ev[[method]] <- compare_tables(actual[c(keys,metrics)],y,method,keys,metrics,atol,1e-7)
}
save_comparison(dplyr::bind_rows(ev),"verification/external/55pr05_observed.tsv")
