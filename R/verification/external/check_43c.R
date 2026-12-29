# Rscript verification/external/check_43c.R
# 2e-10 absolute on means, ranks and intervals for additions over whole
# deciles and t limits. Require exact decisions and exact float32 mark effects
# after parsing the original shortest-decimal representation into float32.
source("verification/external/estimates.R")
source("shared/measurements.R")
reference <- "../investigations/specificity/results"
path <- "43_specificity/tables"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/specificity")
keys <- c("reference","width","train","test","min_signal")
extra <- list(effects=c("decile","outcome"),support=character(),contrasts="outcome",
              libraries=c("decile","sample"),marks=c("decile","mark","stage"))
numeric_fields <- c("training","holdout","frac_lower","frac_higher","mean_ctrl","mean_mut",
                    "delta","lo","hi","early","training_mean","rho","difference","test_atac",
                    "largest_pair","value","mean_fragments_per_10M")
checks <- list()
for (tag in names(extra)) {
  file <- paste0("split_",tag,".tsv")
  x <- read_tsv(file.path(path,file))
  y <- read_tsv(file.path(reference,file))
  floating <- numeric_fields
  if (tag=="libraries") floating <- setdiff(floating,"holdout")
  if (tag=="marks") {
    y$delta <- float32(y$delta)
    floating <- setdiff(floating,"delta")
  }
  checks[[tag]] <- compare_estimates(x,y,tag,c(keys,extra[[tag]]),floating,2e-10,2e-12)
}
deciles <- readRDS(file.path(path,"deciles.rds"))
for (panel in c("frank","lineage")) for (k in 0:1) {
  tag <- paste0(panel,"_split_",k)
  y <- read_parquet(file.path(retained,paste0(tag,".parquet")))
  x <- deciles[[paste(panel,"core",unique(y$train),10)]]
  checks[[tag]] <- compare_tables(x,y,tag,numeric_fields=c("train_atac","holdout_atac"),atol=2e-14)
}
# The different coding-gene denominator test used the very same primary deciles.
sensitivity <- readRDS("42_lineage/tables/distance_deciles.rds")
sites <- readRDS("42_lineage/tables/anchors.rds")
for (train in c("2025-03-10","2025-07-31")) {
  a <- sensitivity[[paste("primary",train)]]
  b <- deciles[[paste("lineage","core",train,10)]]
  stopifnot(all(sites$center[a$row]==b$center),all(sites$chrom[a$row]==b$chrom),all(a$decile==b$decile))
}
save_comparison(do.call(rbind,checks),"verification/external/43c.tsv")
