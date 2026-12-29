# Rscript verification/external/check_72ab.R
# Match every mask and draw. Allow 2e-11 percentage points for
# differences between sums of up to 57,000 region means and their
# weighted chromosome totals. Keep all discrete tests exact.
suppressPackageStartupMessages(library(dplyr))
source("verification/core/compare.R")
source("shared/precision.R")
source("72_tet_changes/region_groups.R")
old <- "../investigations/tet_reference/results"
replay <- "verification/external/iterations/71"
history <- "72_tet_changes/historical"
groups <- readRDS(file.path(tet_tables,"element_groups.rds"))
ref <- read_parquet(file.path(replay,"panels.parquet"))
stopifnot(identical(names(groups),names(ref)))
test <- list()
test$groups <- compare_tables(as.data.frame(groups),ref,"anchor membership")
stopifnot(all(pc_draws()==read_npy(file.path(replay,"chromosome_draws.npy"))))
selected <- read_tsv(file.path(tet_tables,"spatial_eligibility.tsv.gz"))
sitechecks <- list()
for (tag in c("common","strict","pconly")) {
  data <- read_parquet(file.path(old,paste0(tag,".parquet")),c("id","window","n"))
  ids <- subset(data,window=="core")
  outer <- subset(data,window=="flank")
  for (k in if (tag=="common") c(1,3) else 1) {
    found <- selected[selected$support==tag & selected$minimum==k, ]
    stopifnot(nrow(found)==nrow(ids),all(found$id==0:(nrow(ids)-1)))
    a <- ids$n[match(found$id,ids$id)]
    b <- outer$n[match(found$id,outer$id)]
    expected <- a>=k & b>=k
    stopifnot(all(found$core==a),all(found$flank==b),all(found$eligible==expected))
    sitechecks[[paste(tag,k)]] <- data.frame(tag,k,anchors=length(a),kept=sum(expected))
  }
}
write_precise(bind_rows(sitechecks),"verification/external/72a_anchors.tsv")
for (name in c("paired","paired_contrasts","paired_libraries","early_pairing")) {
  previous <- name=="early_pairing"
  original <- if (previous) file.path(replay,"spatial_fixed_paired_libraries.tsv.gz") else
      file.path(old,paste0(name,".tsv.gz"))
  a <- read_tsv(file.path(if (previous) history else tet_tables,paste0(name,".tsv.gz")))
  b <- read_tsv(original)
  keys <- switch(name,paired=c("support","minimum","group","window","key"),
         paired_contrasts=c("support","minimum","group1","group0","window","key"),
         c("group","window","key","stage"))
  stopifnot(!anyDuplicated(a[keys]),!anyDuplicated(b[keys]))
  fields <- grep("^lib|^lo$|^hi$|^estimate$",names(b),value=TRUE)
  test[[name]] <- compare_tables(a,b,name,keys,fields,atol=2e-11)
  decisions <- function(x) data.frame(x[keys],positive=x$lo>0,negative=x$hi<0)
  test[[paste(name,"interval")]] <- compare_tables(decisions(a),decisions(b),
                                     paste(name,"interval signs"),keys)
}
# Repeat the original comparison of independent pool fits to
# the group means and require all 1,062 rows to link.
group <- read_tsv(file.path(tet_tables,"paired.tsv.gz")) %>%
   filter(minimum==1,support=="common")
pool <- read_tsv(file.path(tet_tables,"paired_libraries.tsv.gz")) %>%
   mutate(key=paste0(ifelse(stage=="adult","baKO_","baEarly_"),key))
joined <- inner_join(select(pool,group,window,key,n,pool=estimate),
                     select(group,group,window,key,n,group_mean=estimate),
                     by=c("key","group","window","n"),relationship="one-to-one") %>%
   mutate(difference=pool-group_mean)
stopifnot(nrow(joined)==nrow(pool),max(abs(joined$difference))<1e-6)
write_precise(joined,"verification/external/72b_reduction.tsv")
save_comparison(bind_rows(test),"verification/external/72ab.tsv")
