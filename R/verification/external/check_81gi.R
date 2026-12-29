# Rscript verification/external/check_81gi.R
# Exact group, split, mask, denominator count and missingness patterns.
# Means can use compensated or ordinary sums over thousands of anchors.
# Allow 1e-10 points for means, ratios and log changes, 1e-14 for
# normalized weights. A count averaged across splits is checked to
# 1e-11. Pre- and post-correction inputs use the same group keys.
source("verification/core/compare.R")
source("81_joint_sites/descriptive_profiles.R")
data.table::setDTthreads(1L)
old <- "../investigations/discordance/results"
replay <- "verification/external/iterations/81/description"
tests <- list()
for (name in c("screening","date_means","date_summary","matched_assignments","matched_summary",
               "aggregate_marks","held_profiles")) {
  key <- switch(name,screening=c("split","mask","spec","group"),
     date_means=c("split","mask","spec","group","zone"),date_summary=c("mask","spec","group","zone"),
     matched_assignments=c("comparison","mask","group","zone","assignment"),
     matched_summary=c("comparison","mask","group","zone"),
     aggregate_marks=c("assay","collection","group","zone","mask","spec"),
     held_profiles=c("split","spec","mask","zone","group","assay"))
  binary <- name=="date_means"
  path <- paste0(name,if (name %in% c("date_summary","matched_summary")) ".tsv" else ".tsv.gz")
  x <- if (binary) readRDS(file.path(joint_tables,"date_means.rds")) else read_tsv(file.path(joint_tables,path))
  a <- if (binary) read_parquet(file.path(old,"date_means.parquet")) else read_tsv(file.path(old,path))
  b <- read_parquet(file.path(replay,paste0(name,".parquet")))
  stopifnot(!anyDuplicated(x[key]),!anyDuplicated(a[key]),!anyDuplicated(b[key]))
  continuous <- setdiff(names(x),c(key,"n"))
  if (name %in% c("date_summary","matched_summary")) {
    tests[[paste(name,"average n")]] <- compare_tables(x[c(key,"n")],b[c(key,"n")],
                              paste(name,"average n"),key,"n",1e-11)
    continuous <- c(continuous,"n")
  }
  tests[[name]] <- compare_tables(x,a,name,key,continuous,1e-10)
  tests[[paste(name,"replay")]] <- compare_tables(x,b,paste(name,"replay"),key,continuous,1e-10)
  if (name=="screening")
    tests$earlier <- compare_tables(x,read_parquet(file.path(replay,"initial_screening.parquet")),
                                    "initial screening",key,continuous,1e-10)
}
failure <- read_tsv(file.path(replay,"diagnostic_failure.tsv"))
actual <- read_tsv(file.path(joint_tables,"initial_zero.tsv"))
# The source mentioned one singleton. Identify all eight affected
# populations from the earlier unfiltered selection, including n=4 and n=6.
initial <- read_parquet(file.path(replay,"initial_screening.parquet"))
initial <- initial[initial$mask=="promoter" & initial$spec=="group" & initial$group=="upup", ]
stopifnot(all(actual$n==initial$n[match(actual$split,initial$split)]),
          all(actual$mask=="promoter"),all(actual$spec=="group"))
print(actual[c("split","group","n")])
tests$previous <- compare_tables(actual[names(failure)],failure,"initial failure",c("split","group"))
removed <- read_tsv(file.path(joint_tables,"upup_exclusions.tsv.gz"))
screen <- read_tsv(file.path(joint_tables,"screening.tsv.gz"))
kept <- readRDS(file.path(joint_tables,"date_means.rds"))
stopifnot(all(removed$group=="upup"),max(removed$n)<20,
          all(kept$n[kept$group=="upup"]>=20L),sum(removed$typed_min==0)==nrow(actual))
size <- ifelse(screen$mask=="full",1L,ifelse(screen$mask=="multi",10L,5L))
stopifnot(nrow(removed)+nrow(kept)==sum(size))
# Every individual mass, including sites with zero contribution to
# one group but nonzero weight in another.
weights <- readRDS(file.path(panel_root,"mark_weights.rds"))
table <- dplyr::bind_rows(lapply(names(weights),function(key) {
  fields <- strsplit(key," ",fixed=TRUE)[[1]]
  x <- weights[[key]]
  data.frame(row=rep(as.integer(rownames(x)),ncol(x)),group=rep(colnames(x),each=nrow(x)),
             weight=as.vector(x),mask=fields[1],spec=fields[2])
}))
expected <- read_parquet(file.path(replay,"mark_weights.parquet"))
keys <- c("mask","spec","row","group")
tests$weights <- compare_tables(table,expected,"mark weights",keys,"weight",1e-14)
tests$nonzero <- compare_tables(transform(table,weight=weight>0),transform(expected,weight=weight>0),
                                "contributing sites",keys)
save_comparison(do.call(rbind,tests),"verification/external/81gi.tsv")
