# Rscript verification/external/check_55jk.R
# Exact window sets from the independently decoded archive and all
# denominators. Ten printed digits with 1e-10 for cancellation at zero.
source("verification/core/compare.R")
audit <- "55_regulatory/audit"
old <- "../reviews/match_audit"
joined <- readRDS(file.path(audit,"em_join.rds"))
ids <- readRDS(file.path(audit,"shared_em.rds"))
stopifnot(identical(ids$take,which(joined$minimum>=3)),all(ids$site==joined$site[ids$take]))
main <- readRDS("57_em/tables/paired.rds")
i <- joined$row[ids$take]
j <- match(ids$samples,main$samples)
stopifnot(all(ids$n==main$depth[i,j,1]+main$depth[i,j,2]),
          all(ids$m==main$methylated[i,j,1]+main$methylated[i,j,2]),
          all(ids$percent==(main$hundredths[i,j,1]+main$hundredths[i,j,2])/200))
keys <- list(depth_assignments=c("screen","sex","group","metric"),depth_results=c("group","measure"),
    coverage_assignments=c("screen","sex","test","arm","omit"),coverage_results=c("test","measure"))
ev <- list()
for (tag in names(keys)) {
  file <- paste0(tag,".tsv")
  x <- read_tsv(file.path(audit,file))
  y <- read_tsv(file.path(old,file))
  fields <- keys[[tag]]
  stopifnot(!anyDuplicated(x[fields]),!anyDuplicated(y[fields]))
  num <- setdiff(names(y),c(fields,"windows","dyads"))
  ev[[tag]] <- compare_tables(x,y,tag,fields,num,1e-10,5.1e-10)
  x[num] <- lapply(x[num],sign)
  y[num] <- lapply(y[num],sign)
  key <- paste0(tag,"_sign")
  ev[[key]] <- compare_tables(x,y,key,fields)
}
save_comparison(do.call(rbind,ev),"verification/external/55jk.tsv")
