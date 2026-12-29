# Rscript verification/external/check_84ab.R
# Allow 1e-10 for double matrix sums, 1e-9 for the two cross-library
# t quantiles. The review printed 11 significant digits. Differences
# to the 8-digit primary display are evaluated on the same archive text
# and again on the fresh 82g results before any rounding.
source("verification/core/compare.R")
source("84_spatial_recount/recount_design.R")
data.table::setDTthreads(1L)
current <- "verification/external/iterations/84/reads"
archive <- "../reviews/synthesis_recount/results"
capture <- function(name) read_parquet(file.path(current,paste0(name,".parquet")))
results <- function(name) read_tsv(file.path(audit_tables,paste0(name,".tsv")))
tests <- list()
x <- readRDS(file.path(audit_tables,"individual.rds"))
ids <- c("zone","panel","group","rot","stage","pair","drop")
metrics <- c("T","M","H","share","CAC","CC")
tests$individual <- compare_tables(x,capture("individual"),"pool and chromosome",ids,metrics,1e-10)
stopifnot(nrow(x)==80000L)
# The first failed assertion used weighted CAC on shared tracks.
old <- subset(x,panel=="main" & stage=="adult" & zone=="core" & group=="U" & drop==0)
z <- tapply(old$CAC,old$pair,mean)
print(z,digits=15)
stopifnot(diff(range(z))>=1e-10,z[1]==z[3],z[2]==z[4],
          any(grepl("np.ptp",readLines(file.path(current,"failure.log")))))
d <- results("recount")
keys <- c("design","comparison","zone","outcome")
values <- setdiff(names(d),keys)
key <- function(x) do.call(paste,x[keys])
stopifnot(!anyDuplicated(key(d)),nrow(d)==1040L)
for (name in c("recount","key_estimates")) {
  got <- results(name)
  tests[[name]] <- compare_tables(got,capture(name),name,keys,values,1e-9)
  tests[[paste0(name,"_text")]] <- compare_tables(got,file.path(archive,paste0(name,".tsv")),
                                                  paste(name,"text"),keys,values,1e-9,5.01e-11)
}
match_effects <- function(path) {
  x <- read_tsv(path)
  main <- subset(x,mask=="main" & spec=="group" & model=="control")
  old <- subset(x,mask=="windows" & spec=="raw_U" & model=="frozen")
  main$design <- "main"
  old$design <- "raw_U"
  by_id <- rbind(main,old)
  ix <- match(key(d),key(by_id))
  if (anyNA(ix)) stop("Missing 82g measurement for ",key(d)[which(is.na(ix))[1]])
  by_id[ix,names(d)]
}
fresh <- match_effects(file.path(match_tables,"effects.tsv.gz"))
prior <- match_effects("../investigations/discordance/results/effects.tsv.gz")
tests$connected <- compare_tables(d,fresh,"connected to 82g",keys,values,1e-9)
tests$prior <- compare_tables(d,prior,"historical 8 digits",keys,values,1e-9,5.01e-8)
changes <- data.frame(d[keys],abs(prior[values]-d[values]))
tests$gaps <- compare_tables(changes,capture("recount_discrepancies"),"differences",keys,values,1e-9)
tests$gaps_text <- compare_tables(changes,file.path(archive,"recount_discrepancies.tsv.gz"),
                                 "printed differences",keys,values,1e-9,5.01e-11)
write_precise(changes,"verification/external/84ab_discrepancies.tsv.gz")
print(vapply(changes[values],max,0,na.rm=TRUE))
stopifnot(!any(sign(as.matrix(d[values]))!=sign(as.matrix(prior[values])),na.rm=TRUE),
          all(is.na(d[d$outcome %in% c("CAC","CC"),c(measured_pairs,"pool_lo","pool_hi")])))
save_comparison(do.call(rbind,tests),"verification/external/84ab.tsv")
