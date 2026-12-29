# Rscript verification/external/check_45af_ag.R
# Ten significant digits plus 1e-9 absolute for accumulated reductions,
# linear solves and near-zero residuals. Weights 1e-11 absolute. Exact
# strata, supports, Newton iteration counts, signed biological results,
# threshold calls and zeros. Inspect near-zero balance residuals separately.
source("verification/core/compare.R")
source("shared/formats.R")
source("45_acquisition/history_variables.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
tables <- "45_acquisition/tables"
old <- "../investigations/acquisition/results"
cached <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/acquisition")
key <- c("study","model","early","late","held_sex")
keys <- list(support=key,by_pool=c(key,"group"),adjustments=c("study","model","group","measure"),
             weight=c(key,"id"))
ev <- list()
for (tag in names(keys)) {
  assignment <- tag=="weight"
  if (assignment) {
    x <- readRDS(file.path(tables,"conditional_weights.rds"))
    y <- read_parquet(file.path(cached,"conditional_weights.parquet"))
    x$positive <- x$weight>0
    y$positive <- y$weight>0
  } else {
    file <- paste0("history_",tag,if (tag=="support") ".tsv" else ".tsv.gz")
    x <- read_tsv(file.path(tables,file))
    y <- read_tsv(file.path(old,file))
  }
  stopifnot(!anyDuplicated(x[keys[[tag]]]),!anyDuplicated(y[keys[[tag]]]))
  fixed <- c(keys[[tag]],"n_control","n_case","strata","initial_mass","status","variables","updates","loss","positive")
  numeric <- setdiff(names(y),fixed)
  if (tag=="by_pool") for (field in readout) {
    x[[paste0(field,"_sign")]] <- sign(x[[field]])
    y[[paste0(field,"_sign")]] <- sign(y[[field]])
  }
  if (tag=="adjustments") {
    a <- x[x$measure %in% readout, ]
    b <- y[y$measure %in% readout, ]
    fields <- c("value","lo","hi","smallest","largest")
    a[fields] <- lapply(a[fields],sign)
    b[fields] <- lapply(b[fields],sign)
    ev$directions <- compare_tables(a,b,"directions",keys[[tag]])
    left <- merge(x,y,by=keys[[tag]],suffixes=c("_R","_archive"))
    changes <- subset(left,sign(value_R)!=sign(value_archive) | sign(lo_R)!=sign(lo_archive) |
                        sign(hi_R)!=sign(hi_archive) | sign(smallest_R)!=sign(smallest_archive) |
                        sign(largest_R)!=sign(largest_archive))
    write_precise(changes,"verification/external/45ag_near_zero.tsv")
    print(head(changes))
  }
  ev[[tag]] <- compare_tables(x,y,tag,keys[[tag]],numeric,atol=if (assignment) 1e-11 else 1e-9,
                               rtol=if (assignment) 0 else 5.1e-10)
}
save_comparison(do.call(rbind,ev),"verification/external/45af_ag.tsv")
