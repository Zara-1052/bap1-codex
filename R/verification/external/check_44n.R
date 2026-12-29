# Rscript verification/external/check_44n.R
# The independent reference for the optional calculation is the fresh
# replay of the relevant source functions, not an archived result.
# Depth and all midpoint counts exact. Allow 2e-10 for logs and t tails.
source("verification/core/compare.R")
source("shared/formats.R")
metadata <- read_tsv("44_valleys/tables/additional_fragments.tsv")
tables <- "44_valleys/tables"
replay <- "verification/external/44n_replay"
ev <- list()
for (i in which(metadata$present)) {
  tag <- paste(metadata$sample[i],metadata$assembly[i],sep="_")
  x <- readRDS(metadata$count_file[i])
  y <- read_parquet(file.path(replay,paste0(tag,".parquet")))
  ev[[tag]] <- compare_tables(x,y,tag)
}
keys <- c("assay","model","window","filter","statistic")
lib <- c(keys,"sample","gt","collection")
for (name in c("splits","libraries","effects")) {
  id <- switch(name,splits=c(lib,"early","late"),libraries=lib,effects=keys)
  x <- read_tsv(file.path(tables,paste0("ub_raw_",name,".tsv.gz")))
  y <- read_parquet(file.path(replay,paste0("ub_",name,".parquet")))
  numeric <- setdiff(names(y),c(id,"n","n_ctrl","n_mut","n_perm"))
  if (name=="effects") {
    for (key in c("delta","lo","hi")) {
      x[[paste0(key,"_direction")]] <- sign(x[[key]])
      y[[paste0(key,"_direction")]] <- sign(y[[key]])
    }
    for (key in c("p","p_perm")) stopifnot(all((x[[key]]<.05)==(y[[key]]<.05)))
  }
  ev[[name]] <- compare_tables(x,y,name,id,numeric,atol=2e-10,rtol=1e-12)
}
save_comparison(do.call(rbind,ev),"verification/external/44n.tsv")
