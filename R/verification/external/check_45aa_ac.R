# Rscript verification/external/check_45aa_ac.R
# Every per-library float32 band and independently computed Frank and
# Zhao field should be exact. Allow 1e-13 for accumulated log means,
# PC1 decimal decoding and the independently refitted coverage model.
source("verification/core/compare.R")
source("shared/formats.R")
original <- "../investigations/acquisition/results"
cached <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/acquisition")
tables <- "45_acquisition/tables"
m <- read_tsv(file.path(tables,"covariate_sources.tsv"))
ev <- list(manifest=compare_tables(m,file.path(original,"covariate_sources.tsv"),"tracks"))
hashes <- read_tsv("02_chromatin_signals/tables/track_hashes.tsv")
for (id in m$track) {
  prefix <- file.path(cached,"covariates",id)
  record <- jsonlite::fromJSON(paste0(prefix,".json"))
  stopifnot(id==record$track,record$src==hashes$sha256[match(id,hashes$track)],
            record$output==digest::digest(file=paste0(prefix,".npy"),algo="sha256"))
  x <- readRDS(file.path("45_acquisition/covariates",paste0(id,".rds")))
  y <- read_npy(paste0(prefix,".npy"))
  colnames(y) <- c("tile","near","flank")
  ev[[id]] <- compare_tables(as.data.frame(x),as.data.frame(y),id)
}
for (name in c("lab","zhao","frank","regional")) {
  x <- readRDS(file.path(tables,paste0(name,"_covariates.rds")))
  y <- read_parquet(file.path(cached,paste0(name,"_covariates.parquet")))
  fields <- if (name %in% c("lab","regional")) names(y)[-(1:4)] else character()
  ev[[name]] <- compare_tables(x,y,name,numeric_fields=fields,atol=1e-13)
}
save_comparison(do.call(rbind,ev),"verification/external/45aa_ac.tsv")
