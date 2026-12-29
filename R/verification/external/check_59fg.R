# Rscript verification/external/check_59fg.R
# Exact landmark memberships, counts and identity decisions. Allow
# 2e-12 for double log ratios and correlations across 131,550 windows.
source("verification/core/compare.R")
source("59_masking/marker_comparisons.R")
data.table::setDTthreads(1L)
old <- "../investigations/masking/results"
replay <- "verification/external/iterations/59"
checks <- list()
groups <- readRDS(file.path(mask_tables,"landmark_members.rds"))
members <- list()
for (key in names(groups)) for (name in names(groups[[key]])) {
  members[[paste(key,name)]] <- data.frame(screen=key,group=name,position=groups[[key]][[name]]-1L)
}
checks$groups <- compare_tables(do.call(rbind,members),read_parquet(file.path(replay,"landmarks.parquet")),
                              "landmark IDs",c("screen","group"))
for (study in names(pairs_by_study)) {
  for (kind in c("counts","libraries","effects")) {
    prefix <- paste0("landmarks_",study,"_",kind,".tsv")
    ref <- file.path(old,if (kind=="effects") prefix else paste0(prefix,".gz"))
    candidate <- file.path(mask_tables,paste0(prefix,".gz"))
    keys <- c("reference","group","method",if (kind!="effects") "run",if (kind=="counts") "screen")
    label <- paste(study,kind)
    checks[[label]] <- compare_tables(candidate,ref,label,keys,c("signal","local"),2e-12)
  }
}
checks$identities <- compare_tables(file.path(mask_tables,"read_identity.tsv"),file.path(old,"read_identity.tsv"),
                "read identities",c("method","sample","track"),"correlation",2e-12)
x <- readRDS(file.path(mask_tables,"identity_inputs.rds"))
covariates <- file.path(work_root,"retained/acquisition/covariates")
for (name in colnames(x$tracks)) {
  original <- file.path(covariates,paste0(name,".npy"))
  descriptor <- jsonlite::fromJSON(file.path(covariates,paste0(name,".json")))
  stopifnot(descriptor$track==name,file_sha(original)==descriptor$output,
            all(x$tracks[,name]==read_npy(original)[,2]))
}
save_comparison(do.call(rbind,checks),"verification/external/59fg.tsv")
