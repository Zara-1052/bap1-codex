# Rscript verification/external/check_59h.R
# Every fixed membership, raw threshold, denominator and count exact.
# The 11-digit weights in 55b2 are shared between languages. Allow
# 2e-15 for their readback, 2e-11 for aggregate log differences,
# 2e-12 relative on the wider CPM scales. All omissions checked.
source("verification/core/compare.R")
source("59_masking/paired_signals.R")
data.table::setDTthreads(1L)
old <- "../investigations/masking/results"
replay <- "verification/external/iterations/59/windows"
sets <- readRDS(file.path(mask_tables,"fixed_groups.rds"))
weights <- list()
for (split in names(sets)) for (group in names(sets[[split]]))
  weights[[paste(split,group,sep="_")]] <- sets[[split]][[group]]
actual <- as.data.frame(weights,check.names=FALSE)
ref <- read_parquet(file.path(replay,"weights.parquet"))
stopifnot(all((as.matrix(actual)>0)==(as.matrix(ref[names(actual)])>0)))
tests <- list(weights=compare_tables(actual,ref,"fixed weights",NULL,names(actual),2e-15))
saved <- readRDS(file.path(mask_tables,"omissions.rds"))
for (study in names(pairs_by_study)) {
  genome <- readRDS(file.path(mask_tables,paste0("paired_",study,"_genome.rds")))
  original <- read_parquet(file.path(old,paste0("paired_",study,"_genome.parquet")))
  fields <- grep("_(ctrl|mut|logFC|mean_log)$",names(original),value=TRUE)
  tests[[study]] <- compare_tables(genome,original,paste(study,"genome"),NULL,fields,2e-11,2e-12)
  for (name in grep("_logFC$",fields,value=TRUE)) for (threshold in c(-.5,0,.5)) {
    stopifnot(all((genome[[name]]>threshold)==(original[[name]]>threshold)),
              all((genome[[name]]<threshold)==(original[[name]]<threshold)))
  }
  for (table in c("samples","counts","effects")) {
    name <- paste0("paired_",study,"_",table,".tsv.gz")
    desired <- read_tsv(file.path(old,name))
    keys <- switch(table,samples=c("index","rule","band","group","split","run"),
         counts=c("index","rule","band","group","split"),
         effects=c("index","filter","band","group","term"))
    continuous <- switch(table,samples="cpm",counts=setdiff(names(desired),c(keys,"n","n3","n_gain","n_loss")),
                 effects=c("value","lo","hi"))
    label <- paste(study,table)
    tests[[label]] <- compare_tables(file.path(mask_tables,name),desired,label,keys,continuous,2e-11,2e-12)
  }
  profiles <- saved[[study]]
  fresh <- do.call(rbind,lapply(names(profiles),function(key) {
    info <- strsplit(key," ",fixed=TRUE)[[1]]
    data.frame(index=info[1],rule=info[2],band=info[3],group=info[4],omit=rownames(profiles[[key]]),
               profiles[[key]],row.names=NULL)
  }))
  ref <- read_parquet(file.path(replay,paste0(study,"_omissions.parquet")))
  keys <- c("index","rule","band","group","omit")
  tests[[paste(study,"omitted")]] <- compare_tables(fresh,ref,paste(study,"omitted"),keys,
                                                  setdiff(names(ref),keys),2e-11,2e-12)
}
save_comparison(do.call(rbind,tests),"verification/external/59h.tsv")
