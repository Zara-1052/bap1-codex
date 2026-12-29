# Rscript verification/core/check_02fg.R
# First compare reproduced window measurements with the values used by
# the original developmental analysis. Independent checks for the
# repeated-scale fitted estimates use individual library Welch tests.
source("verification/core/compare.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
folder <- "02_chromatin_signals/identity"
out <- file.path(folder,"rescaled")
windows <- readRDS(file.path(out,"windows.rds"))
labels <- read_tsv(file.path(out,"window_changes.tsv"))
tracks <- unique(labels$track)
measured <- setNames(lapply(tracks,function(id)
                    readRDS(file.path(out,paste0(id,".rds")))[,"recorded"]),tracks)
roots <- c(frank="41_development/tables/frank",zic="41_development/tables/zic",lineage="42_lineage/tables")
ev <- list()
for (panel in names(roots)) for (window in c("core","near","local","regional")) {
  record <- readRDS(file.path(roots[panel],paste0(window,".rds")))
  rows <- which(windows$panel==panel & windows$window==window)
  fields <- c("index_anchor","chrom","start","end")
  a <- cbind(windows[rows,fields],as.data.frame(lapply(measured,"[",rows)))
  key <- paste(panel,window)
  ev[[key]] <- compare_tables(a,record[c(fields,tracks)],key)
  cat(key,nrow(a),"window locations\n")
}
recorded <- read_tsv(file.path(folder,"development.tsv.gz"))
repeated <- read_tsv(file.path(out,"development.tsv.gz"))
key <- c("version","panel","subset","first","second","window","n1","n0","method","mark","age")
subset <- recorded$version=="recorded" | recorded$age=="adult"
stopifnot(all(repeated[subset,"version"]==recorded[subset,"version"]))
ev$baseline <- compare_tables(repeated[subset, ],recorded[subset, ],"unchanged",key,
                  c("delta","se","wt","mut","df","lo","hi","p","min_pair","max_pair"),1e-10)
all <- readRDS(file.path(out,"scores.rds"))
fits <- list()
for (variant in c("exchange","exclude")) {
  manifest <- read_tsv(file.path(folder,paste0(variant,".tsv")))
  scores <- all[[variant]]
  for (panel_id in names(scores)) for (label in c("zac","zub")) {
    r <- manifest[manifest$stage=="early" & manifest$mark==label & manifest$role=="primary", ]
    x <- scores[[panel_id]][r$track, ,drop=FALSE]
    mut <- r$condition=="mut"
    y <- t(apply(x,2,function(v) {
      fit <- t.test(v[mut],v[!mut])
      c(delta=mean(v[mut])-mean(v[!mut]),p=fit$p.value,lo=fit$conf.int[1],hi=fit$conf.int[2])
    }))
    pick <- repeated$version==variant & repeated$panel==panel_id & repeated$mark==label & repeated$age=="early"
    expected <- as.data.frame(y)
    tag <- paste(variant,panel_id,label)
    ev[[tag]] <- compare_tables(repeated[pick,names(expected)],expected,tag,NULL,names(expected),1e-10)
  }
}
save_comparison(do.call(rbind,ev),"verification/core/02fg.tsv")
