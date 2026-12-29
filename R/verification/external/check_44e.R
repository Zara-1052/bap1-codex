# Rscript verification/external/check_44e.R
# Require exact support and per-library float32 means in each window.
source("verification/core/compare.R")
source("shared/formats.R")
tables <- "44_valleys/tables"
ref <- "../investigations/valleys/results"
base <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/valleys")
qc <- rbind(read_tsv(file.path(ref,"li_P39_grid.tsv")),read_tsv(file.path(ref,"li_all_grid.tsv")))
ev <- list(grid=compare_tables(file.path(tables,"li_grid.tsv"),qc,"support",c("chrom","mode")))
for (mode in c("P39","P39Gu","both","bothGu")) {
  x <- readRDS(file.path(tables,paste0(mode,"_joint.rds")))
  y <- read_npz(file.path(base,paste0(mode,"_joint.npz")))
  for (key in c("rows","centers","samples","n"))
    stopifnot(all(x[[key]]==y[[key]]),length(x[[key]])==length(y[[key]]))
  stopifnot(identical(dim(x$observations),dim(y$observations)))
  for (j in 1:4) {
    tag <- paste(mode,j,sep="_")
    old <- y$observations[,j, ]
    colnames(old) <- x$samples
    ev[[tag]] <- compare_tables(as.data.frame(x$observations[,j, ]),as.data.frame(old),tag)
  }
}
save_comparison(do.call(rbind,ev),"verification/external/44e.tsv")
