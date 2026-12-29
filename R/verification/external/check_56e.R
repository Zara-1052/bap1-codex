# Rscript verification/external/check_56e.R
# All 391 nuclei and all 24 split classes. Confirm exact strand
# indices and count arrays in addition to class-level support.
source("verification/external/direction_arrays.R")
ev <- arrays <- list()
for (kind in c("counts","classes")) {
  file <- paste0("atlas_",kind,".tsv")
  x <- read_tsv(file.path("56_direction/tables",file))
  y <- read_tsv(file.path(direction_ref,file))
  fields <- setdiff(names(y),c("sha256","bytes"))
  keys <- if (kind=="counts") "acc" else c("category","half")
  ev[[kind]] <- compare_tables(x[fields],y[fields],kind,keys)
  for (j in seq_len(nrow(y))) {
    tag <- if (kind=="counts") y$acc[j] else paste(y$category[j],y$half[j],sep="_")
    archive <- file.path(direction_cache,"atlas",paste0(tag,".npz"))
    stopifnot(digest::digest(file=archive,algo="sha256")==y$sha256[j])
    original <- read_npz(archive)
    fresh <- readRDS(file.path("56_direction/atlas",paste0(tag,".rds")))
    arrays[[tag]] <- direction_arrays(tag,fresh,original)
    if (j%%20L==1L || kind=="classes") cat(tag,sum(arrays[[tag]]$entries),"entries\n")
  }
}
save_comparison(do.call(rbind,ev),"verification/external/56e.tsv")
write_arrays(arrays,"56e")
