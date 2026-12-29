# Rscript verification/external/check_56d.R
source("verification/external/direction_arrays.R")
parts <- ev <- list()
stages <- strsplit(Sys.getenv("BAP1_STRAND_STAGES","pilot,WGBS,TAB"),",",fixed=TRUE)[[1]]
label <- if (length(stages)==3L) "56d" else paste("56d",paste(stages,collapse="_"),sep="_")
for (name in stages) {
  file <- paste0("counts_",name,".tsv")
  ev[[name]] <- compare_tables(file.path("56_direction/tables",file),file.path(direction_ref,file),name)
  meta <- paste0("files_",name,".tsv")
  x <- read_tsv(file.path("56_direction/tables",meta))
  y <- read_tsv(file.path(direction_ref,meta))
  keys <- c("sample","source")
  ev[[meta]] <- compare_tables(x[keys],y[keys],meta)
  for (j in seq_len(nrow(y))) {
    id <- y$sample[j]
    reference <- file.path(direction_cache,paste0(id,".npz"))
    stopifnot(digest::digest(file=reference,algo="sha256")==y$sha256[j])
    a <- readRDS(file.path(direction_root,paste0(id,".rds")))
    b <- read_npz(reference)
    parts[[id]] <- direction_arrays(id,a,b)
    cat(id,sum(parts[[id]]$entries),"strand entries\n")
    rm(a,b)
    invisible(gc())
  }
}
save_comparison(do.call(rbind,ev),file.path("verification/external",paste0(label,".tsv")))
write_arrays(parts,label)
