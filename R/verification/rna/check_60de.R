# From research/R in mariner_env run   Rscript verification/rna/check_60de.R
source("verification/rna/check_table.R")
source("60_composition/library_grid.R")
out <- "60_composition/tables"
ref <- "../investigations/composition/results"
source_dir <- file.path(retained_allc,"dyads")
grid <- readRDS(file.path(out,"atlas_grid.rds"))
prior <- read_npz(file.path(source_dir,"coordinates.npz"))
stopifnot(length(grid$reference) == length(prior$all_cg),all(grid$reference == prior$all_cg),
          all(!is.na(grid$slot) == prior$keep),all(grid$slot[prior$keep] == seq_len(sum(prior$keep))))
cat(length(grid$reference),"reference and",sum(prior$keep),"supported coordinates match exactly\n")
records <- list()
for (category in categories) {
  for (half in 0:1) {
    key <- paste0(category,"_",half)
    old <- read_h5(file.path(source_dir,paste0(key,".h5")),"reads")
    new <- get_counts(category,half)
    stopifnot(identical(dim(old),dim(new)),nrow(new) == sum(prior$keep))
    if (any(old != new)) {
      bad <- which(old != new,arr.ind = TRUE)[1, ]
      print(list(key = key,row = bad,old = old[bad[1], ],new = new[bad[1], ]))
      stop("Count disagreement")
    }
    records[[key]] <- data.frame(category,half,n_dyads = nrow(old),modified = sum(new[,1]),depth = sum(new[,2]),
                                  errors = sum(old != new))
    cat(key,length(new),"integers verified\n")
  }
}
readr::write_tsv(do.call(rbind,records),"verification/rna/60e_counts.tsv",num_threads = 1)
files <- c("reference_counts.tsv","reference_provenance.tsv",list.files(ref,pattern = "^reference_first.*[.]tsv$"))
checks <- lapply(files,function(file) compare_sheet(file.path(out,file),file.path(ref,file),file))
write_checks(do.call(rbind,checks),"verification/rna/60de.tsv")
