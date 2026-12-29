# From research/R in mariner_env run   Rscript verification/rna/check_60f.R
source("60_composition/library_grid.R")
np <- reticulate::import("numpy",convert = FALSE)
input <- file.path(retained_allc,"dyads")
support <- readRDS("60_composition/tables/late_export_available.rds")
archived <- read_npy(file.path(input,"late_export_available.npy"))
stopifnot(identical(as.logical(archived),support),sum(!support) == 27L)
# Recheck all 19 compact count-product hashes used by counts/available.py.
audit <- read.delim("../investigations/counts/results/aligned.tsv")
new <- read.delim("01_measurements/tables/aligned.tsv")
stopifnot(identical(audit$chrom,new$chrom),all(audit$absent_adult_new == new$absent_adult_new))
paths <- file.path("/data2/codex/work/retained/quant/adult",paste0(audit$chrom,".npz"))
audit$observed <- vapply(paths,hash_file,character(1))
stopifnot(all(audit$observed == audit$sha256))
readr::write_tsv(audit[c("chrom","absent_adult_new","sha256","observed")],
                 "verification/rna/60f_sources.tsv",num_threads = 1)
records <- list()
for (kind in c("sum","mod")) {
  matrix <- np$load(file.path(input,paste0("adult_lab_",kind,".npy")),mmap_mode = "r")
  for (i in 1:8) {
    old <- array_from_file(np$take(matrix,i-1L,axis = 1L))
    current <- read_lab(kind,i)
    stopifnot(length(old) == length(current),all(is.finite(old) == is.finite(current)))
    gap <- abs(old-current)
    records[[length(records)+1L]] <- data.frame(kind,label = pool_labels[i],rows = length(old),
      absent = sum(!is.finite(old)),max_abs = max(gap,na.rm = TRUE),errors = sum(gap != 0,na.rm = TRUE))
    if (any(gap != 0,na.rm = TRUE)) print(c(which.max(gap),max(gap,na.rm = TRUE)))
  }
}
results <- do.call(rbind,records)
print(results)
readr::write_tsv(results,"verification/rna/60f.tsv",num_threads = 1)
stopifnot(all(results$errors == 0))
