# Rscript verification/external/check_56ga0102.R
source("56_gabel/mm9_calls.R")
source("verification/external/direction_checks.R")
reference <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/direction/gabel")
checks <- list()
checks$inputs <- direction_file("gabel_inputs",NULL,"gsm",folder=gabel_tables)
checks$support <- direction_file("gabel_support",NULL,c("gsm","chrom"),folder=gabel_tables)
# Bytes and hashes of two different formats identify the two artifacts.
# Validate each, then compare all logical fields, including zero counts.
new <- read_tsv(file.path(gabel_tables,"gabel_files.tsv"))
old <- read_tsv(file.path(original_direction,"gabel_files.tsv"))
keys <- c("gsm","label","source","rows","m","n")
checks$files <- compare_tables(new[keys],old[keys],"library totals","gsm")
arrays <- list()
for (j in seq_len(nrow(new))) {
  sample <- new$gsm[j]
  k <- match(sample,old$gsm)
  path <- file.path(reference,paste0(sample,".npz"))
  own <- file.path(gabel_grids,paste0(sample,".rds"))
  stopifnot(file.size(own)==new$bytes[j],file_sha(own)==new$sha256[j],
            file.size(path)==old$bytes[k],file_sha(path)==old$sha256[k])
  a <- readRDS(own)
  b <- read_npz(path)
  stopifnot(identical(names(a),autosomes),setequal(names(b),autosomes))
  for (chr in autosomes) {
    stopifnot(identical(dim(a[[chr]]),dim(b[[chr]])))
    mismatch <- which(a[[chr]]!=b[[chr]],arr.ind=TRUE)
    if (nrow(mismatch)) {
      print(head(mismatch))
      stop(sample," ",chr," different strand counts")
    }
    arrays[[length(arrays)+1L]] <- data.frame(sample,chrom=chr,dyads=nrow(a[[chr]]),
                       cells=length(a[[chr]]),different=nrow(mismatch))
  }
  cat(sample,"all 19 chromosomes exact\n")
}
verified <- do.call(rbind,arrays)
write_precise(verified,"verification/external/56ga_arrays.tsv")
cat(sum(verified$cells),"integer fields verified\n")
save_comparison(do.call(rbind,checks),"verification/external/56ga0102.tsv")
