# From research/R in mariner_env   Rscript verification/rna/check_61b.R
source("verification/rna/state_tables.R")
selected <- list.files(file.path(archived61),pattern="^(elements|tiles|ring)(_kb)?_(mid|end.*)[.]parquet$")
stopifnot(length(selected)==14L)
checks <- lapply(selected,function(file) {
  observed <- read61(file.path("insertions",sub("[.]parquet$",".rds",file)))
  stopifnot(all(observed$id==seq_len(nrow(observed))-1L))
  check61(file,observed)
})
checks$counts <- check61("count_checks.tsv",key=c("name","chrom"))
recount <- read61("endpoint_recount.tsv",archived61)
recount$elapsed <- NULL
checks$recount <- check61("endpoint_recount.tsv",expected=recount)
write_checks(do.call(rbind,checks),"verification/rna/61b.tsv")
