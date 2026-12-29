# Rscript verification/external/check_54b.R
# Exact every per-mille entry, missing value and mapped coordinate.
# As for 46f, allow 1e-13 relative in sums of decimal fractions.
source("verification/core/compare.R")
source("shared/formats.R")
inputs <- "../investigations/sequence/results"
tables <- "54_tissue/tables"
cache <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/sequence/gu_cortex")
checks <- list()
manifest <- read_tsv(file.path(inputs,"gu_cortex_grid.tsv"))
x <- read_tsv(file.path(tables,"gu_cortex_checked.tsv"))
checks$inputs <- compare_tables(data.frame(x[c("gsm","title")],source=x$sha256),
                               manifest[c("gsm","title","source")],"inputs")
by_chr <- "gu_cortex_by_chr.tsv"
checks$counts <- compare_tables(file.path(tables,by_chr),file.path(inputs,by_chr),"counts",
                               c("chrom","gsm"),c("source_sum","kept_sum"),rtol=1e-13)
for (i in seq_len(nrow(manifest))) {
  file <- file.path(cache,paste0(manifest$gsm[i],".npz"))
  stopifnot(digest::digest(file=file,algo="sha256")==manifest$sha256[i])
}
for (chr in paste0("chr",1:19)) {
  fresh <- readRDS(file.path("54_tissue/cortex",paste0(chr,".rds")))
  old <- readRDS(file.path("46_ring_dna/gu",paste0(chr,".rds")))
  stopifnot(identical(fresh$pos,old$pos),identical(colnames(fresh$milli),manifest$gsm))
  orig <- lapply(manifest$gsm,function(gsm) read_npz(file.path(cache,paste0(gsm,".npz")),chr)[[chr]])
  reference <- do.call(cbind,orig)
  reference[reference<0L] <- NA_integer_
  colnames(reference) <- manifest$gsm
  checks[[chr]] <- compare_tables(as.data.frame(fresh$milli),as.data.frame(reference),chr)
  cat(chr,nrow(reference),"mapped dyads checked\n")
}
save_comparison(do.call(rbind,checks),"verification/external/54b.tsv")
