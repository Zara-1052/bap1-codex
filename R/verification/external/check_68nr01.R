# Rscript verification/external/check_68nr01.R
# Inspect every retained rank array. The columns and all class
# counts are discrete. Only summation order can change rate totals.
source("68_rank/reference_groups.R")
source("verification/external/nano_compare.R")
root <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/nanopore/rank")
manifest <- read_tsv(file.path(nano_reference,"rank_files.tsv"))
rows <- list()
for (chr in autosomes) {
  path <- file.path(root,paste0(chr,".npz"))
  stopifnot(digest::digest(file=path,algo="sha256")==manifest$sha256[match(chr,manifest$chrom)])
  a <- readRDS(rank_file(chr))
  b <- read_npz(path)
  stopifnot(identical(dim(a),dim(b$summary)),identical(dimnames(a)[[3]],b$groups),
            identical(dimnames(a)[[5]],b$columns))
  x <- matrix(a,ncol=9L)
  y <- matrix(b$summary,ncol=9L)
  colnames(x) <- colnames(y) <- rank_fields
  rows[[chr]] <- compare_tables(as.data.frame(x),as.data.frame(y),chr,
               numeric_fields=rank_fields[-1],atol=1e-10,rtol=1e-12)
}
save_comparison(do.call(rbind,rows),"verification/external/68nr01.tsv")
