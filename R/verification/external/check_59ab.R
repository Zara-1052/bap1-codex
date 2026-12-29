# Rscript verification/external/check_59ab.R
# Exact agreement in every location, visibility flag, missing cell,
# original pool and ordered single-precision measurement.
source("verification/core/compare.R")
source("59_masking/mask_inputs.R")
source("shared/precision.R")
old <- "../investigations/masking/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/masking")
replay <- "verification/external/iterations/59"
data.table::setDTthreads(1L)
x <- masked_loci()
checks <- list()
meta <- read_tsv(file.path(old,"dna_mask.tsv"))
checks$loci <- compare_tables(x,read_parquet(file.path(old,"locus_mask.parquet")),"locus and support")
checks$mask <- compare_tables(file.path(mask_tables,"dna_mask.tsv"),meta[setdiff(names(meta),"sha256")],
                   "mask totals",c("chrom","grid"))
signature <- function(z) digest::digest(writeBin(as.integer(z),raw(),size=4L,endian="little"),
                                      algo="sha256",serialize=FALSE)
identities <- values <- list()
for (chr in autosomes) {
  d <- mask_sites(chr)
  identities[[chr]] <- data.frame(chrom=chr,as.list(vapply(visibility_sets,function(rule)
                      signature(d$pos[d[[rule]]]),"")))
  path <- file.path(retained,paste0(chr,"_grid.npz"))
  expected <- unique(meta$sha256[meta$chrom==chr])
  stopifnot(identical(digest::digest(file=path,algo="sha256",serialize=FALSE),expected))
  ref <- read_npz(path)
  test <- masked_regions(chr)
  stopifnot(all(test$id==ref$ids),identical(test$fields,ref$samples))
  for (name in visibility_sets) {
    a <- test$estimates[[name]]
    b <- ref[[name]]
    stopifnot(identical(dim(a),dim(b)))
    diff <- xor(is.na(a),is.na(b)) | (is.finite(a) & is.finite(b) & a!=b)
    if (any(diff)) {
      i <- which(diff,arr.ind=TRUE)[1, ]
      print(x[test$id[i[1]]+1L, ])
      stop(chr," ",name," ",i[2]," ",i[3]," ",a[matrix(i,nrow=1L)]," ",b[matrix(i,nrow=1L)])
    }
    values[[paste(chr,name)]] <- data.frame(chrom=chr,grid=name,rows=nrow(a),cells=length(a),
                  missing=sum(is.na(b)),failed=sum(diff))
  }
  cat(chr,length(b)*4,"stored cells exact\n")
  rm(test,ref,a,b)
  invisible(gc())
}
write_precise(do.call(rbind,values),"verification/external/59b_cells.tsv")
checks$dyads <- compare_tables(do.call(rbind,identities),file.path(replay,"dyads.tsv"),"site order","chrom")
save_comparison(do.call(rbind,checks),"verification/external/59ab.tsv")
