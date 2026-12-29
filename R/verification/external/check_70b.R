# Rscript verification/external/check_70b.R
# Values read from BigWigs are single precision and should match
# exactly. Permit 1e-13 absolute in the independent cumulative sums
# and 1e-14 in chromosome means. The printed six-decimal table is
# itself checked exactly, including independently rounded changes.
source("verification/core/compare.R")
source("70_purkinje/strand_profiles.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
root <- "70_purkinje"
old <- "../investigations/tet_reference"
cache <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/tet_reference")
checks <- list()
checks$grid <- compare_tables(file.path(root,"tables/grid.tsv"),file.path(old,"results/grid.tsv"),
       "grid",c("chrom","age"),c("mean_m","mean_h"),1e-14)
original <- read_tsv(file.path(old,"historical/tet_ko_gene_signal.tsv"))
recreated <- read_tsv(file.path(root,"historical/tet_ko_gene_signal.tsv"))
checks$lab <- compare_tables(recreated,original,"historical table")
remade <- read_tsv(file.path(root,"tables/body_signals.tsv.gz"))
reference <- read_tsv(file.path(old,"results/legacy_remade.tsv.gz"))
fields <- c("gene","chr","start","end","n_wt","n_ko",grep("^re_",names(reference),value=TRUE))
checks$bodies <- compare_tables(remade[remade$chr!="chrX",fields],reference[fields],"autosomal body",
           "gene",grep("^re_",fields,value=TRUE),1e-13)
# Explicitly reproduce the stopped initial range check on the raw values.
ranges <- read_tsv(file.path(root,"tables/track_ranges.tsv"))
first <- ranges[ranges$outside>0, ][1, ]
stopifnot(first$chrom=="chr1",first$age=="p0",first$mark=="h",first$first==3406396L,
          first$outside==429L,first$first_value<0)
print(first)
report <- list()
for (chr in paste0("chr",1:19)) {
  x <- pc_grid(chr)
  y <- read_npz(file.path(cache,paste0(chr,".npz")))
  stopifnot(all(x$pos==y$p),identical(dim(x$raw),dim(y$raw)))
  for (i in 1:4) for (j in 1:2) for (s in 1:2) {
    a <- x$raw[,s,i,j]
    b <- y$raw[,s,i,j]
    mismatch <- xor(is.na(a),is.na(b)) | (!is.na(a) & !is.na(b) & a!=b)
    report[[paste(chr,i,j,s)]] <- data.frame(chrom=chr,strand=s-1L,age=pc_tracks[i],form=pc_marks[j],
            entries=length(b),missing=sum(is.na(b)),failed=sum(mismatch),first_pos=x$pos[which(mismatch)[1]])
  }
  cat(chr,length(x$pos),"ordered dyads checked\n")
  rm(x,y)
  invisible(gc())
}
audit <- do.call(rbind,report)
write_precise(audit,"verification/external/70b_strands.tsv")
cat(sum(audit$entries),"array observations,",sum(audit$failed),"failures\n")
save_comparison(do.call(rbind,checks),"verification/external/70b.tsv")
stopifnot(sum(audit$failed)==0)
