source("verification/chromatin/compare_printed.R")
source("25_ring1b/ring_windows.R")
out <- "25_ring1b/tables"
origin <- "../reviews/opus_audit/ring1b_propagation"
reference <- file.path(origin,"results")
diffbind <- file.path(reference,"diffbind")
superseded <- file.path(origin,"superseded")
review <- file.path(origin,"verify/results")
logs <- file.path(origin,"logs")
core <- file.path(out,"core")
models <- file.path(out,"models")
lab <- "/data2/rs_256/workdir/DPA/fin_forfigures"
take <- function(path,...) fread(file.path(path,...),na.strings=c("NA",""),integer64="double")
read_effects <- function(path) {
  t <- take(path)
  fields <- tstrsplit(t$key," ",fixed=TRUE)
  t[,peak:=full_key(fields[[1]],fields[[2]],fields[[3]])]
  t[,key:=NULL]
  t
}
# Aggregate files use four decimal places. Independently compare
# every BED-matched 10 bp bin to the printed matrix. Six decimal
# places imply at most half a unit in the sixth decimal, plus 1e-12
# for double-precision mean arithmetic.
heat <- file.path(out,"heatmaps")
old <- take(reference,"challana_matrix_ratios.tsv")
new <- take(heat,"matrix_ratios.tsv")
compare_printed("25aa_matrix",new,old,"matrix","%.4f",exact=c("regions","bins_per_sample"))
direct <- take(heat,"direct_ratios.tsv")[,.(bed=paste0(matrix,".bed"),regions,mean_ctrl,mean_mut,
                                           log2_mut_ctrl=log2_mut_over_ctrl_all_bins)]
compare_printed("25aa_tracks",direct,take(review,"challana_bw_check.tsv"),"bed","%.4f",exact="regions")
registration <- take(heat,"sources.tsv")
log <- readLines(file.path(logs,"junction_and_headers.log"))
stopifnot(all(vapply(registration$target,function(p)any(grepl(p,log,fixed=TRUE)),TRUE)),
          all(registration$prep==260430L),identical(registration$index,9:10))
checks <- rbindlist(lapply(new$matrix,function(tag) {
  f <- readRDS(file.path(heat,paste0(tag,".rds")))
  stopifnot(any(grepl(paste0("/",tag,"/"),log,fixed=TRUE)))
  rbindlist(lapply(registration$label,function(label) {
    x <- f$values[[label]]
    y <- f$direct[[label]]
    distance <- abs(x-y)
    i <- which(distance==max(distance,na.rm=TRUE),arr.ind=TRUE)[1L,]
    data.table(matrix=tag,sample=label,n=length(y),n_missing=sum(is.na(x)),
      max_error=distance[i[1],i[2]],beyond=sum(distance>5e-7+1e-12,na.rm=TRUE),
      source_row=i[1],bed_row=f$index$bed_row[i[1]],bin=i[2],fresh=y[i[1],i[2]],stored=x[i[1],i[2]])
  }))
}))
print(checks)
fwrite(checks,"verification/chromatin/25aa_bins.tsv",sep="\t")
stopifnot(sum(checks$n_missing)==0L,sum(checks$beyond)==0L)
cat(sum(checks$n),"recomputed heatmap cells within their original printed precision.\n")
