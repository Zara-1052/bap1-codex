# Exact bin locations, integer counts, depth gate and seed metadata.
# All stochastic selections use the original PCG64 primitive and ordered
# fragments. The archive kept counts rather than individual draws.
library(data.table)
source("24_normalization/bin_matrices.R")
source("verification/chromatin/compare_tables.R")
source("shared/decimal_input.R")
root <- "24_normalization/tables"
base <- "../reviews/opus_audit/norm_compare"
ref <- file.path(base,"results")
audit <- file.path(base,"verify/results")
read_section <- function(path,chars=character()) {
  d <- fread(path,integer64="double",na.strings=c("NA",""),colClasses=if (length(chars)) list(character=chars) else NULL)
  for (key in names(d)[vapply(d,is.character,TRUE)])
    set(d,i=which(d[[key]]==""),j=key,value=NA_character_)
  d
}

m <- read_section(file.path(root,"mask_counts.tsv"))
rows <- m[,.(readable=sum(readable),far=sum(far),excluded=sum(far_nodb),free=sum(free),bins=sum(total)),
          by=system]
shown <- rows[,sprintf("%s: readable %.1f Mb; far100 %.1f Mb; far100_nodb %.1f Mb; peak-free 10 kb bins %d of %d",
             system,readable*50/1e6,far*50/1e6,excluded*50/1e6,free,bins)]
print(shown)
stopifnot(all(shown %in% readLines(file.path(base,"logs/build_masks.log"))))
registry <- read_section(file.path(root,"libraries.tsv"),chars="unit")
for (release in names(suffixes)) {
  x <- read_section(table_file(root,"library_counts",release),"unit")
  y <- read_section(table_file(ref,"library_counts",release),"unit")
  stopifnot(identical(names(x),names(y)),identical(x$name,y$name))
  compare_tables(paste0("24nc_",release),x,y,"name")
  for (assay in unique(paste(x$system,x$mark,sep="_"))) {
    g <- x[paste(system,mark,sep="_")==assay]
    object <- readRDS(matrix_file(root,g$system[1L],g$mark[1L],release))
    stopifnot(identical(colnames(object$kb),g$name),all(colSums(object$kb)==g$N),
              all(colSums(object$kb10)==g$N),all(colSums(object$kb100)==g$N),
              identical(colnames(object$peaks),g$name),nrow(object$peaks)==g$n_peaks[1L])
    # Reproduce the raw by-column little endian serialization per
    # column and check the exact signed int32 values on return.
    for (series in list(object$kb,object$kb10)) {
      for (index in seq_len(ncol(series))) {
        v <- as.integer(series[,index])
        back <- readBin(writeBin(v,raw(),size=4L,endian="little"),"integer",
                        n=length(v),size=4L,endian="little")
        stopifnot(all(v==series[,index]),identical(v,back))
      }
    }
  }
}
runs <- read_section(file.path(root,"library_counts.tsv"),"unit")
for (i in seq_len(nrow(registry))) {
  row <- registry[i]
  if (row$system!="adult" || row$mark!="H2AK119ub") next
  object <- readRDS(file.path(root,"counts",paste0(row$run,".rds")))
  for (k in 1:3) {
    entry <- object$draws[[paste0("s",k)]]
    independent <- read_section(table_file(ref,"library_counts",paste0("s",k)),"unit")[run==row$run]
    stopifnot(length(entry$sample)==independent$n_kept,entry$probability==independent$downsample,
              !is.unsorted(entry$sample,strictly=TRUE),tail(entry$sample,1L)<=object$eligible)
  }
}
actual <- read_section(file.path(root,"depth_gate.tsv"),"unit")
ref_gate <- read_section(file.path(ref,"class_effects_by_unit.tsv"),"unit")[
           system=="adult" & mark=="H2AK119ub" & method=="M1_depth" & cls %in% c("active","me3_only"),
           .(unit,class=cls,effect)]
compare_tables("24nc_gate",actual,ref_gate,c("class","unit"),"effect",atol=1e-13)
cat("Five count releases, all matrix order checks and 36 draw summaries verified\n")

