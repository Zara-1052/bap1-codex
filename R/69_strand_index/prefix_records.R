# 69_strand_index/prefix_records.R
# Read three little-endian unsigned 32-bit words per emitted call.
# Their observed ranges all fit signed R integers. The two layouts
# differ in the meaning of the flags word and the upstream filter.
prefix_records <- function(path,quality=FALSE) {
  n <- file.size(path)/12
  stopifnot(n==floor(n),n>0)
  fields <- matrix(readBin(path,integer(),n=n*3,size=4L,endian="little"),nrow=3L)
  stopifnot(ncol(fields)==n,!anyNA(fields),min(fields)>=0L)
  code <- fields[2, ]
  x <- data.frame(chr=code %% 256L,pos=fields[1, ],strand=(code %/% 256L) %% 2L,
            y=(code %/% 512L) %% 2L,offset=(code %/% 65536L) %% 256L,read=fields[3, ])
  if (quality) x$phred <- code %/% 16777216L else x$first <- (code %/% 1024L) %% 2L==1L
  stopifnot(all(x$chr %in% 1:19),all(x$offset %in% 25:49),!is.unsorted(x$read))
  x
}

# Four first mates can be recomputed from partial ENA FASTQs. The
# two WT2 libraries have only the threshold-free matched events.
quality_events <- function(run,root="69_strand_index") {
  if (run %in% c("SRR13665292","SRR13665298")) {
    cache <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/tet_reference")
    x <- prefix_records(file.path(cache,paste0(run,".qual")),quality=TRUE)
  } else {
    file <- file.path(root,"prefix",paste0(run,".rds"))
    x <- readRDS(file)
    x <- x[x$strict,c("chr","pos","strand","y","offset","read","phred")]
  }
  stopifnot(all(x$phred>=0 & x$phred<94),all(x$read>=0 & x$read<7000000L))
  x
}
