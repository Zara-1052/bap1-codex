# 29_chromhmm/heatmap_measurements.R
# Read a deepTools matrix in short groups of rows. An individual
# output retains the original coordinate order, the mean over all
# rows at each 10 bp position and each region's mean per animal.
read_state_matrix <- function(spec,libraries,bed,chunk=500L) {
  stream <- gzfile(spec$path,"rt")
  on.exit(close(stream))
  header <- jsonlite::fromJSON(substring(readLines(stream,n=1L),2L))
  b <- header$sample_boundaries
  labels <- header$sample_labels
  n <- header$group_boundaries[2L]
  stopifnot(identical(labels,libraries$label),all(diff(b)==1000L),
            header[["missing data as zero"]],!header[["skip zeros"]],n==nrow(bed))
  full <- centre <- matrix(NA_real_,n,length(labels),dimnames=list(NULL,labels))
  profile <- matrix(0,1000L,length(labels),dimnames=list(NULL,labels))
  keys <- list()
  # Keep the older sequential addition for the two archived
  # correlation matrices. At exact ties it can affect rank.
  identity <- spec$id=="S3" && spec$mark=="H2AK119ub"
  sequential <- if (identity) full else NULL
  cat(format(Sys.time()),"reading",spec$matrix,"\n")
  for (start in seq.int(1L,n,by=chunk)) {
    i <- start:min(start+chunk-1L,n)
    text <- readLines(stream,n=length(i))
    x <- data.table::fread(text=text,sep="\t",header=FALSE,showProgress=FALSE,
                     na.strings=c("nan","NA"),nThread=1L)
    stopifnot(nrow(x)==length(i),ncol(x)==6L+tail(b,1L))
    keys[[as.character(start)]] <- x[,.(chrom=V1,start=V2,end=V3,reported=V4)]
    # The six metadata fields precede all numeric blocks. Header
    # boundaries are zero-based. Bins 451 through 550 give ±500 bp.
    columns <- as.list(x)
    for (j in seq_along(labels)) {
      indices <- 6L+b[j]+1:1000
      values <- do.call(cbind,columns[indices])
      if (anyNA(values)) {
        print(head(which(is.na(values),arr.ind=TRUE)))
        stop("Unexpected missing bin in ",spec$path," block starting ",start)
      }
      profile[,j] <- profile[,j]+colSums(values)
      full[i,j] <- rowMeans(values)
      centre[i,j] <- rowMeans(values[,451:550,drop=FALSE])
      if (identity) sequential[i,j] <- Reduce("+",columns[indices])/1000
    }
    if ((start-1L)%%25000L==0L)
       cat(format(Sys.time()),spec$matrix,"through row",tail(i,1L),"of",n,"\n")
  }
  stopifnot(length(readLines(stream,n=1L))==0L)
  coordinates <- data.table::rbindlist(keys)
  coords <- c("chrom","start","end")
  stopifnot(!anyDuplicated(coordinates,by=coords),!anyDuplicated(bed,by=coords))
  index <- bed[coordinates,on=coords,which=TRUE]
  if (anyNA(index)) {
    print(head(coordinates[is.na(index)]))
    stop("State matrix contains an unknown coordinate in ",spec$matrix)
  }
  # deepTools renames repeated fourth-column labels, for example
  # 3, 3_r1, 3_r2. Preserve the emitted text and check its state.
  label <- sub("_r[0-9]+$","",coordinates$reported)
  stopifnot(all(as.integer(label)==bed$number[index]))
  coordinates[,bed_row:=bed$row[index]]
  profile <- profile/n
  stopifnot(max(abs(colMeans(full)-colMeans(profile)))<1e-10,
            max(abs(colMeans(centre)-colMeans(profile[451:550,])))<1e-10)
  list(keys=coordinates,profile=profile,window=full,centre=centre,sequential=sequential)
}
