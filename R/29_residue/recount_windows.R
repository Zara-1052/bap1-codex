# 29_residue/recount_windows.R
# An independent route from the plotted base values or paired
# fragment endpoints to measurements on complete gene windows.
source("29_polycomb/anchor_regions.R")
source("29_coding/block_measurements.R")
recount_root <- "29_residue/tables"
reference_catalog <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")[stage=="adult"]
digests <- fread("02_chromatin_signals/tables/track_hashes.tsv")
track_labels <- fread("29_k36/tables/k36_metadata.tsv")
track_sizes <- c(ac=5L,atac=6L,ub=6L,k36me2=6L,k36me3=6L)
# Enumerate all coding genes intersecting a site and check that
# the entire site is contained in its sole hit. A partial or
# second hit disqualifies the site.
individual_gene <- function(windows,annotation) {
  found <- rep(NA_integer_,nrow(windows))
  overlaps <- integer(nrow(windows))
  for (chr in unique(windows$chrom)) {
    j <- which(annotation$chrom==chr)
    left <- annotation$start[j]
    right <- annotation$end[j]
    for (i in which(windows$chrom==chr)) {
      a <- windows$start[i]
      b <- windows$end[i]
      hits <- which(left<b & right>a)
      overlaps[i] <- length(hits)
      if (length(hits)==1L && left[hits]<=a && right[hits]>=b) found[i] <- j[hits]
    }
  }
  list(index=found,overlaps=overlaps)
}
# Average each unbinned BigWig over all 4,001 bases. The earlier
# pipeline first stored the interval mean in binary32, then
# applied the logarithm in double precision.
unbinned_track <- function(row,windows) {
  file <- row$path
  id <- row$track
  sha <- digests[track==id,sha256]
  stopifnot(file.size(file)==row$size,length(sha)==1L)
  stream <- file(file,"rb")
  checked <- paste0(openssl::sha256(stream))
  close(stream)
  if (checked!=sha) stop("Source checksum changed for ",id)
  if (startsWith(row$mark,"k36")) {
    k <- track_labels[track==id]
    stopifnot(nrow(k)==1L,k$condition==row$condition,k$rep==row$replicate,
          k[["plot"]]==basename(file),k$filename_conflict==(k$dba_id=="S8mut4"))
  }
  bw <- reticulate::import("pyBigWig",convert=FALSE)$open(file)
  on.exit(bw$close())
  i <- order(windows$chrom,windows$start,method="radix")
  y <- numeric(nrow(windows))
  for (j in i) {
    basis <- bw$values(windows$chrom[j],as.integer(windows$start[j]),as.integer(windows$end[j]),numpy=TRUE)
    values <- as.numeric(reticulate::py_to_r(basis))
    stopifnot(length(values)==4001L)
    y[j] <- mean(values)
  }
  stopifnot(all(is.finite(y)),min(y)>=0)
  field <- paste(row$mark,row$condition,row$replicate,sep="_")
  receipt <- data.table(field=field,path=file,sha256=sha,n_windows=nrow(windows),mean_raw=mean(y),depth=NA_real_)
  receipt[,key:=id]
  cat(id,nrow(windows),"windows\n")
  list(record=receipt,signal=historical_log(float32(y)+1))
}
measure_tracks <- function(roster,windows,workers) {
  stopifnot(!anyDuplicated(roster$track))
  for (tag in unique(roster$mark)) for (genotype in unique(roster[mark==tag,condition]))
    stopifnot(all(sort(roster[mark==tag & condition==genotype,replicate])==seq_len(track_sizes[[tag]])))
  result <- parallel::mclapply(seq_len(nrow(roster)),function(i)unbinned_track(roster[i],windows),
                          mc.cores=workers)
  if (any(vapply(result,inherits,TRUE,"try-error"))) stop("Inspect failed BigWig read")
  info <- rbindlist(lapply(result,"[[","record"))
  signal <- as.data.table(setNames(lapply(result,"[[","signal"),info$field))
  list(info=info,signal=signal)
}
