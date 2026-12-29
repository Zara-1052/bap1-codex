# 69_granule_dna/lambda_pairs.R
# A candidate has a unique consistent seed on at least one mate.
# 54f supplies the shared placement and error-counting functions.
source("69_strand_index/local_archives.R")
source("54_tissue/control_placements.R")
source("69_granule_dna/read_blocks.R")

read_lambda_pairs <- function(folder,run) {
  mate <- function(k) {
    rows <- readLines(file.path(folder,paste0("raw_",k,".fq")))
    stopifnot(length(rows)%%4L==0L)
    x <- matrix(rows,ncol=4L,byrow=TRUE)
    stopifnot(all(startsWith(x[,1],paste0("@",run,"."))),
              all(x[,3]=="+"),all(nchar(x[,2])==151L & nchar(x[,4])==151L))
    x
  }
  a <- mate(1L)
  b <- mate(2L)
  stopifnot(identical(a[,1],b[,1]))
  spot <- as.integer(sub("^.*[.]","",a[,1]))
  stopifnot(all(diff(spot)>0L),min(spot)>=1L,max(spot)<=2000000L)
  data.frame(spot,a=a[,2],b=b[,2],qa=a[,4],qb=b[,4])
}

select_control_candidates <- function(reads,reference,seeds) {
  placements <- match_controls(reads,reference,seeds)
  valid <- !is.na(placements$first) | !is.na(placements$second)
  reads[valid,]
}

# Optional local archive. Inspect every spot in the two-million-pair
# prefix in small chunks. No network source is accepted by the decoder.
scan_lambda_prefix <- function(archive,run,reference,seeds,chunk=50000L) {
  stream <- pipe(decoder_command(archive,"vdb",1L,2000000L),"rt")
  on.exit(close(stream))
  candidates <- list()
  for (first in seq.int(1L,2000000L,by=chunk)) {
    n <- min(chunk,2000001L-first)
    reads <- read_pairs_chunk(stream,run,151L,first,n,"vdb")
    candidates[[length(candidates)+1L]] <- select_control_candidates(reads,reference,seeds)
  }
  if (length(readLines(stream,n=1L))) stop(run," unexpected data after spot 2,000,000")
  do.call(rbind,candidates)
}

# Verify the original source identities without reading the stored
# calls into the new calculation. The receipt is a separate integrity
# check on the screened reads and exported call file.
lambda_receipt <- function(folder,row,identities) {
  receipt <- file.path(folder,"complete.json")
  doc <- jsonlite::read_json(receipt,simplifyVector=TRUE)
  info <- doc$label
  stopifnot(info$start==1L,info$end==2000000L,info$slot=="prefix",info$run==row$run,
            info$sra_url==row$archive,info$sra_md5==row$md5,
            all(unlist(info[names(identities)])==identities))
  parts <- unlist(doc$products)
  stopifnot(setequal(names(parts),c("calls.parquet","raw_1.fq","raw_2.fq","raw.probe")))
  hashes <- vapply(file.path(folder,names(parts)),block_digest,"",USE.NAMES=FALSE)
  if (any(hashes!=parts)) stop("Changed control file for ",row$run," ",names(parts)[which(hashes!=parts)[1]])
  data.frame(run=row$run,gsm=row$gsm,source=row$archive,first=info$start,last=info$end,
             probe_bytes=file.size(file.path(folder,"raw.probe")),probe=parts[["raw.probe"]],
             calls=parts[["calls.parquet"]],receipt=block_digest(receipt))
}
