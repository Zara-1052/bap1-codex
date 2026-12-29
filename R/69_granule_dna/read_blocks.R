# 69_granule_dna/read_blocks.R
# Use the original one-based, inclusive spot bounds. The remote command
# is reconstructed solely to inspect the stored request. See 69gd04 for
# the same vdb-dump settings with a complete local archive.
read_command <- function(source,first,last) {
  c("/home/ubuntu/miniconda3/bin/conda","run","--no-capture-output","--prefix",
    "/home/ubuntu/miniconda3/envs/te_analysis","vdb-dump",source,"-T","SEQUENCE","-f",
    "tab","-I","-R",sprintf("%.0f-%.0f",first,last),"-C","READ,(INSDC:quality:text:phred_33)QUALITY",
    "--output-buffer-size","8388608","--disable-multithreading")
}

# Hash very large references by streaming their bytes.
block_digest <- function(path) {
  stream <- file(path,"rb")
  on.exit(close(stream))
  paste0(openssl::sha256(stream))
}

# Each original file contains events for one autosome. The paired-read
# and alignment counts are supplied outside the short probes. Check
# their relationships here, then read each event independently in 69gd05.
inspect_block <- function(row,folder,identities,autosomes) {
  stopifnot(nrow(row)==1L)
  p <- file.path(folder,row$run,sprintf("%.0f",row$first))
  receipt <- file.path(p,"receipt.json")
  doc <- jsonlite::read_json(receipt,simplifyVector=TRUE)
  key <- row[c("run","first","last")]
  spec <- doc$spec
  probe <- if (row$first==1L) 16384L else 0L
  if (!all(unlist(spec[names(key)])==unlist(key)) || spec$archive_md5!=row$md5 ||
      spec$example!=probe || !identical(spec$cmd,read_command(row$archive,row$first,row$last)) ||
      !identical(unlist(spec$refs),identities)) stop("Unexpected request or input in ",receipt)

  events <- unlist(doc$events)
  files <- unlist(doc$parts)
  stopifnot(identical(names(events),autosomes),
            identical(names(files),c("qc.tsv","probe.tab","crosscheck.tsv",paste0(autosomes,".ev"))))
  path <- file.path(p,names(files))
  observed <- vapply(path,block_digest,"",USE.NAMES=FALSE)
  bad <- which(observed!=files)
  if (length(bad)) stop("Unexpected bytes at ",path[bad[1]])
  stopifnot(all(file.size(path[-(1:3)])==8*events),
            length(readLines(path[2L]))==probe,sum(events)>0)
  inventory <- data.frame(key,file=names(files),bytes=file.size(path),sha256=observed,row.names=NULL)

  qc <- read.delim(path[1L])
  stopifnot(identical(qc,doc$qc),nrow(qc)==8L,!anyDuplicated(qc[c("mate","block")]),
            all(qc$pairs==row$last-row$first+1L),nrow(unique(qc[1:6]))==1L,
            all(qc$paired<=qc$exact),all(qc$exact<=qc$centered),all(qc$events==sum(events)),
            sum(qc$paired)>=sum(events),qc$measured[1]<=sum(events),qc$disagree[1]<=qc$overlap[1])
  checksum <- block_digest(receipt)
  summary <- data.frame(key,receipt=checksum,events=sum(events))
  assay <- data.frame(run=row$run,sample=row$gsm,stage=row$stage,chemical=row$channel,
                      first=row$first,last=row$last,receipt=checksum,
                      qc[1,c("pairs","events","overlap","disagree","conflict","measured")])
  list(ranges=summary,counters=data.frame(key,qc,row.names=NULL),files=inventory,assay=assay)
}
