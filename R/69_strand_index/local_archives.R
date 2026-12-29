# 69_strand_index/local_archives.R
# This is a local-only route for original, normalized SRA files.
# A tabular decoder returns one record per spot. The older FASTQ
# decoder returns eight lines with the two biological mates.
source("69_strand_index/paired_placements.R")
source("69_strand_index/spike_sites.R")
source("69_strand_index/quality_controls.R")

decoder_command <- function(archive,mode="vdb",first=NULL,last=NULL) {
  bin <- Sys.getenv("BAP1_SRA_BIN","/home/ubuntu/miniconda3/envs/te_analysis/bin")
  base <- normalizePath(archive,mustWork=TRUE)
  if (mode=="vdb") {
    args <- c("vdb-dump",base,if (!is.null(first)) c("-R",paste0(first,"-",last)),
         "-T","SEQUENCE","-f","tab","-I","-C","READ,(INSDC:quality:text:phred_33)QUALITY",
         "--output-buffer-size","8388608","--disable-multithreading")
  } else if (mode=="fastq") {
    args <- c("fastq-dump","--split-spot","--skip-technical","--stdout","--readids",
         if (!is.null(first)) c("--minSpotId",first,"--maxSpotId",last),base)
  } else if (mode=="validate") args <- c("vdb-validate",base) else stop("Unknown decoder ",mode)
  args[1] <- file.path(bin,args[1])
  # Restrict toolkit settings and any cache to the local run directory.
  temporary <- tempdir()
  env <- c(paste0("HOME=",temporary),paste0("TMPDIR=",temporary),
           paste0("NCBI_SETTINGS=",file.path(temporary,"ncbi_settings")))
  paste("env",paste(shQuote(c(env,args)),collapse=" "))
}
read_pairs_chunk <- function(stream,run,cycles,first,n,mode) {
  lines <- readLines(stream,n=if (mode=="vdb") n else 8L*n,warn=FALSE)
  z <- if (mode=="vdb") decode_spots(lines,cycles,first) else decode_spot_fastq(lines,cycles,first,run)
  if (nrow(z)!=n) stop(run," short chunk at ",first,", expected ",n," paired rows, read ",nrow(z))
  z
}
# Match the first and last 25,000 complete pairs of the historical
# pilot in spot order, hashing sequence then quality for each spot.
decoder_agreement <- function(archive,run,cycles,spots,size=25000L) {
  compare_chunk <- function(first) {
    last <- first+size-1L
    read_mode <- function(mode) {
      stream <- pipe(decoder_command(archive,mode,first,last),"rt")
      on.exit(close(stream))
      x <- read_pairs_chunk(stream,run,cycles,first,size,mode)
      stopifnot(!length(readLines(stream,n=1L)))
      x
    }
    a <- read_mode("vdb")
    b <- read_mode("fastq")
    stopifnot(identical(a,b))
    content <- paste0(a$a,a$b,a$qa,a$qb,collapse="")
    data.frame(run,first,last,sha256=paste0(openssl::sha256(charToRaw(content))))
  }
  rbind(compare_chunk(1L),compare_chunk(spots-size+1L))
}

# WT2 has 151 cycles, but the original control scan uses only the
# first 76 R1 cycles. Keep strict genomic hits regardless of quality.
# Return exactly the same columns as quality_events() in prefix_records.R.
first_mate_quality <- function(pairs,genome,index) {
  bases <- charToRaw(paste0(substr(pairs$a,7L,70L),collapse=""))
  q <- charToRaw(paste0(substr(pairs$qa,7L,70L),collapse=""))
  candidates <- centered_hits(bases,64L,0L,index)
  match <- check_internal(candidates,bases,genome,64L,0L)
  d <- candidates[match$strict, ]
  ix <- (d$local-1L)*64L+d$offset+1L
  data.frame(chr=d$chr,pos=d$pos,strand=d$strand,y=d$y,offset=d$offset+6L,
             read=pairs$spot[d$local]-1L,phred=as.integer(q[ix])-33L)
}

# Stream one pass. A .calls directory contains only Q20 hits.
# A .quality directory stores the central Phred code in each record
# before the Q20 decision and preserves control read identifiers.
process_spots <- function(stream,run,cycles,total,genome,index,controls,output,
                          mode="vdb",rescan=FALSE,chunk=100000L,limit=total,
                          wt2=FALSE) {
  stopifnot(limit<=total,mode %in% c("vdb","fastq"))
  if (!dir.create(output,recursive=TRUE,showWarnings=FALSE))
    stop("Choose a new directory for ",run,". Existing results are protected at ",output)
  summaries <- hits <- values <- list()
  for (first in seq.int(1,limit,by=chunk)) {
    n <- min(chunk,limit+1-first)
    x <- read_pairs_chunk(stream,run,cycles,first,n,mode)
    mapped <- paired_events(x,total,genome,index,threshold=if (rescan) 0L else 20L)
    summaries[[as.character(first)]] <- data.frame(run,first,mapped$summary)
    split_calls <- split(mapped$events,mapped$events$chr)
    for (chr in names(split_calls)) {
      path <- file.path(output,paste0("chr",chr,".ev"))
      connection <- file(path,"ab")
      tryCatch(writeBin(event_bytes(split_calls[[chr]]),connection),finally=close(connection))
    }
    if (rescan) {
      hits[[as.character(first)]] <- modal_control(x$spot,x$a,x$qa,controls$templates,total)
    } else if (wt2 && first<=7000000L) {
      r <- x[x$spot<=7000000L, ]
      reads <- list(spot=r$spot,sequence=substr(r$a,1,76),quality=substr(r$qa,1,76))
      hits[[as.character(first)]] <- spike_matches(reads,controls$templates)
      values[[as.character(first)]] <- first_mate_quality(r,genome,index)
    }
    if (first==1 || (first+n-1)%%5000000==0) cat(run,first+n-1,"paired spots processed\n")
  }
  if (length(readLines(stream,n=1L))) stop(run," extra reads after spot ",limit)
  data <- bind_rows(summaries)
  write_precise(data,file.path(output,"alignment.tsv"))
  if (rescan || wt2) {
    saveRDS(bind_rows(hits),file.path(output,"controls.rds"))
    if (!rescan) saveRDS(bind_rows(values),file.path(output,"R1_quality.rds"))
  }
  data
}
