# 29_normal_reference/local_archive.R
# Read locally staged SRA files only. The caller chooses accession,
# requested one-based inclusive spot interval and any subsampling.
# The optional Shipman extraction uses its own name convention.
source("29_raw/public_pairs.R")
source("shared/formats.R")

decode_staged_pairs <- function(path,first,last,destination,keep=NULL,length_bp=NULL,
                                read_name=basename(path),toolkit=Sys.getenv("TE_ANALYSIS","/home/ubuntu/miniconda3/envs/te_analysis")) {
  stopifnot(file.exists(path),first>=1L,last>=first,dir.exists(destination))
  files <- file.path(destination,paste0("raw",1:2,".fastq"))
  if (any(file.exists(files))) stop("Use fresh FASTQ paths in ",destination)
  exe <- file.path(toolkit,"bin/vdb-dump")
  args <- c(normalizePath(path),"--disable-multithreading","--rows",paste0(first,"-",last),"--format","fastq1")
  environment <- paste0("HOME=",shQuote(destination)," NCBI_SETTINGS=",shQuote(file.path(destination,"user-settings.mkfg")))
  cmd <- paste(environment,shQuote(exe),paste(shQuote(args),collapse=" "))
  cat(cmd,"\n")
  archive <- pipe(cmd,"rt")
  on.exit(close(archive))
  out <- lapply(files,file,open="wt")
  on.exit(lapply(out,close),add=TRUE)
  retained <- bases <- 0
  for (start in seq.int(first,last,by=20000L)) {
    spot <- start:min(start+19999L,last)
    lines <- readLines(archive,n=8L*length(spot))
    if (length(lines)!=8L*length(spot)) stop("Truncated read set from spot ",start)
    take <- if (is.null(keep)) rep(TRUE,length(spot)) else keep[spot]
    for (mate in 1:2) {
      h <- seq.int(1L+4L*(mate-1L),length(lines),by=8L)
      seq <- lines[h+1L]
      qual <- lines[h+3L]
      expected <- paste0("@",basename(path),".",spot,".",mate)
      valid <- sub(" .*","",lines[h])==expected & startsWith(lines[h+2L],"+") &
                nchar(seq)==nchar(qual) & nchar(seq)>0L
      if (!is.null(length_bp)) valid <- valid & nchar(seq)==length_bp
      if (!all(valid)) stop("Unexpected mate record ",expected[which(!valid)[1]])
      bases <- bases+sum(nchar(seq))
      rewritten <- paste0("@",read_name,".",spot[take],"/",mate)
      if (any(take)) writeLines(as.vector(rbind(rewritten,seq[take],"+",qual[take])),out[[mate]])
    }
    retained <- retained+sum(take)
  }
  stopifnot(!length(readLines(archive,n=1L)))
  status <- close(archive)
  lapply(out,close)
  on.exit(NULL)
  if (length(status) && status!=0L) stop("vdb-dump exit ",status)
  list(paths=files,first=first,last=last,bases=bases,pairs=retained)
}

# Align a zero-based range of the trimmed pair order. The htslib
# decoder emits only alignment fields. The R code in public_pairs.R
# identifies both mates, tests proper placement and forms the span.
map_fragment_range <- function(inputs,offset,number,index,threads,bin,decoder) {
  stopifnot(all(file.exists(inputs)),offset>=0,number>0)
  inspection <- system2(file.path(bin,"bowtie2-inspect"),c("--summary",shQuote(index)),stdout=TRUE)
  targets <- fread(text=paste(grep("^Sequence-",inspection,value=TRUE),collapse="\n"),header=FALSE)
  levels <- paste0("chr",c(1:19,"X","Y"))
  chromosome <- match(targets$V2,levels)
  sizes <- targets$V3[match(levels,targets$V2)]
  stopifnot(!anyNA(sizes))
  args <- c("-p",threads,"--dovetail","--phred33","--seed",1L,"-s",offset,"-u",number,
            "-x",index,"-1",inputs[1L],"-2",inputs[2L])
  cmd <- paste(shQuote(file.path(bin,"bowtie2")),paste(shQuote(args),collapse=" "),"|",shQuote(decoder),"-")
  cat(cmd,"\n")
  stream <- pipe(paste("bash -o pipefail -c",shQuote(cmd)),open="rb")
  on.exit(close(stream))
  chunks <- list()
  repeat {
    block <- alignment_block(stream)
    if (nrow(block$reads)) chunks[[length(chunks)+1L]] <- adult_pairs(block$reads,chromosome,sizes)
    if (block$last) break
  }
  status <- close(stream)
  on.exit(NULL)
  if (length(status) && status!=0L) stop("Bowtie or decoder failed")
  sums <- colSums(do.call(rbind,lapply(chunks,"[[","totals")))
  stopifnot(sums[["all_pairs"]]==number)
  list(fragments=rbindlist(lapply(chunks,"[[","fragments")),totals=sums)
}
