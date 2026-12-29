# 56_direction/methylkit_slots.R
# Decode and pack adjacent F/R entries. There are two little-endian
# unsigned integers per slot. Zero depth is reserved for a missing row.
source("56_direction/em_targets.R")
library_files <- function(folder,labels) {
  paths <- list.files(folder,pattern="_CpG[.]methylKit([.]gz)?$",full.names=TRUE,ignore.case=TRUE)
  files <- vapply(labels$prefix,function(prefix) {
    hit <- paths[startsWith(basename(paths),paste0(prefix,"_"))]
    if (length(hit)!=1L) stop("Expected one input for ",prefix,", found ",length(hit))
    hit
  },"")
  stopifnot(length(files)==8L,!anyDuplicated(files))
  unname(files)
}
slot_bytes <- function(depth,hundredths) {
  stopifnot(all(depth>=0 & depth<=4294967295),all(hundredths>=0 & hundredths<=10000),
            length(depth)==length(hundredths),all(depth==floor(depth)),all(hundredths==round(hundredths)))
  low_bytes <- function(value,k) as.raw((value %/% (256^k))%%256)
  as.vector(rbind(low_bytes(depth,0),low_bytes(depth,1),low_bytes(depth,2),low_bytes(depth,3),
                  low_bytes(hundredths,0),low_bytes(hundredths,1)))
}
unpack_slots <- function(bytes) {
  stopifnot(length(bytes)%%12L==0L)
  x <- matrix(as.integer(bytes),nrow=6L)
  n <- x[1, ]+256*x[2, ]+65536*x[3, ]+16777216*x[4, ]
  p <- x[5, ]+256*x[6, ]
  stopifnot(all(p<=10000),all(p[n==0]==0))
  reshape <- function(v) matrix(v,ncol=2L,byrow=TRUE,dimnames=list(NULL,c("plus","minus")))
  list(n=reshape(n),hundredths=reshape(p))
}
# A target identifier includes the strand base, not the dyad base.
# Accept chromosome names with or without chr. Duplicate target rows
# are errors even when the two reported percentages agree.
slot_keys <- function(target) {
  first <- target$base
  stopifnot(all(target$chrom %in% paste0("chr",1:19)),all(first>0))
  keys <- as.vector(rbind(paste(target$chrom,first,sep="."),paste(target$chrom,first+1L,sep=".")))
  stopifnot(!anyDuplicated(keys))
  keys
}
methylkit_slots <- function(path,keys,expected,block=200000L) {
  con <- if (endsWith(tolower(path),".gz")) gzfile(path,"rt") else file(path,"rt")
  on.exit(close(con))
  header <- c("chrBase","chr","base","strand","coverage","freqC","freqT")
  stopifnot(identical(scan(con,what="",nlines=1,quiet=TRUE),header))
  before <- file.info(path)[c("size","mtime")]
  depth <- percentage <- numeric(length(keys))
  plasmid <- list()
  n <- 0L
  repeat {
    lines <- readLines(con,n=block,warn=FALSE)
    if (!length(lines)) break
    index <- n+seq_along(lines)
    n <- n+length(lines)
    key <- sub("\\t.*$","",lines)
    key <- sub("^([0-9]+[.])","chr\\1",key)
    slot <- match(key,keys)
    control <- startsWith(key,"plasmid_puc19c.")
    audit <- index<=1000 | index%%1e6==0
    relevant <- which(control | !is.na(slot) | audit)
    if (!length(relevant)) next
    parts <- strsplit(lines[relevant],"\t",fixed=TRUE)
    if (any(lengths(parts)!=7L)) stop("Invalid row ",index[relevant[which(lengths(parts)!=7L)[1]]])
    z <- as.data.frame(do.call(rbind,parts))
    names(z) <- header
    malformed <- z$chrBase!=paste(z$chr,z$base,sep=".") | !z$strand %in% c("F","R")
    if (any(malformed)) stop("Malformed methylKit row ",index[relevant[which(malformed)[1]]])
    retain <- control[relevant] | !is.na(slot[relevant])
    z <- z[retain, ]
    index <- relevant[retain]
    if (!nrow(z)) next
    target <- slot[index]
    b <- as.numeric(z$coverage)
    c <- as.numeric(z$freqC)
    t <- as.numeric(z$freqT)
    valid <- is.finite(b+c+t) & b==floor(b) & b>0 & b<=4294967295 & c>=0 & c<=100 &
              t>=0 & t<=100 & abs(c+t-100)<.011 & abs(100*c-round(100*c))<1e-6
    if (!all(valid)) {print(z[which(!valid)[1], ]); stop("Invalid rate or depth")}
    hit <- !is.na(target)
    j <- target[hit]
    if (any((j%%2L==0L)!=(z$strand[hit]=="R"))) stop("Wrong target strand in ",path)
    if (anyDuplicated(j) || any(depth[j]>0)) stop("Duplicate target in ",path)
    depth[j] <- b[hit]
    percentage[j] <- round(100*c[hit])
    if (any(!hit)) plasmid[[length(plasmid)+1L]] <- data.frame(base=as.integer(z$base[!hit]),
                   strand=z$strand[!hit],coverage=b[!hit],freqC=c[!hit])
  }
  stopifnot(identical(before,file.info(path)[c("size","mtime")]))
  seen <- matrix(depth>0,ncol=2L,byrow=TRUE)
  paired <- sum(seen[,1] & seen[,2])
  if (!paired) stop("No paired calls in ",path)
  controls <- dplyr::bind_rows(plasmid)
  status <- control_fingerprint(controls)
  raw <- slot_bytes(depth,percentage)
  meta <- data.frame(sample=expected$sample,file=basename(path),source_bytes=before$size,rows=n,
          panel_forward=sum(seen[,1]),panel_reverse=sum(seen[,2]),panel_paired=paired,
          control_rows=nrow(controls),control_hash=status,control_matches=status==expected$plasmid,
          records_sha256=digest::digest(raw,algo="sha256",serialize=FALSE))
  list(bytes=raw,meta=meta)
}
