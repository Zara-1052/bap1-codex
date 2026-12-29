# 68_nanopore/bed_counts.R
# One row per cytosine strand is represented twice in bedMethyl.
# Validate the h and m records separately, then keep their shared counts.
source("68_nanopore/nano_inputs.R")
bed_fields <- c("chrom","start","end","modification","score","strand","thick_start","thick_end",
               "colour","valid","percentage","modified","canonical","other","del","fail","diff","nocall")
decode_pairs <- function(lines,offset=0) {
  if (length(lines)%%2L) stop("Unpaired line at ",offset+length(lines))
  a <- data.table::fread(text=lines,header=FALSE,sep="\t",quote="",col.names=bed_fields,
                         data.table=FALSE,showProgress=FALSE,nThread=1L)
  stopifnot(nrow(a)==length(lines),ncol(a)==18L)
  ok <- with(a,end==start+1L & thick_start==start & thick_end==end & colour=="255,0,0" &
          modification %in% c("h","m") & strand %in% c("+","-") & valid>0 & valid==score &
          valid==modified+canonical+other & is.finite(percentage) &
          abs(percentage-100*modified/valid)<.0051)
  if (!all(ok)) {i <- which(!ok | is.na(ok))[1]; print(a[i, ]);stop("Invalid BED row ",offset+i)}
  h <- a$modification=="h"
  first <- seq(1,nrow(a),2L)
  second <- first+1L
  hm <- cbind(H=ifelse(h,a$modified,a$other),M=ifelse(h,a$other,a$modified),C=a$canonical,
              del=a$del,fail=a$fail,diff=a$diff,nocall=a$nocall)
  stopifnot(min(hm)>=0,all(hm==as.integer(hm)),all(a$start>=0))
  equal <- a$chrom[first]==a$chrom[second] & a$start[first]==a$start[second] &
           a$strand[first]==a$strand[second] & h[first]!=h[second] &
           rowSums(hm[first, ,drop=FALSE]!=hm[second, ,drop=FALSE])==0L
  if (!all(equal)) {i <- first[which(!equal)[1]];print(a[i+0:1, ]);stop("Unpaired record at ",offset+i)}
  data.frame(chrom=a$chrom[first],pos=a$start[first],reverse=as.integer(a$strand[first]=="-"),
             hm[first, ,drop=FALSE],row.names=NULL)
}
# All rows, including nonautosomal contigs, must resolve to a CpG.
# A minus-strand cytosine is at the reference G beside the forward C.
summarize_bed <- function(a,chr) {
  ref <- read_mm39(chr)
  stopifnot(all(diff(a$pos)>0),all(a$reverse %in% 0:1))
  pos <- a$pos-a$reverse
  index <- match(pos,ref$cg)
  if (anyNA(index)) {print(a[which(is.na(index))[1], ]); stop("Missing reference CG on ",chr)}
  mask <- tabulate(ref$bits[index]+1L,nbins=4)
  both <- sum(duplicated(pos))
  depth <- a$H+a$M+a$C
  stopifnot(min(depth)>0L,max(depth)<65536L)
  report <- data.frame(chrom=chr,autosome=chr %in% autosomes,n_strands=nrow(a),pairs=both,
       plus_only=sum(a$reverse==0)-both,minus_only=sum(a$reverse==1)-both,
       visible=mask[1],mask_C=mask[2],mask_G=mask[3],mask_both=mask[4],max_depth=max(depth))
  for (minimum in c(1L,5L)) {
    use <- depth>=minimum
    totals <- c(strands=sum(use),valid=sum(depth[use]),colSums(a[use,nano_fields,drop=FALSE]))
    suffix <- if (minimum==1L) "" else "_d5"
    report[paste0(names(totals),suffix)] <- as.list(totals)
  }
  list(rows=report,histogram=tabulate(depth,nbins=65535L))
}
# Orient the count array to mm10. A reverse chain exchanges the two
# target bases. Zero-filled absence is tracked by valid depth, so it
# never becomes a measured zero fraction.
assign_counts <- function(a,chr,sample,folder) {
  map <- read_nano_map(chr)
  raw <- as.matrix(a[nano_fields])
  stopifnot(max(raw)<=65535)
  n <- length(map$pos10)
  counts <- array(0L,c(n,2,7),dimnames=list(NULL,c("plus","minus"),nano_fields))
  for (strand in 0:1) {
    reverse <- as.integer(xor(strand==1L,map$strand<0L))
    requested <- map$pos39+reverse
    idx <- match(requested,a$pos)
    keep <- which(map$strand!=0L & !is.na(idx))
    stopifnot(all(a$reverse[idx[keep]]==reverse[keep]))
    counts[keep,strand+1L, ] <- raw[idx[keep], ,drop=FALSE]
  }
  depth <- counts[, ,1]+counts[, ,2]+counts[, ,3]
  plus <- depth[,1]>0
  minus <- depth[,2]>0
  path <- file.path(folder,paste0(chr,".rds"))
  saveRDS(list(counts=counts,fields=nano_fields,sample=sample),path)
  data.frame(chrom=chr,lab_dyads=n,exact=sum(map$strand!=0),visible=sum(map$visible),
     masked_observed=sum(!map$visible & (plus | minus)),plus=sum(plus),minus=sum(minus),
     any_strand=sum(plus | minus),both=sum(plus & minus),both5=sum(pmin(depth[,1],depth[,2])>=5L),
     calls=sum(depth),sha256=digest::digest(file=path,algo="sha256"),bytes=file.size(path))
}
