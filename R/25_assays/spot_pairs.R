# 25_assays/spot_pairs.R
# Keep the first N submitter spots without relying on the BAM's genomic
# order. The label SRRnnn.i identifies a spot, shared by both mates.
# Return the selected primary pairs, one table of positions for the
# identity test, and the counts from the 20b mate checks.
read_spots <- function(path,srr,n,mm10) {
  file <- Rsamtools::BamFile(path,yieldSize=250000L)
  open(file)
  on.exit(close(file))
  fields <- c("qname","flag","mapq","pos","mpos","cigar","isize","rname","mrnm")
  args <- Rsamtools::ScanBamParam(what=fields,flag=Rsamtools::scanBamFlag(
            isSecondaryAlignment=FALSE,isSupplementaryAlignment=FALSE))
  pieces <- list()
  genome <- paste0("chr",c(1:19,"X","Y"))
  alignment_names <- names(Rsamtools::scanBamHeader(path)[[1L]]$targets)
  chromosome <- match(alignment_names,genome)
  repeat {
    d <- Rsamtools::scanBam(file,param=args)[[1L]]
    if (!length(d$flag)) break
    stopifnot(all(startsWith(d$qname,paste0(srr,"."))))
    index <- as.integer(substring(d$qname,nchar(srr)+2L))
    stopifnot(!anyNA(index),min(index)>0L)
    keep <- index<=n
    if (!any(keep)) next
    b <- data.table(index=index[keep],flag=d$flag[keep],q=d$mapq[keep],pos=d$pos[keep]-1L,
                    mpos=d$mpos[keep]-1L,tlen=d$isize[keep],cigar=d$cigar[keep],
                    tid=match(as.character(d$rname[keep]),alignment_names)-1L,
                    mtid=match(as.character(d$mrnm[keep]),alignment_names)-1L)
    b[,end:=pos+GenomicAlignments::cigarWidthAlongReferenceSpace(cigar)]
    b[,cigar:=NULL]
    pieces[[length(pieces)+1L]] <- b
  }
  all <- rbindlist(pieces)
  setorder(all,index,flag)
  stopifnot(nrow(all)==2L*uniqueN(all$index))
  all[,same_name:=as.integer(index==shift(index,fill=0L))]
  pos <- all[bitwAnd(flag,66L)==66L & bitwAnd(flag,2308L)==0L & q>=30L & chromosome[tid+1L] %in% 1:19,
             .(index,chrom=alignment_names[tid+1L],pos)]
  stopifnot(!anyDuplicated(pos$index))
  observations <- pair_mates(as.matrix(all),chromosome,mm10$V2[match(genome,mm10$V1)])
  list(fragments=observations$fragments,positions=pos,counts=observations$counts)
}

# Compute a share on the complete 25a class map, using the unsnapped
# Hox interval and restricting the overlay numerator to readable bins.
spot_shares <- function(fragments,regions,masks) {
  d <- unique(fragments[mapq>=30L],by=c("ch","left","span"))
  d[,midpoint:=left+span%/%2L]
  code <- d[,.(index=.I,cell=as.integer(masks[[ch[1L]]][midpoint%/%50L+1L])%%32L),by=ch]
  d[,cell:=code$cell[match(seq_len(.N),code$index)]]
  eligible <- d[cell<28L]
  n <- nrow(eligible)
  class <- tabulate(eligible$cell%/%4L+1L,7L)/n
  names(class) <- class_names[1:7]
  overlay <- tabulate(eligible$cell%%4L+1L,4L)/n
  hox <- 0
  for (j in seq_len(nrow(regions))) {
    chr <- as.integer(sub("chr","",regions$chrom[j]))
    hox <- hox+eligible[ch==chr & midpoint>=regions$start10[j] & midpoint<regions$end10[j],.N]
  }
  as.data.table(c(as.list(class),list(quiet=sum(class[1:2]),ov_up=overlay[2],ov_down=overlay[3],
                                      hox=hox/n,n_unique=nrow(d),readable=n)))
}
