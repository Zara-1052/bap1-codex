# 28_spike/alignment_scores.R
# Decode BAM fields without prefiltering. Keep query names so a rejected
# candidate or one vector hit can be inspected in both alignments.
read_spike_alignments <- function(path) {
  fields <- c("qname","flag","rname","pos","mapq","cigar","isize","seq","mpos")
  param <- Rsamtools::ScanBamParam(what=fields,tag="AS")
  x <- Rsamtools::scanBam(path,param=param)[[1L]]
  score <- x$tag[["AS"]]
  if (is.null(score)) score <- rep(NA_integer_,length(x$flag))
  z <- data.table(name=x$qname,flag=x$flag,contig=as.character(x$rname),
        start=x$pos-1L,mate_start=x$mpos-1L,mapq=x$mapq,cigar=x$cigar,
        tlen=x$isize,query_length=Biostrings::width(x$seq),score=score)
  z[,primary:=bitwAnd(flag,0x900L)==0L]
  z[,aligned:=bitwAnd(flag,4L)==0L]
  z[,proper:=bitwAnd(flag,2L)>0L]
  z[,read1:=bitwAnd(flag,64L)>0L]
  z[,read2:=bitwAnd(flag,128L)>0L]
  z[aligned==TRUE,end:=start+GenomicAlignments::cigarWidthAlongReferenceSpace(cigar)]
  if (any(z$aligned & is.na(z$score))) stop("Missing score at a mapped alignment in ",path)
  z
}

# Alignments in the two BAMs need not arrive in the same order.
# Demand exactly one primary read 1 and read 2 per included query.
primary_mates <- function(z) {
  a <- z[read1 & !read2]
  b <- z[read2 & !read1]
  missing <- a[!b,on="name"]
  extra <- b[!a,on="name"]
  if(nrow(missing) || nrow(extra) || nrow(z)!=nrow(a)+nrow(b) ||
     anyDuplicated(a$name) || anyDuplicated(b$name)) {
    print(head(rbind(missing,extra)))
    print(head(z[duplicated(z,by=c("name","read1"))]))
    stop("Primary mate names do not agree")
  }
  b <- b[match(a$name,name)]
  stopifnot(identical(a$name,b$name))
  list(first=a,second=b)
}

# The original non-mouse candidate set comprised concordant pairs.
# The physical fragment spans both reference alignments. Keep the
# read-1-only TLEN convention for the separate sharing diagnostic.
nonmouse_pairs <- function(records) {
  pair <- primary_mates(records[primary & aligned])
  a <- pair$first
  b <- pair$second
  valid <- a$contig==b$contig & a$proper & b$proper
  if (!all(valid)) {
    print(a[which(!valid)[1L]])
    stop("Candidate is not a concordant pair")
  }
  data.table(name=a$name,contig=a$contig,start=pmin(a$start,b$start),end=pmax(a$end,b$end),
       mapq=pmin(a$mapq,b$mapq),as_nonmouse=a$score+b$score,read1_start=a$start,
       read1_mapq=a$mapq,read1_width=abs(a$tlen),read1_left=pmin(a$start,a$mate_start))
}

# Bowtie2's end-to-end score floor is -0.6 - 0.6 times the query length.
# The historical comparison put an unaligned mate one below its floor.
# This is the chosen scoring rule and does not round the bound to integer.
mouse_scores <- function(records) {
  mapped <- records[primary==TRUE]
  mapped[,assigned:=as.numeric(score)]
  mapped[aligned==FALSE,assigned:=(-.6-.6*query_length)-1]
  pair <- primary_mates(mapped)
  a <- pair$first
  b <- pair$second
  data.table(name=a$name,as_mouse=a$assigned+b$assigned,
      mouse_mates_aligned=as.integer(a$aligned)+as.integer(b$aligned),
      mouse_proper=a$proper | b$proper,score_1=a$assigned,score_2=b$assigned,
      length_1=a$query_length,length_2=b$query_length)
}
species_group <- function(name) fcase(startsWith(name,"yeast_"),"yeast",
           startsWith(name,"fly_"),"fly",name=="ecoli_MG1655","ecoli",default=name)

# A fragment is masked if any base of its half-open interval overlaps
# one excluded base. Convert to closed intervals just for findOverlaps.
masked_fragments <- function(pairs,mask) {
  result <- rep(FALSE,nrow(pairs))
  ecoli <- which(pairs$contig=="ecoli_MG1655")
  region <- IRanges::IRanges(pairs$start[ecoli]+1L,pairs$end[ecoli])
  bed <- IRanges::IRanges(mask$start+1L,mask$end)
  hits <- IRanges::findOverlaps(region,bed)
  result[ecoli[S4Vectors::queryHits(hits)]] <- TRUE
  result
}

# Overlay the vector junctions using reference endpoints and end clips.
# Mates are counted separately, including both reads of a named pair
# if they have independent hits in this single-end pass.
vector_sites <- function(records) {
  z <- records[primary & aligned]
  z[,aligned_bases:=GenomicAlignments::cigarWidthAlongQuerySpace(cigar,after.soft.clipping=TRUE)]
  z[,c("left_clip","right_clip"):=list(0L,0L)]
  z[grepl("^[0-9]+S",cigar),left_clip:=as.integer(sub("^([0-9]+)S.*","\\1",cigar))]
  z[grepl("[0-9]+S$",cigar),right_clip:=as.integer(sub("^.*[A-Z=]([0-9]+)S$","\\1",cigar))]
  z[,left_237_clip10:=contig=="pUC19" & start==237L & left_clip>=10L]
  z[,right_309_clip10:=contig=="pUC19" & end==309L & right_clip>=10L]
  z[,overlap_237_309:=contig=="pUC19" & start<309L & end>237L]
  z
}
