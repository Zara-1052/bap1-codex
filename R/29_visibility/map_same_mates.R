# 29_visibility/map_same_mates.R
# Each submitted spot yields one row, including discordant,
# singly mapped and unmapped pairs. Keep failed coordinates zero
# and preserve the outcome as an explicit field.
mask_states <- c("unmapped","single","discordant","proper")
mask_labels <- c("hard","full")
mask_hash <- function(path) digest::digest(path,file=TRUE,algo="sha256")
mask_contigs <- paste0("chr",c(1:19,"X","Y","M"))
mask_files <- function(work) file.path(work,"retained/polycomb/mask_pairs")

# Read SAM records as ordered adjacent mates. The smaller of
# the two alignment qualities determines eligibility. A CIGAR
# deletion adds to the interval width and an insertion does not.
spot_positions <- function(lines,contigs) {
  stopifnot(length(lines)%%2L==0L)
  nine <- sub("^((?:[^\\t]*\\t){8}[^\\t]*).*","\\1",lines,perl=TRUE)
  d <- fread(text=paste(nine,collapse="\n"),sep="\t",quote="",header=FALSE,
     col.names=c("spot","flag","chr","pos","mapq","cigar","other","mate","tlen"))
  n <- nrow(d)%/%2L
  odd <- 2L*seq_len(n)-1L
  read_one <- odd+as.integer(bitwAnd(d$flag[odd],128L)!=0L)
  read_two <- odd+1L-(read_one-odd)
  a <- d[read_one]
  b <- d[read_two]
  flag <- function(x,bit) bitwAnd(x$flag,bit)!=0L
  stopifnot(all(a$spot==b$spot),all(a$spot>0),all(flag(a,64L)&flag(b,128L)),
     !any(flag(a,2304L)|flag(b,2304L)),all(flag(a,2L)==flag(b,2L)))
  proper <- flag(a,2L)
  state <- as.integer(!flag(a,4L))+as.integer(!flag(b,4L))
  stopifnot(all(state[proper]==2L))
  state[proper] <- 3L
  z <- data.table(spot=a$spot,first=0L,second=0L,len1=0L,len2=0L,ch=0L,mapq=0L,
                  forward=0L,state,tlen_disagree=FALSE)
  a <- a[proper]
  b <- b[proper]
  stopifnot(all(a$chr==b$chr),all(a$other=="="|a$other==b$chr),all(b$other=="="|b$other==a$chr),
     all(a$pos==b$mate),all(b$pos==a$mate))
  chrom <- match(a$chr,mask_contigs,nomatch=23L)
  start1 <- a$pos-1L
  start2 <- b$pos-1L
  width1 <- GenomicAlignments::cigarWidthAlongReferenceSpace(a$cigar)
  width2 <- GenomicAlignments::cigarWidthAlongReferenceSpace(b$cigar)
  left <- pmin(start1,start2)
  right <- pmax(start1+width1,start2+width2)
  span <- right-left
  stopifnot(all(left>=0L & right<=contigs$length[match(a$chr,contigs$chrom)]),
            all(width1>0 & width2>0 & span<=65535L))
  z[which(proper),c("first","second","len1","len2","ch","mapq","forward","tlen_disagree"):=
      list(start1,start2,width1,width2,chrom,pmin(a$mapq,b$mapq),as.integer(!flag(a,16L)),
       chrom<=19L & (abs(a$tlen)!=span | abs(b$tlen)!=span))]
  z
}

# Keep the aligner and input order identical when changing the
# reference. Split runs use zero-based offsets in the filtered file.
align_spots <- function(mapper,mates,index,contigs,offset,n,threads=1L) {
  args <- c("-p",threads,"--dovetail","--phred33","--seed",1L,
            "-s",offset,"-u",n,"-x",index,"-1",mates[1],"-2",mates[2])
  command <- paste(shQuote(c(mapper,args)),collapse=" ")
  cat(command,"\n")
  stream <- pipe(command,"r")
  on.exit(close(stream))
  records <- list()
  targets <- character()
  repeat {
    block <- readLines(stream,n=50000L)
    if (!length(block)) break
    if (!length(records)) {
      targets <- sub("^@SQ\\tSN:([^\\t]+).*","\\1",grep("^@SQ",block,value=TRUE),perl=TRUE)
      stopifnot(length(targets)==66L,setequal(targets,contigs$chrom))
      block <- block[!startsWith(block,"@")]
      if (length(block)%%2L) block <- c(block,readLines(stream,n=1L))
    }
    records[[length(records)+1L]] <- spot_positions(block,contigs)
  }
  status <- close(stream)
  on.exit(NULL)
  if (length(status) && status!=0L) stop("Alignment failed on ",index)
  pairs <- rbindlist(records)
  stopifnot(nrow(pairs)==n,!anyDuplicated(pairs$spot))
  pairs
}

# The same trimmed spot must be present in both references even
# when neither mate aligned. Match numerical IDs after sorting
# because threads may emit different orders.
join_mappings <- function(hard,full,intervals) {
  x <- copy(hard)
  y <- copy(full)
  setorder(x,spot)
  setorder(y,spot)
  stopifnot(!anyDuplicated(x$spot),identical(x$spot,y$spot))
  span <- findInterval(x$spot,intervals$start)
  stopifnot(all(span>0L),all(x$spot<=intervals$end[span]))
  keys <- data.table(spot=x$spot,stratum=intervals$stratum[span])
  for (z in list(x,y)) z[,c("spot","tlen_disagree"):=NULL]
  setnames(x,paste0("hard_",names(x)))
  setnames(y,paste0("full_",names(y)))
  cbind(keys,x,y)
}

mapping_counts <- function(z) {
  auto <- z$ch %in% 1:19
  c(setNames(tabulate(z$state+1L,nbins=4L),mask_states),auto=sum(auto),high=sum(auto & z$mapq>=30L))
}
