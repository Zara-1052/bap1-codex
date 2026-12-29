# 64_atac/read_assignment.R
# The full consensus is disjoint. Sorted endpoints therefore index
# exactly the same peak IDs as sorted starts. Add an exact chromosome
# offset to prevent a position on one contig matching another.
index_full_peaks <- function(saf) {
  chr <- paste0("chr",c(1:19,"X","Y"))
  bases <- match(saf$Chr,chr)*2^28
  ordered <- order(bases+saf$Start)
  left <- (bases+saf$Start-1L)[ordered]
  right <- (bases+saf$End)[ordered]
  stopifnot(!anyNA(left),all(right>left+1L),all(head(right,-1L)<=tail(left,-1L)))
  list(left=left,right=right,row=ordered,chrom=chr)
}

# Expand any interval with at least one reference base in common.
# For a read [s,e), peak ends must exceed s and peak starts precede e.
# Preserve a read that hits several non-overlapping regions.
read_hits <- function(x,which,offset,index) {
  left <- offset+x[which,"pos"]
  right <- offset+x[which,"end"]
  first <- findInterval(left,index$right)
  final <- findInterval(right,index$left,left.open=TRUE)
  n <- final-first
  if (any(n<0L)) stop("Nonpositive alignment span at record ",which[which(n<0)[1]])
  selected <- rep(seq_along(n),n)
  peak <- first[selected]+sequence(n)
  # A one-base shift of the SAF start removes an overlap only when
  # the read ends exactly at the new zero-based beginning of the peak.
  inside <- right[selected]>index$left[peak]+1
  list(read=which[selected],peak=index$row[peak],corrected=inside)
}

# Use name-adjacent mates from the same 251126 run as the sorted BAM.
# This permits a direct count of both-end contributions without a
# chromosome-wide hash of read names. mate_table.R decodes raw fields.
assign_atac <- function(row,sites,decoder,samtools,batch=150000L) {
  stream <- read_alignments(row$paired_bam,"unsorted",samtools,decoder)
  on.exit(close(stream))
  contigs <- names(Rsamtools::scanBamHeader(row$paired_bam)[[1L]]$targets)
  code <- match(contigs,sites$chrom)*2^28
  n <- length(sites$row)
  columns <- c("reads","frags","proper_reads","proper_frags","bed_reads","bed_frags")
  result <- matrix(0L,n,length(columns),dimnames=list(NULL,columns))
  stats <- c(mapped=0,chrM_mapped=0,reads_q15_all=0,reads_q15_chrM=0,reads_q15_chrX=0,
             reads_q15_chrY=0,reads_q15_proper_all=0,proper_read1_all=0,proper_read1_q15=0)
  qc <- c(input_pairs=0,unmapped=0,unmapped_pairs=0,low_mq=0,low_mq_pairs=0,
          assigned_records=0,assigned_pairs=0)
  repeat {
    block <- alignment_block(stream,batch)
    x <- block$reads
    if (!nrow(x)) break
    odd <- seq.int(1L,nrow(x),2L)
    even <- odd+1L
    flag <- x[,"flag"]
    primary <- bitwAnd(flag,2304L)==0L
    read1 <- bitwAnd(flag,64L)>0L
    bad <- !primary[odd] | !primary[even] | x[even,"same_name"]!=1L |
      read1[odd]==read1[even] | bitwAnd(flag[odd],1L)==0L | bitwAnd(flag[even],1L)==0L
    if (any(bad)) {
      i <- odd[which(bad)[1]]
      print(x[i:(i+1L),])
      stop("Input lacks a consecutive primary mate in ",row$library)
    }
    mapped <- bitwAnd(flag,4L)==0L
    proper <- bitwAnd(flag,2L)>0L
    q15 <- x[,"q"]>=15L
    tid <- x[,"tid"]+1L
    proper_first <- proper & read1 & bitwAnd(flag,256L)==0L
    chrM <- tid==match("chrM",contigs)
    chrX <- tid==match("chrX",contigs)
    chrY <- tid==match("chrY",contigs)
    stats <- stats+c(sum(mapped),sum(mapped & chrM),sum(q15),sum(q15 & chrM),
      sum(q15 & chrX),sum(q15 & chrY),sum(q15 & proper),sum(proper_first),sum(proper_first & q15))

    # A single-end record must pass its own quality threshold.
    # For a fragment at least one mate must pass. Either mapped
    # mate can then contribute, once per peak. Keep unflagged copies.
    mapped_pair <- mapped[odd] | mapped[even]
    pass_pair <- q15[odd] | q15[even]
    qc[1:5] <- qc[1:5]+c(length(odd),sum(!mapped),sum(!mapped_pair),
      sum(mapped & !q15),sum(mapped_pair & !pass_pair))
    use <- which(mapped & rep(pass_pair,each=2L))
    offset <- code[tid[use]]
    use_chr <- !is.na(offset)
    hits <- read_hits(x,use[use_chr],offset[use_chr],sites)
    r <- hits$read
    peak <- hits$peak
    keep <- q15[r]
    same <- proper[r] & keep
    molecule <- (r+1L)%/%2L
    record <- molecule*(n+1.0)+peak
    qc["assigned_records"] <- qc["assigned_records"]+length(unique(r[keep]))
    qc["assigned_pairs"] <- qc["assigned_pairs"]+length(unique(molecule))
    # The width-stratified study required a proper pair and a mate
    # with its own Q15 overlap. Keep that counter apart from -p.
    pair_counts <- function(mask) {
      rows <- which(mask)
      tabulate(peak[rows[!duplicated(record[rows])]],nbins=n)
    }
    result <- result+cbind(
      reads=tabulate(peak[keep],nbins=n),
      frags=tabulate(peak[!duplicated(record)],nbins=n),
      proper_reads=tabulate(peak[same],nbins=n),
      proper_frags=pair_counts(same),
      bed_reads=tabulate(peak[keep & hits$corrected],nbins=n),
      bed_frags=pair_counts(hits$corrected))
    if (block$last) break
  }
  cat(row$library,qc["input_pairs"],"primary pairs,",sum(result[,"frags"]),"pair-peak assignments\n")
  list(counts=result,depth=stats,qc=qc)
}
