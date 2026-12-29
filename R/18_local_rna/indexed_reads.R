# 18_local_rna/indexed_reads.R
# Indexed stranded measurements used by 18d, 18g and the candidate follow-up.
# From research/R run   Rscript 18_local_rna/section_18d_summit_reads.R
# Requires Rsamtools and the CIGAR functions in 17_introns/paired_alignments.R.

# Fetch a separate half-open interval for each center. An alignment can
# overlap two selected centers. Retain both copies, labeled by site index.
fetch_local <- function(bam, sites, upstream = 5000L, downstream = 5000L) {
  targets <- GRanges(sites$chrom,IRanges(sites$center - upstream + 1L,sites$center + downstream))
  fields <- c("qname","pos","flag","cigar","mapq","mpos","mrnm","qwidth")
  reads <- scanBam(bam, param = ScanBamParam(which = targets,what = fields,tag = "NH"))
  stopifnot(length(reads) == nrow(sites))
  # scanBam groups targets by chromosome. Randomly sampled windows may
  # revisit a chromosome. Restore each query's original position by its
  # full interval, allowing a repeated identical interval on two strands.
  requested <- as.character(targets)
  if (!identical(names(reads),requested)) {
    index <- match(requested,names(reads))
    if (anyNA(index)) stop("Missing BAM interval ",requested[which(is.na(index))[1]])
    reads <- reads[index]
  }
  stopifnot(identical(names(reads),requested))
  counts <- vapply(reads,function(z) length(z$pos),integer(1))
  flatten <- function(field) unlist(lapply(reads,"[[",field),use.names = FALSE)
  d <- data.frame(site = rep.int(seq_len(nrow(sites)),counts),qname = flatten("qname"),
                  pos = flatten("pos"),flag = flatten("flag"),cigar = flatten("cigar"),
                  mapq = flatten("mapq"),mpos = flatten("mpos"),qwidth = flatten("qwidth"))
  # NH is absent in some unmapped records. They cannot pass the filter.
  d$NH <- unlist(lapply(reads,function(z) if (is.null(z$tag$NH)) rep(NA_integer_,length(z$pos)) else z$tag$NH))
  d$mate_chrom <- unlist(lapply(reads,function(z) as.character(z$mrnm)))
  d
}

# ISR pairs. First mate antisense, second mate sense. Use each read's MAPQ.
# Flags exclude unmapped, mate unmapped, secondary, QC fail and supplementary.
eligible_local <- function(raw,sites) {
  f <- raw$flag
  raw$first <- bitwAnd(f,64L) != 0L
  second <- bitwAnd(f,128L) != 0L
  use <- bitwAnd(f,4L+8L+256L+512L+2048L) == 0 & bitwAnd(f,1L) != 0 &
    raw$first != second & raw$mate_chrom == sites$chrom[raw$site] & raw$NH == 1L & raw$mapq >= 30L
  reads <- raw[which(use), ]
  reads$plus <- reads$first == (bitwAnd(reads$flag,16L) != 0L)
  # Order the coordinates by mate number to collapse coincident fragment starts.
  reads$r1 <- ifelse(reads$first,reads$pos,reads$mpos) - 1L
  reads$r2 <- ifelse(reads$first,reads$mpos,reads$pos) - 1L
  reads
}

rna_intervals <- data.frame(name = c("core","core2kb","left","right","left_flank","right_flank","left_far","right_far"),
                            start = c(-500,-1000,-500,0,-2000,500,-5000,2000),
                            end = c(500,1000,0,500,-500,2000,-2000,5000))
profile_bins <- cbind(start = seq.int(-5000L,4750L,250L),end = seq.int(-4750L,5000L,250L))

# Use one chromosome at a time. Distinguish the same query name at different
# sites, then unite overlapping aligned blocks from both mates before summing.
summit_reads <- function(bam,sites,chrom_length,sample) {
  raw <- fetch_local(bam,sites)
  reads <- eligible_local(raw,sites)
  reads$qname <- paste(reads$site,reads$qname,sep = "/")
  pairs <- pair_indices(reads)
  blocks <- aligned_blocks(reads)
  union <- union_blocks(blocks,pairs$fragment,reads$plus,chrom_length)
  first <- !duplicated(pairs$fragment)
  fragments <- reads[first,c("site","plus","r1","r2")]
  position <- paste(fragments$r1,fragments$r2,sep = "/")
  site <- fragments$site[union$id]
  center <- sites$center[site]
  left <- pmax(-5000,union$start-center)
  right <- pmin(5000,union$end-center)
  ok <- right > left
  counts <- data.frame(site_id = sites$site_id,sample)
  base <- array(0L,c(nrow(sites),2,40))
  for (s in 1:2) {
    strand <- c("plus","minus")[s]
    use <- ok & union$plus == (s == 1L)
    for (i in seq_len(nrow(rna_intervals))) {
      hits <- use & left < rna_intervals$end[i] & right > rna_intervals$start[i]
      id <- unique(union$id[hits])
      selected <- fragments$site[id]
      distinct <- !duplicated(paste(selected,position[id],sep = "/"))
      name <- paste(strand,rna_intervals$name[i],sep = "_")
      counts[[name]] <- tabulate(selected,nrow(sites))
      counts[[paste0(name,"_distinct")]] <- tabulate(selected[distinct],nrow(sites))
    }

    # Split blocks crossing a 250 bp edge and sum their exact intersections.
    i <- which(use)
    if (length(i)) {
      start_bin <- floor((left[i]+5000)/250)
      end_bin <- floor((right[i]-1+5000)/250)
      n <- as.integer(end_bin-start_bin+1)
      row <- rep(i,n)
      bin <- rep(start_bin,n) + sequence(n)
      bp <- pmin(right[row],profile_bins[bin,2]) - pmax(left[row],profile_bins[bin,1])
      key <- site[row] + (bin - 1) * nrow(sites)
      bp_sum <- rowsum(bp,key,reorder = FALSE)
      strand_bp <- matrix(0L,nrow(sites),40L)
      strand_bp[as.integer(rownames(bp_sum))] <- as.integer(bp_sum)
      base[,s, ] <- strand_bp
    }
  }

  # A junction near either boundary is local even if a long skip spans
  # the summit. Retain the precise strand and both interbase positions.
  splice <- supported_splices(reads)
  splice$id <- pairs$fragment[splice$read]
  splice$site <- reads$site[splice$read]
  splice$center <- sites$center[splice$site]
  splice$strand <- ifelse(reads$plus[splice$read],"+","-")
  near <- pmin(abs(splice$left-splice$center),abs(splice$right-splice$center)) <= 5000
  one <- splice[near & !duplicated(splice[c("id","left","right")]), ]
  one$position <- position[one$id]
  junctions <- one %>%
    group_by(site,strand,left,right,center) %>%
    summarise(fragments = n(),distinct = n_distinct(position),.groups = "drop") %>%
    transmute(site_id = sites$site_id[site],sample = .env$sample,chrom = sites$chrom[site],
              strand,left,right,fragments,distinct,center)
  qc <- data.frame(fetched = nrow(raw),eligible = nrow(reads),
                   flagged_dup = sum(bitwAnd(reads$flag,1024L) != 0L),inconsistent_mates = 0L,
                   fragments_with_local_aligned_bases = length(unique(union$id[ok])))
  list(counts = counts,b = base,junctions = junctions,qc = qc)
}
