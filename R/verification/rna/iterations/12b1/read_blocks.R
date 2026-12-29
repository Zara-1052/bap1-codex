# 12_splicing/read_blocks.R
# CIGAR and splice measurements from one indexed BAM region.
# Used by 12b-d. Run the Bap1 example with Rscript 12_splicing/section_12b_bap1.R

# Coordinates on entry are zero-based half-open. Output blocks use IRanges
# (1-based inclusive). Keeping each read's query name allows fragment counting.
unique_primary_reads <- function(bam, chrom, start, end) {
  region <- GenomicRanges::GRanges(chrom, IRanges::IRanges(start + 1L, end))
  flags <- Rsamtools::scanBamFlag(isUnmappedQuery = FALSE, isSecondaryAlignment = FALSE,
    isSupplementaryAlignment = FALSE, isNotPassingQualityControls = FALSE)
  params <- Rsamtools::ScanBamParam(which = region, flag = flags, tag = "NH",
                                    what = c("qname","pos","flag","cigar"))
  raw <- Rsamtools::scanBam(bam, param = params)[[1]]
  if (!length(raw$qname)) return(data.frame(qname = character(), pos = integer(),
                                            flag = integer(), cigar = character()))
  if (is.null(raw$tag$NH)) stop("No NH tag in ",bam," at ",chrom," ",start)
  selected <- which(raw$tag$NH == 1L)
  # Retain duplicate-marked fragments. High expression can produce multiple
  # independent fragments at the same location.
  data.frame(qname = raw$qname[selected], pos = raw$pos[selected],
             flag = raw$flag[selected], cigar = raw$cigar[selected])
}

# A block aligned to a reference base uses M, = or X. An intron uses N.
# Both consuming and skipped operations advance the reference coordinate.
# The read_index vector identifies each block's parent alignment.
cigar_blocks <- function(reads, operations = c("M","=","X")) {
  segments <- GenomicAlignments::cigarRangesAlongReferenceSpace(
    reads$cigar, pos = reads$pos, ops = operations, drop.empty.ranges = TRUE)
  index <- rep(seq_len(nrow(reads)), S4Vectors::elementNROWS(segments))
  list(read_index = index, ranges = unlist(segments, use.names = FALSE))
}
splice_events <- function(reads) {
  skipped <- cigar_blocks(reads, "N")
  data.frame(intron_start = IRanges::start(skipped$ranges) - 1L,
             intron_end = IRanges::end(skipped$ranges), qname = reads$qname[skipped$read_index])
}

# Sum matched reference bases, counting both alignments of paired reads
# where they overlap. Each input interval receives its own numerator.
aligned_bases <- function(intervals, blocks) {
  sites <- IRanges::IRanges(intervals$start + 1L, intervals$end)
  hits <- IRanges::findOverlaps(sites, blocks$ranges)
  i <- S4Vectors::queryHits(hits)
  j <- S4Vectors::subjectHits(hits)
  bases <- numeric(length(sites))
  if (length(i)) {
    parts <- IRanges::pintersect(sites[i], blocks$ranges[j])
    totals <- rowsum(IRanges::width(parts), i)
    bases[as.integer(rownames(totals))] <- totals[,1]
  }
  bases
}

# STAR SJ.out.tab reports 1-based inclusive introns. Restrict to the desired
# chromosome(s) before comparing half-open intervals with BAM N operations.
star_junctions <- function(path, chromosomes) {
  table <- data.table::fread(path, header = FALSE, sep = "\t", nThread = 1, data.table = FALSE,
      col.names = c("chrom","intron_start","intron_end","strand","motif","annotated",
                    "unique_reads","multimapping_reads","overhang"))
  table <- table[table$chrom %in% chromosomes, ]
  table$intron_start <- table$intron_start - 1L
  table
}
