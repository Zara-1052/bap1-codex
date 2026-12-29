# 17_introns/paired_alignments.R
# Biological fragment rules shared by chapters 17 and 18.
# Worked example and output tables   Rscript 17_introns/section_17b_aligned_pairs.R

# Read one chromosome. STAR NH counts alternative hits. Retain unique,
# primary, non-QC-failed reads whose mate is mapped to the same chromosome.
# Keep both mates even when their aligned blocks overlap. The local window
# and intronic comparisons treat their quality thresholds differently.
read_chromosome <- function(bam, chr, size) {
  query <- GRanges(chr, IRanges(1L,size))
  flags <- scanBamFlag(isUnmappedQuery = FALSE,hasUnmappedMate = FALSE,
                       isSecondaryAlignment = FALSE,isSupplementaryAlignment = FALSE,
                       isNotPassingQualityControls = FALSE)
  fields <- c("qname","pos","flag","cigar","mapq","mpos","mrnm")
  params <- ScanBamParam(which = query,flag = flags,what = fields,tag = "NH")
  raw <- scanBam(bam,param = params)[[1]]
  same_chrom <- raw$mrnm == chr
  if (anyNA(raw$tag$NH[same_chrom])) stop("Missing NH tag in ",bam," ",chr)
  keep <- which(same_chrom & raw$tag$NH == 1L)
  records <- data.frame(qname = raw$qname[keep],pos = raw$pos[keep],mpos = raw$mpos[keep],
                        flag = raw$flag[keep],mapq = raw$mapq[keep],cigar = raw$cigar[keep])
  records$first <- bitwAnd(records$flag,64L) != 0L
  second <- bitwAnd(records$flag,128L) != 0L
  if (any(records$first == second)) stop("Invalid mate flag ",records$qname[which(records$first == second)[1]])
  stopifnot(!is.unsorted(records$pos))
  # ISR libraries. Reverse R1 or forward R2 corresponds to plus-strand RNA.
  records$plus <- records$first == (bitwAnd(records$flag,16L) != 0L)
  records
}

# Match query names and require reciprocal starts. The first member of each
# pair here is whichever alignment appeared earlier in coordinate order.
pair_indices <- function(reads) {
  seen <- duplicated(reads$qname)
  left <- which(!seen)
  right <- which(seen)
  if (anyDuplicated(reads$qname[right])) stop("More than two primary mate records")
  mate <- right[match(reads$qname[left],reads$qname[right])]
  paired <- !is.na(mate)
  a <- left[paired]
  b <- mate[paired]
  wrong <- reads$first[a] == reads$first[b] | reads$pos[a] != reads$mpos[b] |
           reads$mpos[a] != reads$pos[b] | reads$plus[a] != reads$plus[b]
  if (any(wrong)) {
    k <- which(wrong)[1]
    print(reads[c(a[k],b[k]), ])
    stop("Inconsistent mate information")
  }
  # Assign the first-seen integer to both records without sorting query names.
  fragment <- integer(nrow(reads))
  fragment[left] <- seq_along(left)
  fragment[b] <- fragment[a]
  list(a = a, b = b, single = left[!paired], fragment = fragment,
       max_pending = max(cumsum(ifelse(seen,-1L,1L)),0L))
}

# Use zero-based half-open reference coordinates for every aligned block.
# An insertion does not consume reference bases. D and N advance position
# but contribute no coverage. Retain individual blocks for containment tests.
aligned_blocks <- function(reads) {
  runs <- cigarillo::cigars_as_ranges_along_ref(reads$cigar,lmmpos = reads$pos,
              ops = c("M","=","X"),drop.empty.ranges = TRUE)
  index <- rep(seq_len(nrow(reads)), S4Vectors::elementNROWS(runs))
  positions <- unlist(runs,use.names = FALSE)
  list(read = index, start = start(positions)-1L, end = end(positions))
}

# At least eight consecutive aligned bases are required immediately beside
# both splice boundaries. Inspect all CIGAR operations, including clips,
# before testing neighbors. Return one record per qualifying N operation.
supported_splices <- function(reads) {
  index <- which(grepl("N", reads$cigar, fixed = TRUE))
  if (!length(index)) return(data.frame(read = integer(),left = integer(),right = integer()))
  ranges <- cigarillo::cigars_as_ranges_along_ref(reads$cigar[index],lmmpos = reads$pos[index],
                                                  with.ops = TRUE,with.oplens = TRUE)
  owner <- rep(index,S4Vectors::elementNROWS(ranges))
  ops <- unlist(ranges)
  aligned <- names(ops) %in% c("M","=","X") & mcols(ops)$oplen >= 8L
  j <- which(names(ops) == "N")
  j <- j[j > 1L & j < length(ops)]
  j <- j[owner[j-1L] == owner[j] & owner[j+1L] == owner[j] & aligned[j-1L] & aligned[j+1L]]
  data.frame(read = owner[j], left = start(ops)[j]-1L, right = end(ops)[j])
}

# Within one chromosome the intronic pieces are sorted and disjoint. Every
# aligned block of a qualifying read must be contained in one such piece.
# If multiple pieces are visited they must share a gene AND tenth.
intron_assignment <- function(reads, blocks, pieces) {
  index <- findInterval(blocks$start, pieces$Start - 1L)
  contained <- index > 0L & blocks$end <= pieces$End[pmax(1L,index)]
  code <- ifelse(contained,pieces$code[pmax(1L,index)],NA_integer_)
  first <- !duplicated(blocks$read)
  assigned <- rep(NA_integer_,nrow(reads))
  assigned[blocks$read[first]] <- code[first]
  invalid <- !contained | (!is.na(assigned[blocks$read]) & code != assigned[blocks$read])
  assigned[blocks$read[which(invalid)]] <- NA_integer_
  assigned[grepl("N", reads$cigar, fixed = TRUE)] <- NA_integer_
  assigned
}

# Count the two orientations separately. A pair can be both clipped and
# overlapping. Categories after "opposite" are sensitivities on sense pairs.
count_intronic_pairs <- function(reads, pairs, assignment, plus_gene) {
  a <- pairs$a
  b <- pairs$b
  accept <- which(!is.na(assignment[a]) & assignment[a] == assignment[b] &
                  pmax(reads$mapq[a],reads$mapq[b]) >= 30L)
  a <- a[accept]
  b <- b[accept]
  code <- assignment[a]
  sense <- reads$plus[a] == plus_gene[code]
  soft <- grepl("S",reads$cigar[a],fixed = TRUE) | grepl("S",reads$cigar[b],fixed = TRUE)
  insertion <- grepl("I",reads$cigar[a],fixed = TRUE) | grepl("I",reads$cigar[b],fixed = TRUE)
  ref <- cigarillo::cigars_as_ranges_along_ref(reads$cigar[a],lmmpos = reads$pos[a],
                                               ops = c("M","=","X","D"),drop.empty.ranges = TRUE)
  ref_end <- end(unlist(ref,use.names = FALSE))[cumsum(S4Vectors::elementNROWS(ref))]
  overlap <- reads$pos[b] <= ref_end
  tally <- function(mask) tabulate(code[mask],nbins = length(plus_gene))
  cbind(sense = tally(sense),opposite = tally(!sense),soft_clipped = tally(sense & soft),
        insertion = tally(sense & insertion),overlap = tally(sense & overlap),
        no_clip_or_insertion = tally(sense & !soft & !insertion))
}
