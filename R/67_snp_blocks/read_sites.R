# 67_snp_blocks/read_sites.R
# Compile a generic BAM decoder in the R temporary directory.
# Positions and mate positions are zero-based. CIGAR operations and
# raw quality scores remain separate until R assigns a base to a site.
load_bam_decoder <- function() {
  env <- Sys.getenv("BAP1_MARINER","/data2/codex/work/environments/mariner_env")
  original <- Sys.getenv(c("PKG_CPPFLAGS","PKG_LIBS"),unset=NA_character_)
  on.exit({
    for (name in names(original)) {
      if (is.na(original[[name]])) Sys.unsetenv(name) else
        do.call(Sys.setenv,setNames(list(original[[name]]),name))
    }
  })
  Sys.setenv(PKG_CPPFLAGS=paste0("-I",env,"/include"),
             PKG_LIBS=paste0("-L",env,"/lib -Wl,-rpath,",env,"/lib -lhts"))
  Rcpp::sourceCpp("67_snp_blocks/bam_records.cpp",env=parent.frame(),cacheDir=tempdir())
}

# Each read moves along the genome for M, D, N, = and X, and along
# the query sequence for M, I, S, = and X. Return a row only for a
# reference-consuming match operation that overlaps an assayed base.
base_matches <- function(stream,record,rows,chrom_base,grid) {
  data <- record_bases(stream,rows)
  n <- length(rows)
  op <- data$op
  lengths <- data$length
  which_read <- rep(seq_len(n),data$per_read)
  aligned <- op %in% c(0L,7L,8L)
  query_length <- lengths*as.integer(aligned | op %in% c(1L,4L))
  ref_length <- lengths*as.integer(aligned | op %in% c(2L,3L))
  stopifnot(all(data$per_read>0L),sum(query_length)==length(data$sequence))
  # A cumulative sum over the concatenated reads gives raw query
  # offsets. To obtain a genomic offset, reset at every new read.
  query_offset <- cumsum(query_length)-query_length
  reference_offset <- cumsum(as.numeric(ref_length))-ref_length
  first_op <- cumsum(data$per_read)-data$per_read+1L
  start <- chrom_base+record$start[rows]-reference_offset[first_op]
  position <- start[which_read[aligned]]+reference_offset[aligned]
  # Only sites in [position, position + operation length) enter.
  left <- findInterval(position-1,grid)
  right <- findInterval(position+lengths[aligned]-1,grid)
  multiplicity <- right-left
  block <- rep(seq_along(left),multiplicity)
  site <- left[block]+sequence(multiplicity)
  offset <- grid[site]-position[block]
  query <- query_offset[aligned][block]+offset+1L
  read <- which_read[aligned][block]
  base <- as.integer(data$sequence[query])
  quality <- as.integer(data$quality[query])
  if (anyNA(base) || anyNA(quality)) stop("Unresolved query position")
  # Historical read-two exclusion approximates read one's reference
  # span by read TWO's query length. This is inexact for spliced reads.
  mate_begin <- chrom_base[read]+record$mate[rows[read]]
  second <- bitwAnd(record$flag[rows[read]],128L)>0L
  same <- record$mate_tid[rows[read]]==record$tid[rows[read]]
  overlap <- second & same & grid[site]>=mate_begin & grid[site]<mate_begin+record$width[rows[read]]
  list(site=site,base=base,quality=quality,overlap=overlap)
}

# Keep the first position-and-orientation key encountered, before
# evaluating base qualities. A coordinate-sorted stream carries its
# last start over the boundary. A subsample in original read order
# requires all preceding keys for that library.
unique_records <- function(record,rows,previous,sorted) {
  current <- data.table::data.table(chr=record$tid[rows],start=record$start[rows],
                                    mate=record$mate[rows],bits=bitwAnd(record$flag[rows],240L))
  if (!length(rows)) return(list(rows=rows,carry=previous))
  both <- data.table::rbindlist(list(previous,current))
  if (sorted) {
    # Match the original deduplication even if the same coordinate
    # occurs in two nonconsecutive runs in an otherwise sorted file.
    both$run <- data.table::rleid(both$chr,both$start)
    keep <- !duplicated(both,by=c("run","mate","bits"))
    carry <- both[which(keep & both$run==tail(both$run,1L)),1:4]
  } else {
    keep <- !duplicated(both)
    carry <- both[which(keep),]
  }
  list(rows=rows[tail(keep,length(rows))],carry=carry)
}

# Count an ordered CpG-independent SNP panel. A site is a (chromosome,
# zero-based position) pair. Numeric keys remain exact through chrX.
# Keep A, C, G, T and all other calls separate until ALT is available.
count_library_bases <- function(row,grid,chromosomes,batch_size=200000L) {
  stream <- open_alignment(row$bam)
  targets <- attr(stream,"reference")
  if (length(setdiff(chromosomes,targets))) stop("Incomplete chromosome set in ",row$lib)
  chrom_number <- match(targets,chromosomes)-1L
  bases <- matrix(0L,nrow=length(grid),ncol=5L,dimnames=list(NULL,c("A","C","G","T","other")))
  counts <- c(records=0,used=0,dup=0,lowmapq=0,flag=0,other_chrom=0,bases_tested=0,lowbq=0,mate_overlap=0)
  prior <- NULL
  repeat {
    d <- next_records(stream,batch_size)
    if (!length(d$flag)) break
    # Reject unmapped read or mate, secondary, QC fail, marked duplicate
    # and supplementary alignments. Then enforce proper-pair status, an
    # autosome or chrX and MAPQ 30, in the order used in the audit logs.
    flags <- bitwAnd(d$flag,3852L)==0L & bitwAnd(d$flag,2L)>0L
    chromosome <- chrom_number[ifelse(d$tid<0L,NA_integer_,d$tid+1L)]
    allowed <- !is.na(chromosome)
    low <- d$mapq<30L
    use <- which(flags & allowed & !low)
    counts["records"] <- counts["records"]+length(flags)
    counts["flag"] <- counts["flag"]+sum(!flags)
    counts["other_chrom"] <- counts["other_chrom"]+sum(flags & !allowed)
    counts["lowmapq"] <- counts["lowmapq"]+sum(flags & allowed & low)
    distinct <- unique_records(d,use,prior,row$sorted)
    prior <- distinct$carry
    counts["dup"] <- counts["dup"]+length(use)-length(distinct$rows)
    retained <- distinct$rows[d$width[distinct$rows]>0L]
    counts["used"] <- counts["used"]+length(retained)
    if (!length(retained)) next
    # Coordinate pruning is allowed only after duplicate assignment.
    # Spliced reads can span several sites without covering any base.
    base <- chromosome[retained]*2^28
    lo <- base+d$start[retained]-1
    hi <- base+d$end[retained]-1
    region <- findInterval(hi,grid)>findInterval(lo,grid)
    if (!any(region)) next
    matches <- base_matches(stream,d,retained[region],base[region],grid)
    good <- matches$quality>=20L
    keep <- good & !matches$overlap
    counts["lowbq"] <- counts["lowbq"]+sum(!good)
    counts["mate_overlap"] <- counts["mate_overlap"]+sum(good & matches$overlap)
    counts["bases_tested"] <- counts["bases_tested"]+sum(keep)
    if (!any(keep)) next
    column <- match(matches$base[keep],c(65L,67L,71L,84L),nomatch=5L)
    # The base matrix is column-major. Combine repeated observations
    # at the same site and base within the batch before incrementing.
    index <- matches$site[keep]+(column-1L)*nrow(bases)
    position <- unique(index)
    multiplicity <- tabulate(match(index,position),nbins=length(position))
    bases[position] <- bases[position]+multiplicity
  }
  active <- which(rowSums(bases)>0)
  stopifnot(sum(bases)==counts["bases_tested"])
  cat(row$lib,"used",counts["used"],"alignments at",length(active),"positions\n")
  list(stats=counts,index=active,bases=bases[active,,drop=FALSE])
}

