# 67_snp_blocks/section_67k4_candidate_sites.R
# Can any allele at each base of chr8:44–69 Mb pass the DNA screen before imposing the strain panel?
# Unit    One possible non-reference allele with at least 10 pooled A+R DNA reads.
# Inputs  67b sorted BAMs, nine carrier DNA libraries, full mm10 sequence.
# Outputs 67_snp_blocks/tables/{ase_possible_sites,ase_screen_depth}.tsv.
# From research/R in mariner_env run   Rscript 67_snp_blocks/section_67k4_candidate_sites.R

source("shared/precision.R")
source("67_snp_blocks/read_sites.R")
out <- "67_snp_blocks/tables"
libraries <- read.delim(file.path(out,"libraries.tsv"))
dna_ids <- c(paste0("ATACmut",2:6),paste0("Ring1Bmut",1:4))
dna <- libraries[match(dna_ids,libraries$lib),]
stopifnot(identical(dna_ids,dna$lib),all(dna$sorted))
full <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10_full/mm10.fa")
chr <- "chr8"
chromosomes <- paste0("chr",c(1:19,"X"))
alphabet <- c("A","C","G","T")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
data.table::setDTthreads(1L)
load_bam_decoder()

# 1. A site must have at least 25% ALT among REF and ALT in the
# pooled DNA. Excluding ATACmut1 follows the original mixture concern.
# In the absence of the strain VCFs consider *every* possible allele.
# This bounds support in the surviving reads. It cannot establish which
# sites were in the panel or which had the two B6 substrain flags.
#
# The same read-start / mate-start duplicate decision as 67e must be
# made even for reads spanning an Mb boundary. Start the second query
# at the earliest overlapping alignment's start, to include all other
# records with that key, even if their CIGAR does not cover this Mb.
dna_counts <- function(library,lo,hi,grid) {
  interval <- GenomicRanges::GRanges(chr,IRanges::IRanges(lo+1L,hi))
  what <- Rsamtools::ScanBamParam(what="pos",which=interval)
  # Unmapped mates can be sorted at the mapped mate's start. Their
  # R position is missing and they will fail the primary flag test.
  starts <- Rsamtools::scanBam(library$bam,param=what)[[1]]$pos
  first <- min(lo+1L,starts,na.rm=TRUE)
  stopifnot(is.finite(first),first>=1L,first<=lo+1L)
  local <- file.path(tempdir(),paste0("dna_",Sys.getpid(),".bam"))
  query <- sprintf("%s:%d-%d",chr,first,hi)
  stopifnot(system2("samtools",c("view","-b","-o",local,library$bam,query))==0L)
  library$bam <- local
  count_library_bases(library,grid,chromosomes,batch_size=12000L)
}

# 2. Count A, C, G and T at every base. Depth is specific to a choice
# of ALT. A third base adds neither a REF nor an ALT observation.
screen_mb <- function(mb) {
  lo <- as.integer(mb*1e6)
  hi <- lo+1000000L
  pos0 <- lo:(hi-1L)
  grid <- 7*2^28+pos0
  counts <- matrix(0L,length(grid),4L,dimnames=list(NULL,alphabet))
  for (i in seq_len(nrow(dna))) {
    reads <- dna_counts(dna[i,],lo,hi,grid)
    j <- reads$index
    counts[j,] <- counts[j,,drop=FALSE]+reads$bases[,alphabet,drop=FALSE]
  }
  region <- GenomicRanges::GRanges(chr,IRanges::IRanges(lo+1L,hi))
  bases <- as.character(Rsamtools::scanFa(full,region))
  reference <- strsplit(bases,"",fixed=TRUE)[[1]]
  j <- match(reference,alphabet)
  R <- counts[cbind(seq_along(pos0),j)]
  candidates <- lapply(alphabet,function(alt) {
    A <- counts[,alt]
    keep <- which(reference!=alt & R+A>=10L & 4*A>=R+A)
    data.frame(pos0=pos0[keep],ref=reference[keep],alt=rep(alt,length(keep)),
               dna_ref=R[keep],dna_alt=A[keep])
  })
  possible <- do.call(rbind,candidates)
  depths <- rowSums(counts)
  detail <- data.frame(mb,positions=length(grid),acgt=sum(!is.na(j)),
             bases=sum(depths),covered=sum(depths>0),depth10=sum(depths>=10L),
             candidates=nrow(possible),positions_with_candidate=length(unique(possible$pos0)))
  print(detail)
  list(depth=detail,sites=possible)
}

# 3. Split by disjoint target intervals. A read can cross an interval
# boundary, but a position can appear in only one result.
mb <- 44:68
results <- parallel::mclapply(mb,screen_mb,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop("Failed window ",mb[bad[1]]," ",results[[bad[1]]])
summary <- do.call(rbind,lapply(results,"[[","depth"))
possible <- do.call(rbind,lapply(results,"[[","sites"))
possible <- possible[order(possible$pos0,possible$alt),]
possible$dna_alt_frac <- with(possible,dna_alt/(dna_ref+dna_alt))
print(summary)
print(head(possible))
stopifnot(sum(summary$positions)==25000000L,!anyDuplicated(possible[c("pos0","alt")]))
write_precise(possible,file.path(out,"ase_possible_sites.tsv"))
write_precise(summary,file.path(out,"ase_screen_depth.tsv"))
cat(nrow(possible),"possible allele choices before strain-panel filters saved to",out,"\n")
