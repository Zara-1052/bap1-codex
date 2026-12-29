# 63_chromatin_identity/bap1_fragments.R
# The historical identity check uses a read-one midpoint inferred from
# absolute TLEN. On an even template this is the right central base.
# The two-mate boundary and left-central-base route in chapter 20 is distinct.

# Convert zero-based, half-open intervals to the one-based scanBam convention.
scan_interval <- function(path,chr,start,end,fields,tag=character()) {
  region <- GenomicRanges::GRanges(chr,IRanges::IRanges(start+1L,end))
  param <- Rsamtools::ScanBamParam(which=region,what=fields,tag=tag)
  Rsamtools::scanBam(path,param=param)[[1L]]
}
usable_read <- function(x) {
  # Reject unmapped, secondary, failed-QC, duplicate and supplementary records.
  bitwAnd(x$flag,3844L)==0L & x$mapq>=30L
}
count_templates <- function(path,region,paired=TRUE) {
  # Pull alignments outside the window when their fragment midpoint
  # could still enter it. Only the midpoint determines assignment.
  fields <- c("flag","pos","mpos","mapq","mrnm","isize")
  if (!paired) fields <- c(fields,"cigar")
  x <- scan_interval(path,region$chrom,max(0L,region$start-2000L),region$end+2000L,fields,"MQ")
  high <- usable_read(x)
  mq <- x$tag$MQ
  measured <- if (is.null(mq)) 0L else sum(!is.na(mq))
  if (paired) {
    first <- bitwAnd(x$flag,64L)!=0L
    proper <- bitwAnd(x$flag,2L)!=0L
    same <- x$mrnm==region$chrom
    width <- abs(x$isize)
    keep <- high & first & proper & same & width>=1L & width<=2000L
    # Some BAMs lack mate MAPQ. The original filter tested MQ only if present.
    if (!is.null(mq)) keep <- keep & (is.na(mq) | mq>=30L)
    start <- pmin(x$pos,x$mpos)-1L
    midpoint <- start+width%/%2L
    ids <- which(keep & midpoint>=region$start & midpoint<region$end)
    tags <- data.frame(start=start[ids],span=width[ids])
  } else {
    start <- x$pos-1L
    end <- start+GenomicAlignments::cigarWidthAlongReferenceSpace(x$cigar)
    midpoint <- (start+end)%/%2L
    ids <- which(high & midpoint>=region$start & midpoint<region$end)
    tags <- data.frame(start=start[ids],end=end[ids],reverse=bitwAnd(x$flag[ids],16L)>0L)
  }
  c(raw=length(ids),collapsed=nrow(unique(tags)),mq=measured)
}
count_reads <- function(path,region) {
  x <- scan_interval(path,region$chrom,region$start,region$end,c("flag","mapq"))
  sum(usable_read(x))
}
count_library_locus <- function(row) {
  first <- scan_interval(row$path,"chr14",31000000L,32000000L,c("qname","flag"))
  paired <- !length(first$flag) || bitwAnd(first$flag[1],1L)>0L
  lane <- if (length(first$qname)) strsplit(first$qname[1],":",fixed=TRUE)[[1]] else character()
  lane <- if (length(lane)>=5L) paste(lane[3:4],collapse=":") else NA_character_
  index <- Rsamtools::idxstatsBam(row$path)
  mapped <- sum(index$mapped)
  fraction <- function(chr) sum(index$mapped[index$seqnames==chr])/mapped
  counts <- data.frame(library=row$library,path=row$path,paired=paired,flowcell_lane_first=lane,
    idx_mapped=mapped,chrX_frac=fraction("chrX"),chrY_frac=fraction("chrY"))
  templates <- vapply(seq_len(nrow(locus_windows)),function(i)
    count_templates(row$path,locus_windows[i,],paired),numeric(3))
  fragments <- locus_sums(templates["raw",])
  collapsed <- locus_sums(templates["collapsed",])
  for (name in names(fragments)) {
    counts[[paste0("frag_",name)]] <- fragments[name]
    counts[[paste0("col_",name)]] <- collapsed[name]
  }
  for (i in 1:4) {
    counts[[paste0("read_",locus_windows$region[i])]] <- count_reads(row$path,locus_windows[i,])
  }
  cat(row$library,"core",counts$frag_core,"collapsed",counts$col_core,"mapped",mapped,"\n")
  list(count=counts,tags=data.frame(library=row$library,padded_regions_with_MQ=sum(templates["mq",]>0)))
}
