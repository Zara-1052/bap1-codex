# 92_provenance/section_92p2b_marker_boundaries.R
# Can five H2A.Z counts alone identify an unrecorded Bap1 interval?
# Unit is one aligned read overlapping a half-open interval on chr14.
# Inputs are 03a gene coordinates and the five control BAMs in 92p2.
# Outputs in 92_provenance/tables/markers are local_alignments.tsv.gz,
# read_boundaries.tsv.gz and interval_counts.tsv. This is a diagnostic.
# Working directory is research/R
# Rscript 92_provenance/section_92p2b_marker_boundaries.R

source("92_provenance/region_markers.R")
source("shared/intervals.R")
suppressPackageStartupMessages(library(Rsamtools))
out <- "92_provenance/tables/markers"
index <- fread(file.path(out,"bam_files.tsv"))
libraries <- index[assay=="H2AZ" & genotype=="ctrl" & indexed==TRUE &
                   basename(dirname(path))=="H2AZ_ctrl_late_sorted"][order(replicate)]
genes <- fread("03_regions/tables/genes.tsv.gz")
bap1 <- genes[name=="Bap1"]
stopifnot(nrow(bap1)==1L, bap1$strand=="+", identical(libraries$replicate,1:5))
extension <- 2000L
minimum_quality <- 30L

# 1. The marker log labels one count gene_body_promoter_q30 without
# giving endpoints. Examine the annotated gene and up to two kilobases
# on each side. Other loci, split intervals and fragment counts are
# outside this check. Nothing here supplies a new genotype call.
span <- bap1[,.(chrom,start=start-extension,end=end+extension)]
print(span)
alignment_spans <- function(path,replicate) {
  request <- ScanBamParam(which=as_bed_ranges(span),
          what=c("pos","cigar","flag","mapq"))
  x <- scanBam(path,param=request)[[1]]
  width <- GenomicAlignments::cigarWidthAlongReferenceSpace(x$cigar)
  data.table(replicate,chrom=span$chrom,start=x$pos-1L,end=x$pos-1L+width,
      flag=x$flag,quality=x$mapq,proper=bitwAnd(x$flag,2L)!=0L)
}
reads <- rbindlist(Map(alignment_spans,libraries$path,libraries$replicate))
# Some unmapped mates carry their partner's coordinate and a missing
# CIGAR. They fail the quality limit, even before requiring proper pairs.
reads[,mapped:=bitwAnd(flag,4L)==0L]
reads[,high_quality:=!is.na(quality) & quality>=minimum_quality]
print(reads[, .N,by=.(mapped,high_quality)])
stopifnot(reads[high_quality==TRUE,all(mapped & start<end)])
print(reads[, .N,by=.(replicate,proper,high_quality)])
write_precise(reads,file.path(out,"local_alignments.tsv.gz"))

# 2. For [a,b), count records starting before b, then subtract those
# ending at or before a. This construction evaluates any pair of
# integer boundaries in the span without enumerating the reads again.
prefix <- function(data,policy) {
  usable <- data[high_quality==TRUE]
  if(policy=="proper") usable <- usable[proper==TRUE]
  edge <- seq.int(span$start,span$end)
  data.table(policy,edge,
      started=findInterval(edge,sort(usable$start),left.open=TRUE),
      ended=findInterval(edge,sort(usable$end)))
}
boundary <- rbindlist(lapply(c("all","proper"),function(policy)
  reads[,prefix(.SD,policy),by=replicate]))
print(boundary[edge==bap1$tss])
write_precise(boundary,file.path(out,"read_boundaries.tsv.gz"))

# 3. Keep both MAPQ-only and proper-pair counts. Repeat the three
# documented regions in 92p2 and two explicit annotation-based examples.
# These examples do not replace the unknown interval in the earlier log.
examples <- rbindlist(list(sites[chrom==bap1$chrom,.(region,chrom,start,end)],
   bap1[,.(region="gene",chrom,start,end)],
   bap1[,.(region="TSS plus or minus 1 kb",chrom,start=tss-1000L,end=tss+1000L)]))
count <- boundary[,.(region=examples$region,chrom=examples$chrom,
      start=examples$start,end=examples$end,
      records=started[match(examples$end,edge)]-ended[match(examples$start,edge)]),
      by=.(policy,replicate)]
print(dcast(count,policy+region~replicate,value.var="records"))
write_precise(count,file.path(out,"interval_counts.tsv"))
cat("Saved the local alignment intervals and count functions in",out,"\n")
