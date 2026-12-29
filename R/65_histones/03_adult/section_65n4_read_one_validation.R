# 65_histones/03_adult/section_65n4_read_one_validation.R
# Do height, area and edges agree for different RING1B and P12 libraries?
# Unit    One sampled region scored in three fragment classes from its sheet BAM.
# Inputs  Ring1B and P12 K119ub sheets, six indexed BAMs, 3- or 6-column peak files.
# Outputs 65_histones/03_adult/tables/{read_one_rows,boundary_rows,
#         read_one_summary,boundary_summary,tied_bases,tied_fragments}.tsv.
# From research/R in mariner_env run
# Rscript 65_histones/03_adult/section_65n4_read_one_validation.R

suppressPackageStartupMessages({library(Rsamtools);library(GenomicRanges)})
source("shared/precision.R")
source("shared/formats.R")
out <- "65_histones/03_adult/tables"
folder <- "/data2/rs_256/workdir/DPA/samplesheets"
sheets <- c("Ring1B_instance.csv","P12_K119ubsamples_instance.csv")
targets <- list(c("ctrl1","ctrl4","mut3"),c("ctrl3","mut2"))
python <- reticulate::import_builtins(convert=FALSE)
rng <- reticulate::import("random",convert=FALSE)
data.table::setDTthreads(1L)
variants <- c("all_dup","all_dedup","lt120_dup")
pad <- 1500L

# 1. The six-column test skipped a RING1B file containing coordinates
# only. Preserve its empty sample and then test its edges separately.
sheet_rows <- function(i) {
  d <- read.csv(file.path(folder,sheets[i]),fileEncoding="UTF-8-BOM")
  data.frame(sheet=sheets[i],sid=d$SampleID,bam=trimws(d$bamReads),peak=trimws(d$Peaks))
}
ring <- sheet_rows(1L)
p12 <- sheet_rows(2L)
height_files <- rbind(ring[ring$sid %in% targets[[1]],],p12[p12$sid %in% targets[[2]],])
edge_files <- ring[match(c("ctrl1","mut4","mut3"),ring$sid),]
print(edge_files[c("sid","bam")])
select_peaks <- function(job,stream,minimum) {
  d <- data.table::fread(job$peak,header=FALSE,sep="\t",data.table=FALSE)
  width <- ncol(d)
  if (width<minimum) return(NULL)
  index <- reticulate::py_to_r(stream$sample(python$range(nrow(d)),min(200L,nrow(d))))
  d <- d[index+1L,]
  x <- data.frame(sheet=job$sheet,sid=job$sid,library=sub("[.]bam$","",basename(job$bam)),
      columns=width,line=index,draw=seq_along(index)-1L,chrom=d$V1,start=d$V2,end=d$V3)
  if (minimum==6L) {
    x$auc <- d$V4
    x$mx <- d$V5
    x$rs <- as.integer(sub("-.*","",sub(".*:","",d$V6)))
    x$re <- as.integer(sub(".*-","",d$V6))
    stopifnot(!anyNA(x$rs),!anyNA(x$re))
  }
  x
}

# 2. Use the primary first mate of a proper pair. Either sign of
# TLEN is valid. The left edge is the earlier mate's alignment start.
read_pairs <- function(job,peaks) {
  lo <- pmax(0L,peaks$start-pad)
  hi <- peaks$end+pad
  query <- GRanges(peaks$chrom,IRanges(lo+1L,hi))
  fields <- c("flag","pos","mpos","isize")
  reads <- scanBam(job$bam,param=ScanBamParam(which=query,what=fields))
  # Rsamtools groups ranges by chromosome. Rejoin the returned
  # reads by their full one-based query key before scoring each draw.
  query_key <- paste0(peaks$chrom,":",lo+1L,"-",hi)
  stopifnot(!anyDuplicated(query_key),!anyDuplicated(names(reads)),setequal(query_key,names(reads)))
  reads <- reads[match(query_key,names(reads))]
  stopifnot(identical(names(reads),query_key))
  lapply(reads,function(x) {
    bit <- function(mask) bitwAnd(x$flag,mask)!=0L
    keep <- bit(64L) & bit(2L) & !bit(4L) & !bit(8L) & !bit(256L) & !bit(2048L) &
            !is.na(x$isize) & x$isize!=0L
    d <- data.frame(left=pmin(x$pos[keep],x$mpos[keep])-1L,span=abs(x$isize[keep]))
    list(all_dup=d,all_dedup=unique(d),lt120_dup=d[d$span<120L,])
  })
}

# 3. Clip fragment events to the peak. A one-base shift of a BED
# endpoint changes which bases are summed. Use [start,end) throughout.
measure <- function(d,peak) {
  start <- peak$start
  end <- peak$end
  width <- end-start
  a <- pmax(start,d$left)
  b <- pmin(end,d$left+d$span)
  ok <- a<b
  starts <- tabulate(a[ok]-start+1L,nbins=width)
  ends <- tabulate(b[ok]-start+1L,nbins=width)
  cov <- cumsum(starts-ends)
  max_height <- max(cov)
  where <- which(cov==max_height)
  first <- start+min(where)-1L
  last <- start+max(where)
  inside <- seq_along(cov)+start-1L>=peak$rs & seq_along(cov)+start-1L<peak$re
  # The original verifier required the entire span to be maximal.
  # SEACR column 6 gives the outermost maximal bases, including gaps
  # between ties. Test that documented endpoint criterion separately.
  data.frame(pairs=nrow(d),height=max_height,area=sum(cov),
       complete=any(inside) && all(cov[inside]==max_height),
       endpoints=first==peak$rs && last==peak$re,
       any_max=any(cov[inside]==max_height),first,last)
}

# The two coordinate-only files have no recorded height. Test the
# four adjacent bases. Duplicate removal alone preserves support.
boundaries <- function(d,peak) {
  positions <- c(peak$start-1L,peak$start,peak$end-1L,peak$end)
  counts <- vapply(positions,function(x) sum(d$left<=x & d$left+d$span>x),integer(1))
  data.frame(pairs=nrow(d),left_out=counts[1],left_in=counts[2],right_in=counts[3],
             right_out=counts[4],boundary=all((counts>0)==c(FALSE,TRUE,TRUE,FALSE)))
}

# 4. Keep each continuous sample stream in sheet order. One RING1B
# control contributes zero rows to the height comparison.
survey <- function(job,stream,minimum,method) {
  d <- select_peaks(job,stream,minimum)
  if (is.null(d)) return(NULL)
  d <- d[d$chrom %in% names(scanBamHeader(job$bam)[[1]]$targets),]
  pairs <- read_pairs(job,d)
  do.call(rbind,lapply(variants,function(v) {
    x <- do.call(rbind,lapply(seq_len(nrow(d)),function(i) method(pairs[[i]][[v]],d[i,])))
    data.frame(d,variant=v,x)
  }))
}
first_stream <- rng$Random(2027L)
heights <- do.call(rbind,lapply(seq_len(nrow(height_files)),function(i)
    survey(height_files[i,],first_stream,6L,measure)))
second_stream <- rng$Random(31L)
edges <- do.call(rbind,lapply(seq_len(nrow(edge_files)),function(i)
    survey(edge_files[i,],second_stream,3L,boundaries)))
write_precise(heights,file.path(out,"read_one_rows.tsv"))
write_precise(edges,file.path(out,"boundary_rows.tsv"))

# 5. Compare complete, endpoint and any-overlap tests in the same
# 200 peaks per file. Endpoint discrepancies remain visible even for
# files with exact heights.
describe <- function(job) {
  d <- heights[heights$sheet==job$sheet & heights$sid==job$sid,]
  do.call(rbind,lapply(variants,function(v) {
    x <- d[d$variant==v,]
    data.frame(sheet=job$sheet,sid=job$sid,variant=v,n=nrow(x),
      max=sum(x$height==x$mx),auc=sum(x$area==x$auc),maxregion=sum(x$complete),
      endpoints=sum(x$endpoints),any_max=sum(x$any_max),
      recovered=sum(!x$complete & x$endpoints),lost=sum(x$complete & !x$endpoints))
  }))
}
summary <- do.call(rbind,lapply(seq_len(nrow(height_files)),function(i) describe(height_files[i,])))
edge_summary <- aggregate(cbind(n=rep(1L,nrow(edges)),hits=as.integer(boundary))~
                          sid+library+columns+variant,edges,sum)
print(summary)
print(edge_summary[c("sid","columns","variant","n","hits")])
write_precise(summary,file.path(out,"read_one_summary.tsv"))
write_precise(edge_summary,file.path(out,"boundary_summary.tsv"))
# 6. Inspect the first RING1B mutant example where only the ends
# match the definition. Reopen that BAM window, save the fragments
# and count directly at every base, including the intervening dips.
example <- head(subset(heights,sheet=="Ring1B_instance.csv" & sid=="mut3" &
                            variant=="all_dup" & !complete & endpoints),1)
job <- subset(height_files,sheet==example$sheet & sid==example$sid)
fragments <- read_pairs(job,example)[[1]]$all_dup
position <- seq.int(example$start,example$end-1L)
depth <- vapply(position,function(x) sum(fragments$left<=x & fragments$left+fragments$span>x),integer(1))
profile <- data.frame(line=example$line,draw=example$draw,chrom=example$chrom,
             position,depth,relative=position-example$start,reported=position>=example$rs & position<example$re,
             maximum=depth==max(depth))
print(example)
stopifnot(max(depth)==example$mx,sum(depth)==example$auc,any(profile$reported & !profile$maximum))
write_precise(profile,file.path(out,"tied_bases.tsv"))
write_precise(fragments,file.path(out,"tied_fragments.tsv"))
cat("Saved two read-one comparisons and one tied maximum in",out,"\n")
