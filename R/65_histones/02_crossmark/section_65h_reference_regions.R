# 65_histones/02_crossmark/section_65h_reference_regions.R
# Are the other mark's control peaks, their flanks and distant chromatin
# plausible references for a change in adult H3K27 modification?
# Unit    One full mm10 BED interval, 15 kb genomic bin or 100 bp cell.
# Inputs  Two 2022 control BEDs, mm10 lengths, 65b5 GreyListChIP export.
# Outputs 65_histones/02_crossmark/tables/{regions,grid_15kb,territory}.tsv.gz
#         and midpoint_masks.rds, merged_controls.tsv.
# From research/R in mariner_env run
# Rscript 65_histones/02_crossmark/section_65h_reference_regions.R

source("shared/precision.R")
suppressPackageStartupMessages(library(GenomicRanges))
out <- "65_histones/02_crossmark/tables"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
folder <- "/data2/rs_256/workdir/DPA/consensus_peaksets"
bed_files <- c(inK27ac="220310index25H3K27acLatePeakRegions_subtracted.bed",
               inK27me3="220310index29H3K27me3LatePeakRegions_subtracted.bed")
sizes <- read.table("/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.chrom.sizes",
                    col.names=c("chrom","bp"))
autosomes <- paste0("chr",1:19)
sizes <- sizes[match(autosomes,sizes$chrom),]
stopifnot(!anyNA(sizes))
excluded <- read.delim("65_histones/01_runs/early_ub/direct/full/blacklist.tsv")
blacklist <- GRanges(excluded$seqnames,IRanges(excluded$start,excluded$end))

# 1. These are single control libraries. Keep non-autosomal rows to
# match the reports and check both interpretations of the left edge.
one_bed <- function(name) {
  b <- data.table::fread(file.path(folder,bed_files[name]),header=FALSE,
                          data.table=FALSE,select=1:3,col.names=c("chrom","start","end"))
  b$peak_id <- paste0(b$chrom,":",b$start,"-",b$end)
  bad <- duplicated(b$peak_id) | b$end<=b$start
  if (any(bad)) {print(head(b[bad,])); stop("Invalid BED rows in ",name)}
  b$set <- name
  b$index <- seq_len(nrow(b))
  b$autosomal <- b$chrom %in% autosomes
  b$canonical <- !grepl("_|chrM",b$chrom)
  b
}
peaks <- rbind(one_bed("inK27ac"),one_bed("inK27me3"))
# The lab copied the BED start unchanged to a one-based closed interval.
reported <- GRanges(peaks$chrom,IRanges(peaks$start,peaks$end))
as_bed <- GRanges(peaks$chrom,IRanges(peaks$start+1L,peaks$end))
chromosomes <- union(seqlevels(reported),seqlevels(blacklist))
seqlevels(blacklist) <- seqlevels(reported) <- seqlevels(as_bed) <- chromosomes
peaks$blacklisted <- countOverlaps(reported,blacklist)>0L
peaks$blacklisted_bed <- countOverlaps(as_bed,blacklist)>0L
print(with(peaks,table(set,autosomal,blacklisted)))
print(subset(peaks,blacklisted!=blacklisted_bed))
write_precise(peaks,file.path(out,"regions.tsv.gz"))

# Check whether merging touching BED intervals would change the rows.
collapse_control <- function(set,gap) {
  groups <- reduce(as_bed[peaks$set==set],min.gapwidth=gap+1L)
  data.frame(set,gap,n=length(groups),
             canonical=sum(!grepl("_|chrM",as.character(seqnames(groups)))))
}
merged <- do.call(rbind,lapply(names(bed_files),function(name)
  rbind(collapse_control(name,0L),collapse_control(name,1L))))
print(merged)
write_precise(merged,file.path(out,"merged_controls.tsv"))

# 2. Count midpoints genome wide. A quiet bin and its two immediate
# neighbours must be free of peaks. The historical test included the
# bin containing the BED end even when that end was a bin boundary.
# Keep the last partial bin. Test the alternative last occupied base.
grid <- function(chr) {
  n <- sizes$bp[match(chr,sizes$chrom)]
  start <- seq(0L,n-1L,by=15000L)
  b <- peaks[peaks$chrom==chr,]
  quiet <- function(last) {
    blocked <- IRanges(pmax(1L,b$start%/%15000L),pmin(length(start),last%/%15000L+2L))
    countOverlaps(IRanges(seq_along(start),width=1L),blocked)==0
  }
  data.frame(chrom=chr,start,end=pmin(n,start+15000L),
             quiet=quiet(b$end),quiet_bed=quiet(b$end-1L))
}
bins <- do.call(rbind,lapply(autosomes,grid))
print(with(bins,table(quiet,quiet_bed)))
write_precise(bins,file.path(out,"grid_15kb.tsv.gz"))

# 3. For the independent analysis each 100 bp cell belongs to a
# category if any base touches it. Return a logical mask for midpoint
# indexing. Outward rounding uses floor(start/100) to ceil(end/100)-1.
paint <- function(left,right,n) {
  first <- pmax(0L,pmin(n,floor(left/100)))
  after <- pmax(0L,pmin(n,ceiling(right/100)))
  cumsum(tabulate(first+1L,nbins=n)-tabulate(after+1L,nbins=n))>0L
}
classes <- function(chr) {
  n <- sizes$bp[match(chr,sizes$chrom)]%/%100L+1L
  b <- peaks[peaks$chrom==chr,]
  ac <- b[b$set=="inK27ac",]
  me3 <- b[b$set=="inK27me3",]
  mask <- excluded[excluded$seqnames==chr,]
  # The verifier used one-based blacklist starts in a zero-based
  # grid. Check every cell against the converted coordinates.
  black <- paint(mask$start,mask$end,n)
  converted <- paint(mask$start-1L,mask$end,n)
  if (any(black!=converted)) stop("Blacklist grid changes on ",chr," at ",which(black!=converted)[1])
  near <- paint(b$start-5000L,b$end+5000L,n)
  flank <- function(x) {
    left <- paint(x$start-20000L,x$start-5000L,n)
    right <- paint(x$end+5000L,x$end+20000L,n)
    (left | right) & !(near | black)
  }
  # Blacklist exclusion applies only to flank and remote references.
  list(ac_peak=paint(ac$start,ac$end,n),me3_peak=paint(me3$start,me3$end,n),
       flank_me3=flank(me3),flank_ac=flank(ac),
       remote=!(paint(b$start-50000L,b$end+50000L,n) | black))
}
masks <- setNames(lapply(autosomes,classes),autosomes)
territory <- do.call(rbind,lapply(autosomes,function(chr) {
  mask <- masks[[chr]]
  data.frame(chrom=chr,cls=names(mask),bp=100*vapply(mask,sum,numeric(1)))
}))
# Count the whole terminal cell in the denominator, as in the verifier.
print(aggregate(bp~cls,territory,sum))
write_precise(territory,file.path(out,"territory.tsv.gz"))
saveRDS(masks,file.path(out,"midpoint_masks.rds"))
cat("Saved control peaks, two reference grids and their territory in",out,"\n")
