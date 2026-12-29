# 64_atac/section_64e5_containment.R
# Which containment results change after clipping an invalid coordinate and merging both groups?
# Unit    One tested peak or summit window and one candidate definition of shared coverage.
# Inputs  64b original report coordinates, 64e3 complete and per-condition peak sets, mm10 sizes.
# Outputs 64_atac/consensus/{invalid_regions,containment_corrections}.tsv and complete_membership.tsv.gz.
# From research/R in mariner_env run   Rscript 64_atac/section_64e5_containment.R

source("shared/precision.R")
source("64_atac/peak_intervals.R")
out <- "64_atac/consensus"
x <- read.delim(file.path(out,"containment_rows.tsv.gz"))
sizes <- read.table(Sys.getenv("ATAC_SIZES","/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.chrom.sizes"),
                    col.names=c("chr","length"))
source <- readRDS(file.path(out,"trials.rds"))
extent <- read.delim(file.path(out,"extent.tsv.gz"))
data.table::setDTthreads(1L)

# 1. One reported summit interval starts before the first base of
# an unplaced contig. In the original pipeline bedtools stopped at
# that row. The downstream line counter still returned a partial
# number. Retain the original coordinates and calculate the valid
# intersection with mm10 before assigning anything.
x$length <- sizes$length[match(x$chr,sizes$chr)]
stopifnot(!anyNA(x$length))
x$outside <- x$start<0 | x$end>x$length
print(subset(x,outside))
write_precise(subset(x,outside),file.path(out,"invalid_regions.tsv"))
candidates <- list(extent=source$candidates$extent,any=extent,
  concatenated=rbind(source$by_condition$ctrl,source$by_condition$mut),
  shared=source$candidates$all_twelve,merged=source$candidates$by_group_six,eleven=source$candidates$eleven)

# 2. Isolate three choices. First, preserve the original numerical
# starts while clipping invalid ends. Second, drop the invalid region
# entirely. Third, convert one-based summit starts to BED. For the
# full peaks, the BED records in 64e2 establish the original start.
place <- function(target,rule) {
  if (rule=="omit") target <- subset(target,!outside)
  s <- target$start
  if (rule=="coordinates") s <- s-as.integer(target$type=="summit")
  target$bed_start <- pmax(0L,s)
  target$bed_end <- pmin(target$length,target$end)
  stopifnot(all(target$bed_start<target$bed_end))
  q <- GenomicRanges::GRanges(target$chr,IRanges::IRanges(target$bed_start+1L,target$bed_end))
  matched <- lapply(candidates,function(d) {
    subject <- bed_ranges(d)
    levels <- union(GenomeInfoDb::seqlevels(subject),GenomeInfoDb::seqlevels(q))
    GenomeInfoDb::seqlevels(subject) <- levels
    GenomeInfoDb::seqlevels(q) <- levels
    GenomicRanges::countOverlaps(q,subject,type="within",ignore.strand=TRUE)>0L
  })
  data.frame(policy=rule,target[c("type","chr","start","end","bed_start","bed_end","outside")],matched)
}

# 3. The original per-condition containment query tested whether
# either genotype alone covered the entire interval. Also report
# coverage by their merged union, which can span a change in genotype.
all <- do.call(rbind,lapply(c("clip","omit","coordinates"),function(r) place(x,r)))
total <- aggregate(all[names(candidates)],list(type=all$type,policy=all$policy),sum)
total$tested <- aggregate(extent~type+policy,all,length)$extent
total$merge_gain <- total$merged-total$concatenated
print(total)
write_precise(total,file.path(out,"containment_corrections.tsv"))
write_precise(all,file.path(out,"complete_membership.tsv.gz"))
cat("Saved assignments before and after the boundary decisions in",out,"\n")
