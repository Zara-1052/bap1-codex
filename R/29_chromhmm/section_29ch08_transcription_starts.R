# 29_chromhmm/section_29ch08_transcription_starts.R
# How much of the bivalent state falls near a gene promoter?
# Unit    one gene, transcript, state segment or occupied bin across autosomes and X
# Inputs  GENCODE vM25 GTF, 29ch01 intervals and 29ch07 bins
# Outputs all promoter positions, gene-window assignments, neighborhood and spacing summaries
# From research/R in mariner_env run
# Rscript 29_chromhmm/section_29ch08_transcription_starts.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_chromhmm/tables"
source("shared/intervals.R")
source("29_chromhmm/covered_bins.R")
gtf <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz")
sizes <- fread(file.path(out,"chromosomes.tsv"))
chromosomes <- sizes$chrom
segments <- fread(file.path(out,"state_segments.tsv.gz"))[main==TRUE]
states <- readRDS(file.path(out,"state_bins.rds"))
dest <- file.path(out,"promoters")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)

# 29ch08.1  Read gene and transcript starts with the same annotation ----
# The minus-strand transcription start is the last base of the
# genomic interval. GTF endpoints are one-based and inclusive.
read_starts <- function(path) {
  handle <- gzfile(path,"rt")
  on.exit(close(handle))
  groups <- list()
  repeat {
    text <- readLines(handle,n=50000L)
    if (!length(text)) break
    selected <- text[grepl("^[^#\\t]+\\t[^\\t]+\\t(gene|transcript)\\t",text,perl=TRUE)]
    if (!length(selected)) next
    rows <- fread(text=selected,sep="\t",quote="",header=FALSE,select=c(1,3,4,5,7,9),
                  col.names=c("chrom","feature","start1","end1","strand","attributes"))
    groups[[length(groups)+1L]] <- rows[chrom %in% chromosomes]
  }
  annotation <- rbindlist(groups)
  annotation[,position:=fifelse(strand=="+",start1-1L,end1-1L)]
  extract <- function(field) {
    pattern <- paste0('.*?\\b',field,' "([^"]+)".*')
    value <- sub(pattern,"\\1",annotation$attributes,perl=TRUE)
    value[value==annotation$attributes] <- NA_character_
    value
  }
  annotation[,gene_id:=extract("gene_id")]
  annotation[,transcript_id:=extract("transcript_id")]
  annotation[,gene_type:=extract("gene_type")]
  annotation[,attributes:=NULL]
  stopifnot(!anyNA(annotation$gene_type),!anyNA(annotation$gene_id))
  annotation
}
starts <- read_starts(gtf)
genes <- starts[feature=="gene"]
coding <- genes[gene_type=="protein_coding"]
print(starts[,.(records=.N,unique_sites=uniqueN(.SD,by=c("chrom","position"))),by=.(feature,protein_coding=gene_type=="protein_coding")])
print(head(genes[strand=="-"]))
write_precise(starts,file.path(dest,"gene_and_transcript_starts.tsv.gz"))

# 29ch08.2  Allow 1,000 bases on either side of the starting base ----
# A gene may share a start with another gene. Count each physical
# position once in the coverage numerator while preserving every
# gene for the gene count. A state segment can touch several starts.
tables <- assignments <- list()
segment_bounds <- bin_bounds(segments,sizes)
for (name in c("protein_coding","all_genes")) {
  group <- if (name=="protein_coding") coding else genes
  win <- group[,.(chrom,start=pmax(0L,position-1000L),end=position+1001L)]
  nearby <- covered_bins(bin_bounds(win,sizes))
  hit <- hit_count(segment_bounds,nearby)
  direct <- GenomicRanges::countOverlaps(as_bed_ranges(segments),as_bed_ranges(win))
  stopifnot(all((direct>0L)==(hit>0L)))
  assignment <- segments[,.(id,state,row,chrom,start,end)]
  assignment[,c("bins","nearby","gene_records"):=list((end-start)%/%200L,hit,direct)]
  assignments[[name]] <- assignment
  tables[[name]] <- assignment[,.(n_tss=nrow(group),share_state_bins_within_1kb=sum(nearby)/sum(bins),
             segments=.N,segments_within_1kb=sum(nearby>0L),share_segments_within_1kb=mean(nearby>0L)),by=state]
  tables[[name]][,genome_share_within_1kb:=length(nearby)/sum(sizes$bins)]
  tables[[name]][,fold:=share_state_bins_within_1kb/genome_share_within_1kb]
}
promoters <- rbindlist(tables,idcol="tss_set")
print(promoters)
write_precise(promoters,file.path(dest,"tss_location.tsv"))
write_precise(rbindlist(assignments,idcol="tss_set"),file.path(dest,"tss_assignments.tsv.gz"))

# 29ch08.3  Can neighboring heatmap windows be treated independently? ----
# Sort within each chromosome. Two ±5 kb windows remain in the
# same merged domain when their centers are exactly 10 kb apart.
spaced <- segments[order(state,chrom,mid)]
spaced[,c("previous","next_gap"):=list(mid-shift(mid),shift(mid,type="lead")-mid),by=.(state,chrom)]
spaced[,nearest:=pmin(previous,next_gap,na.rm=TRUE)]
spaced[,near:=!is.na(nearest) & nearest<=5000L]
spaced[,new_window:=is.na(previous) | previous>10000L]
spacing <- spaced[,.(segments=.N,centres_with_neighbour_within_5kb=sum(near),
    share_with_neighbour_within_5kb=mean(near),distinct_merged_10kb_windows=sum(new_window),
    median_segment_bp=median(as.double(end-start)),share_segments_200_to_600bp=mean(end-start<=600L)),by=state]
print(spacing)
write_precise(spaced,file.path(dest,"center_distances.tsv.gz"))
write_precise(spacing,file.path(dest,"segment_spacing.tsv"))
cat("Saved starts, membership and center distances in",dest,"\n")
