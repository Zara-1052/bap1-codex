# 29_chromhmm/section_29ch09_promoter_definitions.R
# Would a broader promoter definition reverse the conclusion for state 3?
# Unit    an original state segment or a domain after merging gaps no larger than 1 kb
# Inputs  29ch01 segments, 29ch05 control peaks, 29ch08 starts and UCSC CpG islands
# Outputs individual promoter and CpG island memberships, covered bases and independent checks
# From research/R in mariner_env run
# Rscript 29_chromhmm/section_29ch09_promoter_definitions.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_chromhmm/tables"
source("shared/intervals.R")
dest <- file.path(out,"promoters")
cpg_path <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/acquisition/cpgIslandExt.txt.gz")
segments <- fread(file.path(out,"state_segments.tsv.gz"))[main==TRUE & id %in% c("S3","S14","S2")]
sizes <- fread(file.path(out,"chromosomes.tsv"))
starts <- fread(file.path(dest,"gene_and_transcript_starts.tsv.gz"))
peaks <- fread(file.path(out,"peaks/source_rows.tsv.gz"))
islands <- fread(cpg_path,header=FALSE,select=2:4,col.names=c("chrom","start","end"))
islands <- islands[chrom %in% sizes$chrom]

# 29ch09.1  Move from genes to transcripts and merge nearby segments ----
# Gene starts can differ from individual transcript starts. The
# original independent review retained one copy per genomic start
# within a given definition. The transcript filter uses gene_type.
start_sets <- list(
  tss_gene_pc=starts[feature=="gene" & gene_type=="protein_coding"],
  tss_tx_pc=starts[feature=="transcript" & gene_type=="protein_coding"],
  tss_tx_all=starts[feature=="transcript"])
sites <- lapply(start_sets,function(x) unique(x[,.(chrom,position)]))
print(vapply(sites,nrow,1L))
cat(nrow(islands),"CpG islands on included chromosomes\n")
# reduce merges gaps strictly smaller than min.gapwidth. Use
# 1,001 here to include domains separated by precisely 1,000 bp.
merged <- lapply(split(segments,by="id"),function(x) {
  gr <- GenomicRanges::reduce(as_bed_ranges(x),min.gapwidth=1001L)
  data.table(chrom=as.character(GenomicRanges::seqnames(gr)),start=IRanges::start(gr)-1L,end=IRanges::end(gr))
})
domains <- rbindlist(merged,idcol="id")
units <- rbind(segments[,.(id,chrom,start,end,unit="seg")],domains[,.(id,chrom,start,end,unit="dom")])
units[,index:=.I]
print(units[,.N,by=.(id,unit)])
query <- as_bed_ranges(units)

# 29ch09.2  Compute exact base overlap with each expanded start ----
# Treat the start as one base [p,p+1) before extending both sides.
# Distinguish the number of intervals touched from the number of
# bases covered by their union. The latter favors broad segments.
covered_bases <- function(query,features) {
  union <- GenomicRanges::reduce(as_bed_ranges(features))
  hits <- suppressWarnings(GenomicRanges::findOverlaps(query,union))
  i <- S4Vectors::queryHits(hits)
  j <- S4Vectors::subjectHits(hits)
  shared <- pmin(IRanges::end(query)[i],IRanges::end(union)[j])-
            pmax(IRanges::start(query)[i],IRanges::start(union)[j])+1L
  d <- data.table(index=i,bp=shared)[,.(total=sum(bp)),by=index]
  result <- integer(length(query))
  result[d$index] <- d$total
  stopifnot(all(result<=IRanges::width(query)))
  result
}
settings <- data.table(set="cpg_island_overlap",flank_bp=0L,variable="cpg")
units[,cpg:=covered_bases(query,islands)]
for (label in names(sites)) {
  for (flank in c(1000L,2500L)) {
    positions <- sites[[label]]
    window <- positions[,.(chrom,start=pmax(0L,position-flank),
                   end=pmin(sizes$bp[match(chrom,sizes$chrom)],position+1L+flank))]
    name <- paste(label,flank,sep="_")
    units[,(name):=covered_bases(query,window)]
    settings <- rbind(settings,data.table(set=label,flank_bp=flank,variable=name))
  }
}
results <- rbindlist(lapply(seq_len(nrow(settings)),function(i) {
  key <- settings$variable[i]
  units[,.(set=settings$set[i],flank_bp=settings$flank_bp[i],n=.N,n_hit=sum(get(key)>0),
           frac=mean(get(key)>0),bp=sum(end-start),within=sum(get(key)),
           bp_fraction=sum(get(key))/sum(end-start)),by=.(state=id,unit)]
}))
print(results[unit=="seg" & state %in% c("S3","S14")])
write_precise(results,file.path(dest,"promoter_sensitivity.tsv"))

# 29ch09.3  How often does the promoter mark itself occur? ----
# Control H3K4me3 is a complementary measurement. For state 2
# separately ask the reverse question using each H3K27me3 peak.
k4 <- peaks[peakset=="Bap1ad_ctrl_H3K4me3" & included==TRUE]
units[,k4:=covered_bases(query,k4)]
k4_summary <- units[unit=="seg",.(n=.N,n_hit=sum(k4>0),fraction=mean(k4>0),
     bp=sum(end-start),covered=sum(k4),bp_fraction=sum(k4)/sum(end-start)),by=id]
print(k4_summary)
me3 <- peaks[peakset=="Bap1ad_ctrl_H3K27me3"]
me3[,state2:=overlaps_bed(me3,segments[id=="S2"])]
print(me3[,.(all=.N,hits=sum(state2),fraction=mean(state2))])
print(me3[included==TRUE,.(main=.N,hits=sum(state2),fraction=mean(state2))])
write_precise(units,file.path(dest,"per_unit.tsv.gz"))
write_precise(k4_summary,file.path(dest,"k4_support.tsv"))
write_precise(me3,file.path(dest,"me3_state2.tsv"))
cat("Saved promoter definitions, domain assignments and mark checks in",dest,"\n")
