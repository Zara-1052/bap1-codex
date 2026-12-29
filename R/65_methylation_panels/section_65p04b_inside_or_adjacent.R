# 65_methylation_panels/section_65p04b_inside_or_adjacent.R
# Does zero distance mean the interval contains a transcription start?
# Unit    One gene DMR, one promoter or one short TSS region.
# Inputs  65p04 intervals and strand-aware mm10 gene and transcript starts.
# Outputs 65_methylation_panels/tables/{tss_overlap,tss_adjacent_examples}.tsv.
# From research/R in mariner_env run
# Rscript 65_methylation_panels/section_65p04b_inside_or_adjacent.R

suppressPackageStartupMessages({library(GenomicRanges);library(dplyr)})
source("65_methylation_panels/panel_inputs.R")
source("65_methylation_panels/chromatin_context.R")
regions <- read_panel_file("dmr_states.rds")
points <- read_panel_file("knownGene_starts.rds")
mc <- regions$gene_mc

# 1. There are no intervening bases when the TSS is immediately
# adjacent. At fixed coordinates, change only the containment predicate.
gene_tss <- GRanges(points$gene$chr,IRanges(points$gene$end,width=1L))
body <- GRanges(mc$chr,IRanges(mc$start,mc$end))
inside <- countOverlaps(body,gene_tss)>0L
stopifnot(identical(inside,mc$contains_tss))
print(table(no_gap=mc$distance_to_tss==0,inside,useNA="ifany"))

# 2. Show the original lab intervals, the intervals used to count CpGs,
# and the original GTF spans. Always keep the assays and q calls fixed.
classify_tss <- function(d,tss,left,right) {
  query <- transform(d[c("chr","start","end")],start=start+left,end=end+right)
  gap <- ordered_distance(query,tss)
  key <- paste(tss$chr,tss$end)
  adjacent <- gap$gap==0 & !gap$contains_tss
  before <- adjacent & paste(query$chr,query$start-1L) %in% key
  after <- adjacent & paste(query$chr,query$end+1L) %in% key
  stopifnot(all((before|after)==adjacent,na.rm=TRUE))
  data.frame(gene=d$gene,query,gap,adjacent,before,after)
}
details <- list()
for (unit in names(regions)) {
  d <- regions[[unit]]
  if (startsWith(unit,"gene")) {
    details[[paste(unit,"laboratory")]] <- classify_tss(d,points$gene,0L,0L)
    details[[paste(unit,"tested BED")]] <- classify_tss(d,points$gene,1L,0L)
    details[[paste(unit,"restored GTF")]] <- classify_tss(d,points$gene,1L,1L)
  } else {
    details[[paste(unit,"tested BED")]] <- classify_tss(filter(d,!duplicate),points$tx,1L,0L)
  }
}
all_units <- bind_rows(details,.id="query")
summary <- all_units %>% group_by(query) %>%
  summarise(n=n(),no_tss=sum(is.na(gap)),within_2kb=sum(gap<=2000L,na.rm=TRUE),
    no_gap=sum(gap==0,na.rm=TRUE),contains=sum(contains_tss),adjacent=sum(adjacent,na.rm=TRUE),
    immediately_before=sum(before,na.rm=TRUE),immediately_after=sum(after,na.rm=TRUE),.groups="drop")
examples <- all_units %>% filter(adjacent) %>% group_by(query,before,after) %>% slice_head(n=3) %>% ungroup()
print(summary,width=Inf)
print(examples)
write_precise(summary,file.path(panel_dir,"tss_overlap.tsv"))
write_precise(examples,file.path(panel_dir,"tss_adjacent_examples.tsv"))
cat("Saved containment and adjacency comparisons in",panel_dir,"\n")
