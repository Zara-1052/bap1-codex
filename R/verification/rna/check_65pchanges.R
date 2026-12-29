# From research/R   Rscript verification/rna/check_65pchanges.R
# Cross-check new coordinate and assignment comparisons by going back
# to the annotation rows. Use GRanges to check the sorted-endpoint
# algorithm and chromosome equality, then repeat the grouping choices.
suppressPackageStartupMessages({
  library(GenomicRanges)
  library(dplyr)
})
source("verification/rna/meth_panel_checks.R")
source("65_methylation_panels/chromatin_context.R")
calls <- read_panel_file("dmr_states.rds")
points <- read_panel_file("knownGene_starts.rds")
gst <- read_panel_file("gst_states.rds")
arrays <- list()
references <- setNames(lapply(names(chip_files),function(n) {
  x <- read_chip(n)
  GRanges(x$chr,IRanges(x$start+1L,x$end))
}),names(chip_files))
for (name in c(names(calls),"gst")) {
  d <- if(name=="gst") gst else calls[[name]]
  gene <- startsWith(name,"gene")
  tss <- if (gene) points$gene else points$tx
  starts <- GRanges(tss$chr,IRanges(tss$end,width=1L))
  q <- GRanges(d$chr,IRanges(d$start+as.integer(name!="gst"),d$end+as.integer(gene)))
  nearest <- distanceToNearest(q,starts)
  gap <- rep(NA_integer_,nrow(d))
  gap[queryHits(nearest)] <- mcols(nearest)$distance
  overlap <- as.data.frame(lapply(references,function(r) {
    chosen <- GenomeInfoDb::keepSeqlevels(r,intersect(seqlevels(r),seqlevels(q)),pruning.mode="coarse")
    countOverlaps(q,chosen)>0
  }))
  # Apply the hierarchy in reverse, allowing a higher-priority label
  # to overwrite a lower-priority one. This checks all state labels
  # separately from the implementation in chromatin_context.R.
  near <- is.finite(gap) & gap<=2000
  state <- rep("Unmarked",nrow(d))
  state[!near & overlap$H3K4me1 & !overlap$H3K27ac & !overlap$H3K27me3] <- "Poised_Enhancer"
  state[!near & overlap$H3K27ac] <- "Active_Enhancer"
  state[!near & overlap$H3K27me3] <- "Polycomb"
  state[overlap$Bivalent] <- "Bivalent_Promoter"
  state[near & overlap$H3K27me3 & !overlap$H3K27ac] <- "Repressed_Promoter"
  state[near & overlap$H3K4me3 & !overlap$H3K27me3] <- "Active_Promoter"
  if (name=="gst") {
    arrays[[name]] <- part4("GST restored reference",d$bed_state,state)
    arrays$gst_me3 <- part4("GST me3 BED",d$me3_bed,overlap$H3K27me3)
  } else {
    arrays[[name]] <- part4(paste(name,"restored"),d$state_bed,state)
    arrays[[paste(name,"dist")]] <- part4(paste(name,"restored gap"),d$distance_bed,gap)
    for (k in names(chip_files)) arrays[[paste(name,k)]] <- part4(paste(name,k),d[[paste0(k,"_bed")]],overlap[[k]])
    if(gene) {
      old <- GRanges(d$chr,IRanges(d$start,d$end))
      adjacent <- countOverlaps(old,starts)==0L & d$distance_to_tss==0L
      arrays[[paste(name,"end")]] <- part4(paste(name,"right edge"),
        countOverlaps(q,starts)>0,d$contains_tss | adjacent)
    }
  }
}

# An exact check of the sensitivity to nearest ties, independent
# of reading the chosen-candidate table or using the same dplyr group.
raw <- gst_input()
u <- read_panel_file("nearest_state_diagnostics.tsv.gz")
nameset <- raw[!is.na(raw$SYMBOL) & raw$SYMBOL %in% u$gene,]
row_order <- order(abs(nameset$distanceToTSS),nameset$Chr,nameset$Start,nameset$End,method="radix")
first <- nameset[row_order,]
selected <- first[match(u$gene,first$SYMBOL),]
arrays$peak_index <- part4("Tie by genomic position",u$position,selected$input_row)
dna <- GRanges(u$chr,IRanges(u$start+1L,u$end))
transcript <- GRanges(selected$Chr,IRanges(selected$geneStart,selected$geneEnd))
peak <- GRanges(selected$Chr,IRanges(selected$Start,selected$End))
arrays$tx <- part4("Transcript aligned",u$transcript_aligned,
                  as.character(seqnames(dna))==as.character(seqnames(transcript)) &
                  width(pintersect(ranges(dna),ranges(transcript),resolve.empty="max.start"))>0L)
arrays$peak <- part4("Peak overlap",u$peak_overlaps,
                    as.character(seqnames(dna))==as.character(seqnames(peak)) &
                    width(pintersect(ranges(dna),ranges(peak),resolve.empty="max.start"))>0L)
# Corrected edgeR decisions independently recovered from the complete
# set of reported changes. Join by the original tested row and mark.
source <- read4("changed_calls.tsv","09_endpoint_effects/tables")
all <- source[source$stage=="adult" & source$unit=="genes" & source$mark %in% marks,]
eligible <- read_panel_file("gene_pool_links.tsv.gz")$source_idx
reported <- read5("edge_call_changes")
id <- function(d) sort(paste(d$mark,d$source_idx,d$original_call,d$call))
arrays$calls <- part4("Endpoint decisions",id(reported),id(all[all$source_idx %in% eligible,]))
arrays5(arrays,"changes")
