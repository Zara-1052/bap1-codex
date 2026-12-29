# 65_methylation_panels/section_65p04_gene_promoter_states.R
# Do the historical "promoter" labels describe the gene or its promoter?
# Unit    A tested adult DMR interval, minimum-q by symbol for gene bodies.
# Inputs  06e gene calls, four run-5 promoter and TSS BEDs, six reference
#         peak sets and TxDb.Mmusculus.UCSC.mm10.knownGene 3.10.0.
# Outputs 65_methylation_panels/tables/ TSS positions, six annotated releases
#         in dmr_states.rds, interval multiplicities and coordinate effects.
# From research/R in mariner_env run
# Rscript 65_methylation_panels/section_65p04_gene_promoter_states.R

suppressPackageStartupMessages({
  library(GenomicRanges)
  library(GenomicFeatures)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene)
  library(dplyr)
})
source("65_methylation_panels/panel_inputs.R")
source("65_methylation_panels/chromatin_context.R")
dir.create(panel_dir,recursive=TRUE,showWarnings=FALSE)
txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
gene_calls <- readRDS("06_reported_regions/historical/annotations/gene_calls.rds")
chip <- setNames(lapply(names(chip_files),read_chip),names(chip_files))
print(vapply(chip,nrow,1L))

# 1. A gene start and a transcript start answer different questions.
# resize(...,fix="start") follows strand, using the larger genomic
# coordinate on the reverse strand. Save both definitions as single-base BED rows.
gene_start <- resize(suppressMessages(GenomicFeatures::genes(txdb)),1L,fix="start")
tx_start <- promoters(txdb,upstream=0L,downstream=1L)
as_bed <- function(x) data.frame(chr=as.character(seqnames(x)),start0=start(x)-1L,
                                 end=end(x),strand=as.character(strand(x)))
points <- list(gene=as_bed(gene_start),tx=as_bed(tx_start))
print(vapply(points,nrow,1L))
saveRDS(points,file.path(panel_dir,"knownGene_starts.rds"))

# 2. The original adult comparison passed the gene start directly to
# a closed interval. It also used reference peak starts as printed.
# Count all hits before converting multiplicities to overlap indicators.
gene_fields <- c("chr","start","end","num_contexts","mean_coverage","mean_mod_group1",
                 "mean_mod_group2","mod_fold_change","mod_difference","test_statistic","dmr_pvalue",
                 "dmr_qvalue","annotation","gene","significant")
gene_mc <- as.data.frame(gene_calls$adult_mc[gene_fields])
query <- GRanges(gene_mc$chr,IRanges(gene_mc$start,gene_mc$end))
chip_gr <- lapply(chip,function(x) GRanges(x$chr,IRanges(x$start,x$end)))
# The files do not all contain the same minor contigs. Restrict the
# reference to chromosomes present in the query, preserving all queries.
reference_hits <- function(x,reference) {
  common <- intersect(seqlevels(x),seqlevels(reference))
  keep <- GenomeInfoDb::keepSeqlevels(reference,common,pruning.mode="coarse")
  countOverlaps(x,keep,ignore.strand=TRUE)
}
hits <- as.data.frame(lapply(chip_gr,function(ref) reference_hits(query,ref)))
nearest <- distanceToNearest(query,gene_start,ignore.strand=TRUE)
gap <- rep(NA_integer_,length(query))
gap[queryHits(nearest)] <- mcols(nearest)$distance
gene_state <- state_of(as.data.frame(hits>0),gap)
print(table(gene_state,gene_mc$significant))
print(cbind(gene_mc[1:3,c("gene","chr","start","end")],hits[1:3,],gap=gap[1:3],state=gene_state[1:3]))

# 3. Verify the same flags independently by counting ordered endpoints.
# The promoter and short TSS BEDs use [start,end), translated to
# [start+1,end] here, and distance to a transcript start. Classify first
# and collapse repeated intervals only in the summaries in 65p08.
ordered <- endpoint_states(gene_mc,chip,points$gene)
stopifnot(identical(hits,ordered$counts),all.equal(gap,ordered$nearest$gap)==TRUE,
          identical(gene_state,ordered$nearest$chromatin_state))
load_region <- function(unit,mark) {
  if (unit=="gene") return(as.data.frame(gene_calls[[paste0("adult_",mark)]][gene_fields]))
  raw <- read_bed(bed_file(if(unit=="prom") "promoters" else "tss",mark))
  raw %>% transmute(chr=paste0("chr",Chromosome),start=Start,end=End,num_contexts,mean_coverage,
    mean_mod_group1=mean_mod_group_1,mean_mod_group2=mean_mod_group_2,mod_fold_change,
    mod_difference,test_statistic,dmr_pvalue,dmr_qvalue,annotation=Annotation,gene=Name,
    significant=dmr_qvalue<alpha)
}
chip_bed <- lapply(chip,function(d) transform(d,start=start+1L))
regions <- membership <- sensitivity <- list()
for (unit in c("gene","prom","tss")) for (mark in marks) {
  label <- paste(unit,mark,sep="_")
  d <- load_region(unit,mark)
  q <- d[c("chr","start","end")]
  if (unit!="gene") q$start <- q$start+1L
  tss <- if (unit=="gene") points$gene else points$tx
  model <- if (label=="gene_mc") ordered else endpoint_states(q,chip,tss)

  # 4. Keep the underlying historical tests fixed. The separate overlap
  # sensitivity uses BED reference peaks and, for whole genes, restores
  # both GTF endpoints as in 06e. Chapter 09 changes the assay itself.
  restored <- if (unit=="gene") transform(q,start=start+1L,end=end+1L) else q
  corrected <- endpoint_states(restored,chip_bed,tss)
  flags <- as.data.frame(model$counts>0)
  alternative <- as.data.frame(corrected$counts>0)
  sensitivity[[label]] <- data.frame(label,field=c(names(flags),"state","distance"),
    n=nrow(d),changed=c(colSums(flags!=alternative),
      sum(model$nearest$chromatin_state!=corrected$nearest$chromatin_state),
      sum(model$nearest$gap!=corrected$nearest$gap,na.rm=TRUE)))
  names(alternative) <- paste0(names(alternative),"_bed")
  duplicate <- duplicated(q)
  regions[[label]] <- cbind(d,flags,distance_to_tss=model$nearest$gap,width_bp=d$end-d$start,
      chromatin_state=model$nearest$chromatin_state,contains_tss=model$nearest$contains_tss,
      alternative,state_bed=corrected$nearest$chromatin_state,distance_bed=corrected$nearest$gap,
      duplicate)
  membership[[label]] <- data.frame(label,rows=nrow(d),called=sum(d$significant),unique=sum(!duplicate),
    close=sum(model$nearest$gap<=2000L,na.rm=TRUE),distance_zero=sum(model$nearest$gap==0,na.rm=TRUE),
    contains=sum(model$nearest$contains_tss),new_width=median(restored$end-restored$start+1L),
    old_width=median(q$end-q$start+1L))
}
print(bind_rows(membership))
changes <- bind_rows(sensitivity)
print(filter(changes,changed>0))
saveRDS(regions,file.path(panel_dir,"dmr_states.rds"))
write_precise(bind_rows(membership),file.path(panel_dir,"dmr_membership.tsv"))
write_precise(changes,file.path(panel_dir,"dmr_coordinate_changes.tsv"))
write_precise(bind_rows(regions,.id="unit") %>% filter(duplicate),
              file.path(panel_dir,"repeated_intervals.tsv"))
cat("Saved two TSS references and six sets of annotated calls in",panel_dir,"\n")
