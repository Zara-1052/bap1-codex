# 84_spatial_recount/section_84d_rebuild_support.R
# Which H3K27ac peaks support a comparison with and without neighboring peaks?
# Unit: an original autosomal H3K27ac peak with one chosen control ATAC center.
# Inputs: two original control BED files, three exclusions, 03 genes and islands,
#         and 81d counts for the five intervals.
# Outputs: 84_spatial_recount/tables/{support.tsv.gz,limits.rds,center_choices.tsv.gz}
# Working directory: research/R
# Rscript 84_spatial_recount/section_84d_rebuild_support.R

suppressPackageStartupMessages(library(dplyr))
source("84_spatial_recount/recount_design.R")
lab <- file.path(Sys.getenv("LAB_2","/data2/rs_256"),"workdir/Func_annotation_v2")
directory <- file.path(lab,"subtracted_bedfiles/consensus/Epi")
mariner <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"mariner_hi-c")
genes <- read.delim("03_regions/tables/genes.tsv.gz")
islands <- read.delim("03_regions/tables/islands.tsv.gz")
data.table::setDTthreads(1L)
bed <- function(file) data.table::fread(file,select=1:3,header=FALSE,
                                        col.names=c("chrom","start","end"),data.table=FALSE)
ac <- bed(file.path(directory,"K27ac_ctrl.bed"))
atac <- bed(file.path(directory,"ATAC_ctrl.bed"))
peaks <- ac %>% filter(chrom %in% autosomes) %>% mutate(row=row_number()-1L)
stopifnot(!anyDuplicated(peaks[c("chrom","start","end")]))

# 1. Obtain all overlapping pairs from the BEDs. The center of an
# even-width interval is the first base of its right half. In a tie,
# keep the lower ATAC coordinate. No hit keeps the acetylation midpoint.
mid <- peaks$start+(peaks$end-peaks$start)%/%2L
points <- atac %>% transmute(chrom,start=start+(end-start)%/%2L,end=start+1L)
hits <- GenomicRanges::findOverlaps(as_bed_ranges(peaks),as_bed_ranges(points),ignore.strand=TRUE)
ix <- S4Vectors::queryHits(hits)
choices <- data.frame(row=peaks$row[ix],mid=mid[ix],atac=points$start[S4Vectors::subjectHits(hits)]) %>%
   mutate(distance=abs(mid-atac)) %>% arrange(row,distance,atac) %>% mutate(chosen=!duplicated(row))
top <- filter(choices,chosen)
peaks$center <- mid
peaks$center[top$row+1L] <- top$atac
peaks$chrom_number <- as.integer(sub("^chr","",peaks$chrom))
peaks$n_atac <- tabulate(ix,nbins=nrow(peaks))
print(head(choices))
print(table(has_atac=peaks$n_atac>0,moved=peaks$center!=mid))
write_precise(choices,file.path(audit_tables,"center_choices.tsv.gz"))

# 2. Check masking on the union of the full peak and its 25 kb span.
# Count acetylation neighborhoods on the span alone. Promoters and
# CpG islands refer to the one selected base.
mask <- bind_rows(bed(file.path(mariner,"abc/reference/mm10_merged_blacklist.bed")),
                  bed(file.path(mariner,"tads/cre_artifact_blacklist.bed")),
                  bed(file.path(lab,"mm10_gaps.bed")),
                  data.frame(chrom="chr8",start=30000000L,end=72000000L))
limits <- peaks %>% transmute(chrom,start=pmin(start,center-12500L),end=pmax(end,center+12500L))
clean <- !overlaps_bed(limits,mask)
neighbors <- peaks %>% transmute(chrom,start=center-12500L,end=center+12500L)
peaks$active25 <- GenomicRanges::countOverlaps(as_bed_ranges(neighbors),as_bed_ranges(peaks),ignore.strand=TRUE)
point <- peaks %>% transmute(chrom,start=center,end=center+1L)
promoters <- genes %>% filter(gene_type=="protein_coding") %>% transmute(chrom,start=tss-2000L,end=tss+2001L)
peaks$prom <- overlaps_bed(point,promoters)
peaks$island <- overlaps_bed(point,islands)

# 3. Compare the written CG and CAC rule with the additional measured
# contexts. Keep each eligibility decision for following a missing peak.
covered <- lapply(main_bands,function(z) {
  d <- panel_dna(z)
  index <- match(peaks$row,d$row)
  stopifnot(!anyNA(index))
  d[index,c("nCG","nCAC","nCC","nother_CA","nCTC")]
})
names(covered) <- main_bands
minimum <- Reduce(pmin,lapply(covered,as.matrix))
support <- data.frame(peaks[c("row","chrom","center")],clean,has_atac=peaks$n_atac>0,minimum)
support$cg_cac <- clean & support$has_atac & support$nCG>0 & support$nCAC>0
peaks$main <- support$cg_cac & support$nCC>0 & support$nother_CA>0 & support$nCTC>0
print(table(written=support$cg_cac,all_contexts=peaks$main))
print(head(support[!peaks$main, ]))
saveRDS(support,file.path(audit_tables,"limits.rds"))

# 4. For the stricter comparison, retain the first eligible center on
# each chromosome. Advance 25 kb before admitting another. Do this
# before screening on chromatin changes or inspecting DNA effects.
disjoint <- function(center) {
  accepted <- logical(length(center))
  next_start <- -Inf
  for (i in order(center)) {
    if (center[i]-12500L<next_start) next
    accepted[i] <- TRUE
    next_start <- center[i]+12500L
  }
  stopifnot(all(diff(sort(center[accepted]))>=25000L))
  accepted
}
peaks$no_overlap <- FALSE
for (chr in autosomes) {
  take <- which(peaks$main & peaks$chrom==chr)
  peaks$no_overlap[take] <- disjoint(peaks$center[take])
}
print(table(peaks$main,peaks$no_overlap))
write_precise(select(peaks,-row),file.path(audit_tables,"support.tsv.gz"))
cat(nrow(peaks),"peaks and",sum(peaks$no_overlap),"separated centers in",audit_tables,"\n")
