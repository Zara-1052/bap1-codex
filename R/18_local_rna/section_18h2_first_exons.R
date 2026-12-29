# 18_local_rna/section_18h2_first_exons.R
# Does the local RNA enter an annotated first exon or use its splice donor?
# Unit    One summit and strand, with a union of annotated first exons
# Inputs  18b,c,e sites, M25 models and factors, indexed STAR BAMs on EC2
# Outputs 18_local_rna/tables/first_exon_{models,regions,counts,pooled} tables
# From research/R in cleave run   Rscript 18_local_rna/section_18h2_first_exons.R

suppressPackageStartupMessages({library(Rsamtools);library(cigarillo);library(dplyr)})
source("17_introns/paired_alignments.R")
source("18_local_rna/indexed_reads.R")
out <- "18_local_rna/tables"
bam_dir <- "/data2/rs_256/rnaseq/mouse/aligned"
sites <- read.delim(file.path(out,"sites.tsv"))
sites <- sites[sites$group != "TSS_control", ]
annotation <- read.delim(file.path(out,"local_annotation_M25.tsv.gz"))
meta <- read.delim(file.path(out,"sample_normalization.tsv"))

# 18h2.1  Select transcripts by their oriented start
# Extend to 5 kb for annotations. Clip exon intervals to the central
# 2 kb and remove non-first exons on the same strand for a stricter count.
clip <- function(a,center) {
  keep <- a$start < center+1000 & a$end > center-1000
  IRanges::reduce(IRanges(pmax(a$start[keep],center-1000)+1L,pmin(a$end[keep],center+1000)))
}
describe <- function(pieces) {
  labels <- sprintf("(%d, %d)",start(pieces)-1L,end(pieces))
  paste0("[",paste(labels,collapse = ", "),"]")
}
models <- regions <- intervals <- list()
by_chr <- split(annotation,annotation$chrom)
for (i in seq_len(nrow(sites))) {
  site <- sites[i, ]
  mid <- site$center
  a <- by_chr[[site$chrom]]
  a <- a[a$start < mid+5000 & a$end > mid-5000, ]
  starts <- a %>% filter(kind == "transcript") %>%
    mutate(tss = ifelse(strand == "+",start,end-1L)) %>% filter(abs(tss-mid) <= 500)
  lead <- a %>% filter(kind == "exon",exon_number == 1,transcript_id %in% starts$transcript_id)
  for (st in c("+","-")) {
    first <- lead[lead$strand == st, ]
    if (!nrow(first)) next
    other <- a %>% filter(kind == "exon",strand == st,exon_number != 1)
    spans <- clip(first,mid)
    only <- BiocGenerics::setdiff(spans,clip(other,mid))
    donor <- sort(unique(if (st == "+") first$end else first$start))
    k <- length(regions)+1L
    models[[k]] <- data.frame(site_id = site$site_id,first[c("strand","transcript_id","gene_id","gene_name","start","end")])
    intervals[[k]] <- list(spans = spans,only = only,donor = donor)
    regions[[k]] <- data.frame(site_id = site$site_id,chrom = site$chrom,center = mid,strand = st,
      bp = sum(width(spans)),bp_first_only = sum(width(only)),spans = describe(spans),first_only = describe(only),
      first_donor = paste0("[",paste(donor,collapse = ", "),"]"),n_transcripts = n_distinct(first$transcript_id),
      genes = paste(sort(unique(first$gene_name),method = "radix"),collapse = ","))
  }
}
regions <- bind_rows(regions)
models <- bind_rows(models)
print(regions[grepl("Magi2",regions$genes), ])
stopifnot(!anyDuplicated(regions[c("site_id","strand")]),all(regions$bp_first_only <= regions$bp))
readr::write_tsv(regions,file.path(out,"first_exon_regions.tsv"),num_threads = 1)
readr::write_tsv(models,file.path(out,"first_exon_models.tsv"),num_threads = 1)

# 18h2.2  Require one read with both overlap and donor support
# Fragment counts are unique query names. A donor on the opposite mate
# alone does not qualify an overlapping read as first-splice support.
first_exon_counts <- function(sample) {
  bam <- file.path(bam_dir,paste0(sample,"_Aligned.sortedByCoord.out.bam"))
  reads <- eligible_local(fetch_local(bam,regions,1000L,1000L),regions)
  reads <- reads[reads$plus == (regions$strand[reads$site] == "+"), ]
  blocks <- aligned_blocks(reads)
  splice <- supported_splices(reads)
  splice$site <- reads$site[splice$read]
  splice$donor <- ifelse(reads$plus[splice$read],splice$left,splice$right)
  feature_site <- reads$site[blocks$read]
  count <- function(i) {
    b <- which(feature_site == i)
    block_ranges <- IRanges(blocks$start[b]+1L,blocks$end[b])
    overlap <- function(pieces) unique(blocks$read[b[overlapsAny(block_ranges,pieces)]])
    first <- overlap(intervals[[i]]$spans)
    only <- overlap(intervals[[i]]$only)
    donor <- splice$read[splice$site == i & splice$donor %in% intervals[[i]]$donor]
    supported <- intersect(first,donor)
    stopifnot(all(only %in% first))
    c(first = n_distinct(reads$qname[first]),first_only = n_distinct(reads$qname[only]),
      first_splice = n_distinct(reads$qname[supported]))
  }
  tallies <- t(vapply(seq_len(nrow(regions)),count,numeric(3)))
  id <- match(sample,meta$public_name)
  data.frame(regions[c("site_id","strand")],sample,condition = meta$condition[id],tallies,sf = meta$size_factor[id])
}
counts <- bind_rows(lapply(meta$public_name,first_exon_counts))
pooled <- counts %>% mutate(first_norm = first/sf,first_only_norm = first_only/sf,first_splice_norm = first_splice/sf) %>%
  group_by(site_id,strand,condition) %>%
  summarise(across(c(first,first_only,first_splice),sum),across(ends_with("_norm"),mean),.groups = "drop") %>%
  tidyr::pivot_wider(names_from = condition,values_from = c(first,first_only,first_splice,ends_with("_norm"))) %>%
  left_join(regions,by = c("site_id","strand"),relationship = "one-to-one")
primary <- readRDS(file.path(out,"membership.rds")) %>% filter(early == 1,late == 1,group == "R_gain")
gain <- pooled %>% filter(site_id %in% paste0("r",primary$row))
print(gain %>% dplyr::select(site_id,genes,first_ctrl,first_mut,first_splice_ctrl,first_splice_mut))
print(colSums(gain[c("first_ctrl","first_mut","first_splice_ctrl","first_splice_mut")]))
readr::write_tsv(counts,file.path(out,"first_exon_counts.tsv.gz"),num_threads = 1)
readr::write_tsv(pooled,file.path(out,"first_exon_pooled.tsv"),num_threads = 1)
cat("Saved",n_distinct(regions$site_id),"summits,",nrow(regions),"strand regions and",nrow(counts),"measurements to",out,"\n")
