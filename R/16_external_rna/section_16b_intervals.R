# 16_external_rna/section_16b_intervals.R
# Where do aggregate RNA tracks measure exon, intron and whole-body signal?
# Unit    A segment of a gene. The same bases can belong to multiple features.
# Inputs  M10 gene coordinates from 10a and exon rows parsed in 17a
# Outputs 16_external_rna/tables/coverage_* and body_annotation/*.saf
# From research/R in cleave run   Rscript 16_external_rna/section_16b_intervals.R

suppressPackageStartupMessages({library(GenomicRanges); library(dplyr)})
out <- "16_external_rna/tables"
annotation <- "16_external_rna/body_annotation"
dir.create(annotation,showWarnings = FALSE,recursive = TRUE)
m10 <- read.delim("10_rna/tables/gencode_vM10_genes_bed_coordinates.tsv")
features <- readRDS("17_introns/tables/m10_features.rds")
minimum_length <- 100000L
autosomes <- paste0("chr",1:19)

# 16b.1  Whole-body overlap identifies a potential confound in unstranded tracks
# Include genes of either strand. Each body counts itself once.
genes <- filter(m10,chrom %in% autosomes)
spans <- GRanges(genes$chrom,IRanges(genes$start + 1L,genes$end))
genes$overlap_other_gene <- countOverlaps(spans,spans) > 1L
exons <- filter(features,kind == "exon")
stopifnot(!anyDuplicated(genes$gene_id),all(exons$gene_id %in% genes$gene_id))
missing_exons <- anti_join(genes,exons,by = "gene_id")
cat(nrow(genes),"autosomal genes,",nrow(missing_exons),"without exons\n")

# 16b.2  Pool transcripts within a gene and take the complement once
# Gaps between adjacent exon-union pieces include intronic bases irrespective
# of overlap with another gene. The stricter disjoint mask is in 17a.
parent <- match(exons$gene_id,genes$gene_id)
exon_ranges <- IRanges(exons$start + 1L,exons$end)
by_gene <- split(exon_ranges,factor(parent,levels = seq_len(nrow(genes))))
union_ranges <- reduce(by_gene)
intronic_ranges <- gaps(union_ranges,start = genes$start + 1L,end = genes$end)
retained <- which(elementNROWS(union_ranges) > 0L)
stopifnot(all((sum(width(union_ranges)) + sum(width(intronic_ranges)))[retained] ==
              width(spans)[retained]))

# Convert back to BED coordinates and retain the parent row through every
# operation. This preserves gene order and identifies repeated pieces.
bed_segments <- function(ranges,feature) {
  parent <- rep(seq_along(ranges),elementNROWS(ranges))
  coordinates <- unlist(ranges,use.names = FALSE)
  data.frame(parent,feature,start = start(coordinates)-1L,end = end(coordinates))
}
exon_union <- bed_segments(union_ranges,"exon_union")
introns <- bed_segments(intronic_ranges,"intron_only")
full_body <- data.frame(parent = retained,feature = "full_body",
                        start = genes$start[retained],end = genes$end[retained])

# 16b.3  Internal 5' and 3' windows leave out the terminal five percent
# Take floor in genomic coordinates first, then orient the two intervals.
# A long gene on the minus strand has its 5' window at higher coordinates.
long <- retained[width(spans)[retained] >= minimum_length]
internal_window <- function(feature) {
  high <- (genes$strand[long] == "-") == (feature == "body5p")
  left <- ifelse(high,.75,.05)
  right <- ifelse(high,.95,.25)
  x <- data.frame(parent = long,feature,
    start = genes$start[long] + floor(width(spans)[long]*left),
    end = genes$start[long] + floor(width(spans)[long]*right))
  internal <- inner_join(introns,x,by = "parent",suffix = c("","_window"),relationship = "many-to-one") %>%
    transmute(parent,feature = paste0(feature_window,"_intronic"),
              start = pmax(start,start_window),end = pmin(end,end_window)) %>%
    filter(start < end)
  bind_rows(x,internal)
}
regions <- bind_rows(exon_union,introns,full_body,internal_window("body5p"),internal_window("body3p")) %>%
  arrange(parent) %>%
  transmute(gene_id = genes$gene_id[parent],chrom = genes$chrom[parent],start,end,feature)
print(filter(regions,gene_id == genes$gene_id[long[1]]) %>% group_by(feature) %>%
        summarise(pieces = n(),bp = sum(end - start),.groups = "drop"))
print(regions %>% group_by(feature) %>%
        summarise(pieces = n(),bp = sum(as.double(end)-start),.groups = "drop"))
readr::write_tsv(regions,file.path(out,"coverage_intervals.tsv.gz"),num_threads = 1)
readr::write_tsv(genes,file.path(out,"coverage_gene_annotation.tsv.gz"),num_threads = 1)

# 16b.4  featureCounts needs one-based inclusive SAF coordinates
# The body annotation includes all chromosomes. The other three files use
# autosomes. Only the body and exon-union annotations entered these counts.
write_saf <- function(rows,name) {
  saf <- transmute(rows,GeneID = gene_id,Chr = chrom,Start = start+1L,End = end,Strand = strand)
  stopifnot(all(saf$Start <= saf$End),all(saf$Strand %in% c("+","-")))
  path <- file.path(annotation,paste0(name,".saf"))
  data.table::fwrite(saf,path,quote = FALSE,sep = "\t",nThread = 1)
  cat(path,nrow(saf),"pieces,",n_distinct(saf$GeneID),"IDs\n")
}
annotated <- left_join(regions,select(genes,gene_id,strand),by = "gene_id",relationship = "many-to-one")
quartiles <- filter(annotated,feature %in% c("body5p_intronic","body3p_intronic")) %>%
  mutate(gene_id = paste(gene_id,feature,sep = "|"))
write_saf(m10,"gene_body")
write_saf(filter(annotated,feature == "intron_only"),"intron_only")
write_saf(quartiles,"intronic_quartile")
write_saf(filter(annotated,feature == "exon_union"),"exon_union")
