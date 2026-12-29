# 18_local_rna/section_18j_disjoint_tiles.R
# Which broader DNA windows have a single host, and where is local RNA relative to it?
# Unit    One disjoint 500 bp tile in one of fourteen libraries
# Inputs  18a windows, 17b per-library tile profiles, 18e sample order and 45f gene models
# Outputs 18_local_rna/tables/tile_context.tsv.gz, tile_boundaries.tsv, tile_rna.rds and tile_base.rds
# From research/R in cleave run   Rscript 18_local_rna/section_18j_disjoint_tiles.R

suppressPackageStartupMessages({library(GenomicRanges);library(dplyr)})
source("shared/measurements.R")
source("18_local_rna/paired_contrasts.R")
out <- "18_local_rna/tables"
tile_dir <- "18_local_rna/tiles"
windows <- readRDS(file.path(out,"windows.rds"))
genes <- as.data.frame(readRDS("45_acquisition/tables/gene.rds"))
meta <- read.delim(file.path(out,"tile_normalization.tsv"))
stopifnot(!anyDuplicated(genes$gene_id),all(genes$strand %in% c("+","-")),
          identical(meta$condition,rep(c("ctrl","mut"),7)))

# 18j.1  Find all M25 gene bodies touching the 500 bp core
# Both input tables are zero-based and half-open. Shift each start once.
# Count a unique gene per strand. A single host on either strand gives
# an orientation independent of the observed RNA.
tile_ranges <- GRanges(windows$chrom,IRanges(windows$start+1L,windows$end))
gene_ranges <- GRanges(genes$chrom,IRanges(genes$start+1L,genes$end))
hits <- findOverlaps(tile_ranges,gene_ranges)
tile <- queryHits(hits)
gene <- subjectHits(hits)
nplus <- tabulate(tile[genes$strand[gene] == "+"],nrow(windows))
nminus <- tabulate(tile[genes$strand[gene] == "-"],nrow(windows))
total <- nplus+nminus
single <- total[tile] == 1L
host <- rep(NA_integer_,nrow(windows))
host[tile[single]] <- gene[single]
context <- data.frame(id = seq_len(nrow(windows))-1L,windows[c("chrom","start","end")],
                      n_gene_plus = nplus,n_gene_minus = nminus,
                      host_id = genes$gene_id[host],host_name = genes$name[host],host_strand = genes$strand[host],
                      context = case_when(total == 0 ~ "intergenic",total > 1 ~ "multiple_genes",
                                          windows$exon <= 250 ~ "exon",TRUE ~ "unique_intron"),
                      row.names = NULL)
context$neighborhood <- paste0(context$chrom,":",context$start %/% 25000L)
context$gene_or_bin <- coalesce(context$host_id,context$neighborhood)
print(table(context$context,context$host_strand,useNA = "always"))

# 18j.2  Compare the distance criterion to exact overlap
# The center is start+250. The leftmost included base is 250 bp away,
# while the rightmost is only 249 bp away. Retain boundary exceptions.
different <- (total > 0) != (windows$all_body <= 250)
boundary <- data.frame(context[different, ],center = windows$center[different],
                       distance = windows$all_body[different],overlap = total[different] > 0)
print(head(boundary))
stopifnot(mean(!different) > .999)
readr::write_tsv(context,file.path(out,"tile_context.tsv.gz"),num_threads = 1)
readr::write_tsv(boundary,file.path(out,"tile_boundaries.tsv"),num_threads = 1)

# 18j.3  Divide summed aligned bases by each region's width
# The historical tile pipeline first stored each base density and strand
# total in single precision. Restore those steps before dividing by library
# factors. Keep all integer totals for later checks on silent windows.
nr <- nrow(windows)
samples <- meta$public_name
intervals <- list(core500 = 8:9,core1000 = 7:10,left500 = 7:8,right500 = 9:10,
                  left250 = 8L,right250 = 9L,leftflank = 1:6,rightflank = 11:16)
blank <- matrix(0L,nr,nrow(meta),dimnames = list(NULL,samples))
values <- list()
bp <- matrix(0,nr,16L,dimnames = list(NULL,seq.int(-2000L,1750L,250L)))
for (strand in c("plus","minus")) {
  for (part in c("frag","junction",names(intervals))) values[[paste(strand,part,sep = "_")]] <- blank
}
for (i in seq_along(samples)) {
  library_counts <- readRDS(file.path(tile_dir,paste0(samples[i],".rds")))
  stopifnot(identical(dim(library_counts$b),c(nr,2L,16L)),nrow(library_counts$n) == nr)
  for (s in 1:2) {
    strand <- c("plus","minus")[s]
    values[[paste0(strand,"_frag")]][,i] <- library_counts$n[,s]
    values[[paste0(strand,"_junction")]][,i] <- library_counts$j[,s]
    bases <- library_counts$b[,s, ]
    bp <- bp+bases
    for (region in names(intervals)) {
      bins <- intervals[[region]]
      n <- rowSums(bases[,bins,drop = FALSE])
      depth <- float32(float32(n)/(250*length(bins)))
      values[[paste(strand,region,sep = "_")]][,i] <- depth
    }
  }
  cat(samples[i],sum(library_counts$n),"fragment-tile overlaps\n")
}

# 18j.4  Separate opposite-arm geometry from host direction
# Outward signal means left minus and right plus. The 250 bp arms cover
# the 500 bp core, and the 500 bp arms cover 1 kb. Other tiles may share
# flanking bases. Their core windows never overlap.
values$plus_flank <- float32((values$plus_leftflank+values$plus_rightflank)/2)
values$minus_flank <- float32((values$minus_leftflank+values$minus_rightflank)/2)
for (key in c("frag","junction","core500","core1000","flank","left500","right500","left250","right250")) {
  sum_strands <- values[[paste0("plus_",key)]]+values[[paste0("minus_",key)]]
  values[[key]] <- if (key %in% c("frag","junction")) sum_strands else float32(sum_strands)
}
values$outward <- float32((values$minus_left500+values$plus_right500)/2)
values$inward <- float32((values$plus_left500+values$minus_right500)/2)
values$outward250 <- float32((values$minus_left250+values$plus_right250)/2)
values$inward250 <- float32((values$plus_left250+values$minus_right250)/2)
for (key in c("frag","core500","core1000","flank","junction")) {
  plus <- values[[paste0("plus_",key)]]
  minus <- values[[paste0("minus_",key)]]
  values[[paste0("host_",key)]] <- oriented(plus,minus,context$host_strand)
  values[[paste0("anti_",key)]] <- oriented(minus,plus,context$host_strand)
}
stopifnot(all((rowSums(values$frag) == 0L) == (rowSums(bp[,8:9]) == 0L)))
saveRDS(values,file.path(out,"tile_rna.rds"))
saveRDS(bp,file.path(out,"tile_base.rds"))
cat("Saved",nr,"tiles,",length(values),"site by library matrices and pooled base counts to",out,"\n")
