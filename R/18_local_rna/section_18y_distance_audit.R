# 18_local_rna/section_18y_distance_audit.R
# Does "no gene within 2 kb" mean distance from the center or the tile edge?
# Unit    One distal dual-gain window in the first normal DNA-gain screen
# Inputs  18a windows, 17b tile overlaps, M25 GTF on EC2
# Outputs 18_local_rna/audit/local_rna_{L1,541_tiles,zero,far_tiles}.tsv and site decisions
# From research/R in mariner_env run   Rscript 18_local_rna/section_18y_distance_audit.R

suppressPackageStartupMessages({library(GenomicRanges);library(dplyr)})
source("18_local_rna/dna_contribution.R")
source("shared/formats.R")
out <- "18_local_rna/audit"
dir.create(out,recursive = TRUE,showWarnings = FALSE)
gtf <- "/data2/codex/repos/mariner_hi-c/abc/reference/gencode.vM25.annotation.gtf.gz"
tiles <- readRDS("18_local_rna/tables/windows.rds")
files <- list.files("18_local_rna/tiles",pattern = "^RNAseqLate.*[.]rds$",full.names = TRUE)
stopifnot(length(files) == 14L)

# 18y.1  Pool every fragment and aligned base across libraries
# Rebuild the two zero tests from strand totals. Use separate flags for
# the two mark gains and confirm that they recreate the combined flag.
core <- bases <- numeric(nrow(tiles))
for (path in files) {
  x <- readRDS(path)
  stopifnot(identical(dim(x$b),c(nrow(tiles),2L,16L)))
  core <- core+rowSums(x$n)
  bases <- bases+rowSums(x$b)
}
stopifnot(all(tiles$flag_both == (tiles$flag_k4 & tiles$flag_ring)))
population <- data.frame(tiles,row = seq_len(nrow(tiles))-1L,core,base4 = bases) %>%
  filter(gain11,distal,!ring_tested,flag_k4,flag_ring) %>%
  mutate(zero_core = core == 0,zero_4kb = base4 == 0)
cat(nrow(population),"distal dual-gain tiles outside tested RING1B peaks\n")

# 18y.2  Parse gene boundaries directly from the GTF
# A ±2 kb exclusion from the outside edges spans 4.5 kb. The center
# exclusion spans 4 kb. Check both against the historical distance field.
input <- gzfile(gtf,"rt")
lines <- list()
repeat {
  chunk <- readLines(input,n = 100000L)
  if (!length(chunk)) break
  lines[[length(lines)+1L]] <- chunk[grepl("^[^#\\t]+\\t[^\\t]+\\tgene\\t",chunk,perl = TRUE)]
}
close(input)
gene <- data.table::fread(text = paste(unlist(lines),collapse = "\n"),header = FALSE,sep = "\t",
     select = c(1L,4L,5L),col.names = c("chrom","start","end"),quote = "",data.table = FALSE,nThread = 1)
gene$start <- gene$start-1L
bodies <- GRanges(gene$chrom,IRanges(gene$start+1L,gene$end))
absence <- function(start,end) {
  !overlapsAny(GRanges(population$chrom,IRanges(start+1L,end)),bodies)
}
distance <- population %>%
  transmute(row,chrom,start,end,center,all_body,core,base4,zero_core,zero_4kb,total_adult11,
            primary = all_body > 2000,auditor = all_body >= 2000,
            edge = absence(start-2000,end+2000),centered = absence(center-2000,center+2000))
print(with(distance,table(primary,auditor,edge,centered)))
print(filter(distance,edge != centered))
readr::write_tsv(distance,file.path(out,"gene_distance_decisions.tsv"),num_threads = 1)

# 18y.3  Retain the original inclusion variant and the independent check
# Chromosome omissions vary genomic composition at fixed library estimates.
auditor <- list(distal_outside_both_1517 = distance,far_from_gene_541 = filter(distance,auditor))
records <- list()
for (label in names(auditor)) {
  d <- auditor[[label]]
  for (key in c("zero_core","zero_4kb")) {
    m <- chromosome_contribution(d$chrom,d$total_adult11,rep(1,nrow(d)),d[[key]])
    records[[length(records)+1L]] <- data.frame(population = label,n = nrow(d),zero = key,n_zero = sum(d[[key]]),
       mean_zero = m$effect[2],mz_lo = m$lo[2],mz_hi = m$hi[2],mean_nonzero = m$effect[3],
       fraction_of_net = m$effect[1],fr_lo = m$lo[1],fr_hi = m$hi[1])
  }
}
summary <- bind_rows(records)
primary <- auditor$far_from_gene_541 %>% dplyr::select(row,chrom,start,end,zero_core,zero_4kb,total_adult11)
readr::write_tsv(primary,file.path(out,"local_rna_541_tiles.tsv"),num_threads = 1)
readr::write_tsv(summary,file.path(out,"local_rna_L1.tsv"),num_threads = 1)
edge <- filter(distance,edge) %>% dplyr::select(chrom,start,end,row,core,base4,total_adult11)
readr::write_tsv(edge,file.path(out,"local_rna_far_tiles.tsv"),num_threads = 1)
definitions <- list(edge = filter(distance,edge),center = filter(distance,centered))
verification <- list()
for (definition in names(definitions)) {
  d <- definitions[[definition]]
  for (key in c("zero_core","zero_4kb")) {
    m <- chromosome_contribution(d$chrom,d$total_adult11,rep(1,nrow(d)),d[[key]])
    verification[[length(verification)+1L]] <- data.frame(definition,n = nrow(d),selection = key,n_selected = sum(d[[key]]),
      mean_selected = m$effect[2],mean_lo = m$lo[2],mean_hi = m$hi[2],mean_others = m$effect[3],
      signed_fraction = m$effect[1],frac_lo = m$lo[1],frac_hi = m$hi[1],jk_df = n_distinct(d$chrom)-1L)
  }
}
independent <- bind_rows(verification)
print(independent)
readr::write_tsv(independent,file.path(out,"local_rna_zero.tsv"),num_threads = 1)

# 18y.4  Draw the same 30 + 30 indexed-BAM audit sample
# The effective RandomState seeds were 1 and 2. The PCG generator created
# in the original check did not supply the actual sampling calls.
sample_rows <- function(x,seed) {
  np <- reticulate::import("numpy",convert = FALSE)
  idx <- array_from_file(np$random$RandomState(seed)$choice(nrow(x),size = 30L,replace = FALSE))
  x[idx+1L, ]
}
probe <- bind_rows(zero_4kb = sample_rows(primary[primary$zero_4kb, ],1L),
                   nonzero_core = sample_rows(primary[!primary$zero_core, ],2L),.id = "kind")
readr::write_tsv(probe,file.path(out,"RNA_probes.tsv"),num_threads = 1)
cat("Saved both distance criteria, DNA summaries and 60 selected BAM checks to",out,"\n")
