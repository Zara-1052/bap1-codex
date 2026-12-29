# 29_shipman/section_29sh02_windows.R
# Where can we compare residual histone profiles independently of neighboring genes?
# Unit    a complete, non-overlapping 10 kb interval on chr1–19 of mm10
# Inputs  04 chromosome lengths, mm10 FASTA, 03 GENCODE vM25 and CpG islands, 29c04 merged and gap masks
# Outputs the full unfiltered grid and the reason each bin would be retained or excluded
# From research/R in mariner_env run
# Rscript 29_shipman/section_29sh02_windows.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_shipman/tables"
source("29_reference/chip_sources.R")
archive <- file.path(study,"assay_controls")
genome <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"reference_data/mm10.fa")
genes <- fread("03_regions/tables/all_genes.tsv.gz")
islands <- fread("03_regions/tables/islands.tsv.gz")
masks <- readRDS("29_coding/tables/masks.rds")
width <- 10000L
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29sh02.1  Stop at the last whole tile of each autosome ----
# The filter considers every N inside a tile. Assign a CpG to the
# tile containing its C, including a last-base C followed by a G
# immediately outside the tile. Exclude that extra base from GC.
measure_sequence <- function(chr) {
  n <- bp[[chr]]%/%width
  start <- (seq_len(n)-1L)*width
  end <- start+width
  intervals <- GenomicRanges::GRanges(chr,IRanges::IRanges(start+1L,pmin(end+1L,bp[[chr]])))
  sequence <- Rsamtools::scanFa(genome,param=intervals)
  cpg <- Biostrings::vcountPattern("CG",sequence,fixed=TRUE)
  letters <- Biostrings::letterFrequency(Biostrings::subseq(sequence,end=width),c("GC","N"))
  cat(chr,n,"complete windows,",bp[[chr]]-max(end),"unused bases\n")
  data.table(chrom=chr,start,end,gc=letters[,"G|C"]/width,n_ratio=letters[,"N"]/width,n_cpg=cpg)
}
first <- measure_sequence(autos[1L])
print(head(first[n_ratio==0]))
remaining <- parallel::mclapply(autos[-1L],measure_sequence,mc.cores=workers)
stopifnot(all(vapply(remaining,is.data.frame,logical(1))))
grid <- rbindlist(c(list(first),remaining))
stopifnot(nrow(grid)==sum(bp[autos]%/%width),!anyDuplicated(grid,by=coordinates))

# 29sh02.2  Keep the published masks separate from the gene strata ----
# The external control uses the merged mm10 artifact blacklist and
# assembly gaps only. The experimental Cre mask does not apply here.
grid[,artifact:=touching(grid,masks$merged)>0L]
grid[,gap:=touching(grid,masks$gap)>0L]
grid[,masked:=artifact | gap | n_ratio>0]
grid[,genic:=touching(grid,genes)>0L]
grid[,coding:=touching(grid,genes[gene_type=="protein_coding"])>0L]
grid[,island:=touching(grid,islands)>0L]
expanded <- grid[,.(chrom,start=start-width,end=end+width)]
grid[,intergenic_far:=touching(expanded,genes)==0L]
stopifnot(!any(grid$intergenic_far & grid$genic),all(grid$genic[grid$coding]))
grid[,row0:=.I-1L]
print(grid[,.(windows=.N,far=sum(intergenic_far),outside_islands=sum(intergenic_far & !island)),
           by=.(masked,artifact,gap)])
write_precise(grid,file.path(out,"grid.tsv.gz"))
saveRDS(grid,file.path(out,"grid.rds"))
cat("Saved the 10 kb grid with annotation and mask status in",out,"\n")
