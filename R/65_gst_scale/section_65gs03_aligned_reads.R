# 65_gst_scale/section_65gs03_aligned_reads.R
# Do genotype changes persist if both ends contribute separately?
# Unit    A MAPQ 30 read alignment overlapping a February GST
#         window, gene body or merged union, measured on one autosome.
# Inputs  65ga01 BAM paths and 65gs02 windows, gene bodies and explicit BED coordinates.
# Outputs 65_gst_scale/tables/ read_windows.rds, read_genes.rds, read_sets.tsv
#         and reads/{track}.rds with chromosome counts and restored endpoints.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_scale/section_65gs03_aligned_reads.R

suppressPackageStartupMessages({library(Rsamtools);library(GenomicAlignments)})
source("65_gst_scale/signal_grid.R")
source("65_gst_runs/fragment_sets.R")
lib <- gst_libraries()
windows <- read_scale("scale_windows.rds")
windows <- windows[windows$chrom %in% autosomes,]
genes <- read_scale("scale_genes.tsv")
folder <- file.path(scale_tables,"reads")
dir.create(folder,recursive=TRUE,showWarnings=FALSE)
mapq <- 30L
flag_mask <- 0x704L

# 1. Use the samtools bedcov exclusion mask. It excludes unmapped,
# secondary, QC-failed and duplicate reads. Supplementary alignments
# and improper pairs can still enter this check. No midpoint is used.
window_index <- split(seq_len(nrow(windows)),windows$chrom)
gene_index <- split(seq_len(nrow(genes)),genes$chrom)
count_chromosome <- function(path,chr) {
  query <- GRanges(chr,IRanges(1L,unname(bp[chr])))
  param <- ScanBamParam(which=query,mapqFilter=mapq,what=c("pos","flag","cigar"))
  z <- scanBam(path,param=param)[[1L]]
  include <- bitwAnd(z$flag,flag_mask)==0L
  a <- z$pos[include]-1L
  b <- a+cigarWidthAlongReferenceSpace(z$cigar[include])
  stopifnot(!anyNA(a),!anyNA(b),all(a<b),!is.unsorted(a))
  j <- window_index[[chr]]
  w <- windows[j,]
  i <- gene_index[[chr]]
  g <- genes[i,]
  # A read can hit two adjacent features, but a union counts it
  # at most once. For a half-open feature [a,b) the final covered
  # position is b−1. Add one at the gene end only in the correction.
  window <- overlap_totals(a,b,w$a,w$b)
  body <- overlap_totals(a,b,g$a,g$b)
  restored <- overlap_totals(a,b,g$a,g$restored_end)
  up <- sum(in_union(a,b,w$a[w$up],w$b[w$up]))
  down <- sum(in_union(a,b,w$a[w$down],w$b[w$down]))
  all_regions <- sum(in_union(a,b,w$a,w$b))
  counts <- data.frame(chrom=chr,total=length(a),up,down,all=all_regions,
          extra=sum(window)-all_regions,extra_up=sum(window[w$up])-up,
          extra_down=sum(window[w$down])-down,supplementary=sum(bitwAnd(z$flag[include],0x800L)!=0))
  list(window=window,body=body,restored=restored,counts=counts)
}

# 2. Inspect a whole chromosome before combining all libraries.
# Preserve genomic row order even though the release is sorted by FDR.
one_library <- function(i) {
  sample <- lib$track[i]
  window <- integer(nrow(windows))
  body <- restored <- integer(nrow(genes))
  counts <- list()
  for (chr in autosomes) {
    z <- count_chromosome(lib$bam[i],chr)
    window[window_index[[chr]]] <- z$window
    body[gene_index[[chr]]] <- z$body
    restored[gene_index[[chr]]] <- z$restored
    counts[[chr]] <- z$counts
    if (i==1L && chr=="chr1") {
      print(z$counts)
      print(head(cbind(windows[window_index[[chr]],],reads=z$window)))
    }
  }
  counts <- do.call(rbind,counts)
  stopifnot(all(restored>=body),all(counts$extra>=0))
  saveRDS(list(window=window,body=body,restored=restored,by_chrom=counts),
              file.path(folder,paste0(sample,".rds")))
  total <- colSums(counts[-1L])
  cat(sample,total["total"],"reads,",total["all"],"touching windows\n")
  data.frame(track=sample,as.list(total))
}
rows <- parallel::mclapply(seq_len(nrow(lib)),one_library,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(rows,is.data.frame,TRUE))
if(length(failed)) {print(lib[failed,]);print(rows[[failed[1]]]);stop("Individual counts failed")}
totals <- do.call(rbind,rows)

# 3. Store windows by release ID and genes by symbol. The chromosome
# reference and screen stay fixed across the two interval definitions.
measured <- lapply(lib$track,function(t) readRDS(file.path(folder,paste0(t,".rds"))))
assemble <- function(field,names) {
  value <- do.call(cbind,lapply(measured,"[[",field))
  dimnames(value) <- list(names,lib$track)
  value
}
peak <- assemble("window",windows$row_id)
body <- assemble("body",genes$gene)
restored <- assemble("restored",genes$gene)
print(head(totals))
print(head(peak[,1:3]))
saveRDS(peak,file.path(scale_tables,"read_windows.rds"))
saveRDS(list(original=body,restored=restored),file.path(scale_tables,"read_genes.rds"))
write_precise(totals,file.path(scale_tables,"read_sets.tsv"))
cat("Saved alignment measurements in",scale_tables,"\n")
