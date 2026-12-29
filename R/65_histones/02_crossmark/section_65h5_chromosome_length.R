# 65_histones/02_crossmark/section_65h5_chromosome_length.R
# Did the historical chromosome 8 length change any count or density?
# Unit    One terminal genomic cell, then one library's remote density.
# Inputs  65h masks, control peaks, GreyListChIP, 65h2 fragments, 65h4
#         midpoint totals, and both historical and mm10 chromosome sizes.
# Outputs 65_histones/02_crossmark/tables/{chr8_grid,chr8_last_fragments,
#         remote_density_change}.tsv and chr8_historical_masks.rds.
# From research/R in mariner_env run
# Rscript 65_histones/02_crossmark/section_65h5_chromosome_length.R

source("shared/precision.R")
source("shared/formats.R")
out <- "65_histones/02_crossmark/tables"
masks <- readRDS(file.path(out,"midpoint_masks.rds"))
regions <- subset(read.delim(file.path(out,"regions.tsv.gz")),chrom=="chr8")
excluded <- subset(read.delim("65_histones/01_runs/early_ub/direct/full/blacklist.tsv"),seqnames=="chr8")
sizes <- read.table("/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.chrom.sizes")
samples <- read.delim(file.path(out,"libraries.tsv"))
classes <- read.delim(file.path(out,"class_counts.tsv"))
# Historical constant from count_fragments.py, class_shares.py and recount.py.
historical <- 129401921L
mm10 <- sizes$V2[sizes$V1=="chr8"]

# 1. Both scripts used floor(length/width)+1. Only the small grid
# acquires new cells. Reconstruct the original class masks by testing
# each extra cell against every possible exclusion and flank.
widths <- c(100L,15000L)
grids <- data.frame(width=widths,historical_bp=historical,mm10_bp=mm10,
       historical_cells=historical%/%widths+1L,mm10_cells=mm10%/%widths+1L)
print(grids)
stopifnot(grids$historical_cells[2]==grids$mm10_cells[2])
write_precise(grids,file.path(out,"chr8_grid.tsv"))
additional <- grids$historical_cells[1]-grids$mm10_cells[1]
first <- grids$mm10_cells[1]*100L
stopifnot(additional>0L,all(regions$end+50000L<=first),all(excluded$end<=first))
old_masks <- masks$chr8
for (name in names(old_masks)) {
  old_masks[[name]] <- c(old_masks[[name]],rep(name=="remote",additional))
}
saveRDS(old_masks,file.path(out,"chr8_historical_masks.rds"))

# 2. Check that no observed midpoint could have entered the added
# cells. This leaves the relative size factors identical even though
# the remote area in the density denominator differs.
data.table::setDTthreads(1L)
arrow <- reticulate::import("pyarrow",convert=FALSE)
arrow$set_cpu_count(1L)
arrow$set_io_thread_count(1L)
pq <- reticulate::import("pyarrow.parquet",convert=FALSE)
last_position <- function(library) {
  file <- pq$ParquetFile(library$path)
  on.exit(file$close())
  total <- maximum <- beyond <- 0
  for (i in seq_len(as.integer(reticulate::py_to_r(file$num_row_groups)))-1L) {
    batch <- file$read_row_group(i,columns=as.list(c("ch","left","span")),use_threads=FALSE)
    d <- reticulate::py_to_r(batch$to_pandas(use_threads=FALSE))
    mid <- with(d[d$ch==8L,],left+span%/%2L)
    total <- total+length(mid)
    maximum <- max(maximum,mid)
    beyond <- beyond+sum(mid>=mm10)
  }
  data.frame(sample=library$sample,chr8_pairs=total,max_midpoint=maximum,beyond)
}
last <- do.call(rbind,lapply(seq_len(nrow(samples)),function(i) last_position(samples[i,])))
print(last)
write_precise(last,file.path(out,"chr8_last_fragments.tsv"))
if (any(last$beyond)) stop("Unexpected pair at the end of chromosome 8")

# 3. Apply the corrected area to exactly the same observed numerator.
# Keep the original convention that a partially filled cell counts
# as 100 bp. Units are fragments per Mb per million autosomal pairs.
bp <- sum(vapply(masks,function(x) sum(x$remote),numeric(1)))*100
old_bp <- bp+additional*100
change <- subset(classes,mark!="ATAC",select=c(sample,mark,genotype,mapq,remote,total))
change$historical_bp <- old_bp
change$mm10_bp <- bp
change$historical <- change$remote/change$total/(old_bp/1e6)*1e6
change$mm10 <- change$remote/change$total/(bp/1e6)*1e6
change$difference <- change$mm10-change$historical
print(change[which.max(abs(change$difference)),])
write_precise(change,file.path(out,"remote_density_change.tsv"))
cat("Saved both density calculations and every terminal check in",out,"\n")
