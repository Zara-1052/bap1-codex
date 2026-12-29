# 65_gst_scale/section_65gs01_bigwig_bins.R
# Which values entered a GST percentile calculation?
# Unit    A 50 bp bin in a library-specific or pooled BigWig.
# Inputs  65ga01 list of 62 tracks, 04a sizes, 02b rnorm heights or original BigWigs.
# Outputs 65_gst_scale/grid/{track}/{chrom}.rds and tables/grid_inventory.tsv.
# From research/R on EC2 in mariner_env run
# Rscript 65_gst_scale/section_65gs01_bigwig_bins.R

suppressPackageStartupMessages({library(GenomicRanges);library(rtracklayer)})
source("65_gst_scale/signal_grid.R")
files <- read_gst("normalization_files.tsv")
shared_bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
dir.create(grid_dir,showWarnings=FALSE,recursive=TRUE)
dir.create(scale_tables,showWarnings=FALSE,recursive=TRUE)
stopifnot(nrow(files)==62L,!anyDuplicated(files$name),all(file.exists(files$path)))
print(data.frame(chr=chromosomes,bp,observed=valid_bins,reserved=bins))

# 1. The independent audit reads the signal at bin starts. Each
# original interval must start on the 50 bp grid. Intervals are
# 0-based half-open after subtracting one from a GRanges start.
decode_height <- function(bw,chr) {
  n <- unname(bp[chr])
  block <- rtracklayer::import(bw,which=GRanges(chr,IRanges(1L,n)))
  a <- start(block)-1L
  b <- end(block)
  bad <- which(a%%width_bp!=0L | b<=a | b>n | !is.finite(block$score))
  if (length(bad)) {print(block[head(bad)]);stop("Unexpected BigWig boundaries on ",chr)}
  per_interval <- (b-a+width_bp-1L)%/%width_bp
  i <- rep(a%/%width_bp,per_interval)+sequence(per_interval)
  if (anyDuplicated(i)) stop("Overlapping bins in ",chr)
  values <- numeric(bins[chr])
  values[i] <- rep(block$score,per_interval)
  values
}

# 2. Reuse 02b for autosomal rnorm tracks when available. Check
# the corresponding source digest first. Original RPKM, pooled
# tracks and chromosome X are read directly here.
store_track <- function(i) {
  name <- files$name[i]
  path <- files$path[i]
  sha <- digest::digest(file=path,algo="sha256")
  bw <- BigWigFile(path)
  stopifnot(all(seqlengths(bw)[chromosomes]==bp),file.size(path)==files$bytes[i])
  track <- sub("__rnorm$","",name)
  h5 <- file.path(shared_bins,paste0(track,".h5"))
  shared <- endsWith(name,"__rnorm") && file.exists(h5)
  if (shared) {
    record <- readRDS(file.path(shared_bins,paste0(track,".rds")))
    stopifnot(identical(sha,unname(record$source)),unname(tools::md5sum(h5))==unname(record$check))
  }
  folder <- file.path(grid_dir,name)
  dir.create(folder,showWarnings=FALSE)
  evidence <- list()
  for (chr in chromosomes) {
    use_shared <- shared && chr!="chrX"
    if (use_shared) {
      value <- as.numeric(read_h5(h5,chr))
      stopifnot(length(value)==valid_bins[chr])
      if (bins[chr]>length(value)) value <- c(value,0)
    } else value <- decode_height(bw,chr)
    stopifnot(length(value)==bins[chr])
    grid <- pack_grid(value)
    stopifnot(identical(value,grid$book[unpack_codes(grid)]))
    saveRDS(grid,file.path(folder,paste0(chr,".rds")))
    bytes <- writeBin(value,raw(),size=4L,endian="little")
    evidence[[chr]] <- data.frame(name,chrom=chr,bins=length(value),distinct=length(grid$book),
           source=if (use_shared) "02b" else "BigWig",zeros=sum(value==0),total=sum(value),
           source_sha256=sha,height_sha256=digest::digest(bytes,algo="sha256",serialize=FALSE))
    rm(bytes,grid,value)
  }
  table <- do.call(rbind,evidence)
  write_precise(table,file.path(folder,"summary.tsv"))
  cat(name,sum(table$bins),"bins and total",sum(table$total),"\n")
  table
}

# 3. Inspect one P12 control, then repeat by track. Separate files
# allow a reader to inspect one chromosome without loading the genome.
example <- store_track(1L)
print(example[,1:7])
remaining <- parallel::mclapply(2:nrow(files),store_track,mc.cores=workers,mc.preschedule=FALSE)
failed <- which(!vapply(remaining,is.data.frame,TRUE))
if(length(failed)) {
  print(files[1L+failed,])
  print(remaining[[failed[1]]])
  stop("Some track imports failed")
}
inventory <- do.call(rbind,c(list(example),remaining))
write_precise(inventory,file.path(scale_tables,"grid_inventory.tsv"))
cat("Saved all GST heights to",grid_dir,"and the inventory to",scale_tables,"\n")
