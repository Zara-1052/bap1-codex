# 24_normalization/section_24nh_background_reference.R
# What background shape does an irregular IgG track actually imply?
# Unit is a readable 50 bp bin, then 1 kb and 100 kb autosomal windows.
# Inputs are both original IgG files, 26r exact integrals and 24na masks.
# Outputs are tables/igg_regions.rds and tables/igg_integrals.tsv.
# Working directory is research/R
# Rscript 24_normalization/section_24nh_background_reference.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("24_normalization/bin_matrices.R")
root <- peak_result_dir("24_normalization","tables")
controls <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"new/igv",paste0("IgGnegCtrl",1:2,".bw"))
prior <- "26_igg/tables/identity/bins"
labels <- readRDS(bin_file(root,"adult"))
genome <- labels$kb[,.(chrom,start,rf)]
regions <- labels$kb100[,.(chrom,start,rf)]
key <- block_id(genome,100L)
changes <- list()

# 24nh.1  Recover the original single-height assignment ----
# The original methods function called its calculation base weighted.
# In fact it repeated the height once per ceiling(run length / 50) bins,
# starting in the bin containing the left base. Multiple assignments to
# one bin leave the final value. Neither the width nor a partial overlap
# was taken into account. Preserve this calculation for comparison.
last_height <- function(runs,n) {
  repeated <- ceiling((runs$end-runs$start)/50L)
  index <- rep(runs$start%/%50L,repeated)+sequence(repeated)
  y <- numeric(n)
  y[pmin(index,n)] <- rep(runs$value,repeated)
  y
}
for (k in seq_along(controls)) {
  track <- paste0("IgG",k)
  historical <- exact <- list()
  for (chr in mouse_autosomes) {
    mask <- readRDS(file.path(root,"masks",paste0("adult_",chr,".rds")))
    n <- length(mask$readable)
    runs <- read_bigwig(controls[k],chr)
    earlier <- last_height(runs,n)
    area <- readRDS(file.path(prior,paste0("IgGnegCtrl",k,"_",chr,".rds")))

    # 24nh.2  Integrate all covered bases at the actual boundaries ----
    # Chapter 26r supplied the exact number of height × bases in each
    # bin. Verify it by clipping each source interval to its overlaps.
    a <- runs$start%/%50L
    b <- (runs$end-1L)%/%50L
    index <- rep(seq_along(a),b-a+1L)
    bin <- a[index]+sequence(b-a+1L)-1L
    width <- pmin(runs$end[index],50L*(bin+1L))-pmax(runs$start[index],50L*bin)
    clip <- rowsum(runs$value[index]*width,bin,reorder=FALSE)
    check <- numeric(n)
    check[as.integer(rownames(clip))+1L] <- clip[,1L]
    stopifnot(all(check==area))
    use <- mask$readable
    changes[[paste(track,chr)]] <- data.table(track=track,chrom=chr,bins=n,
          readable=sum(use),unaligned_starts=sum(runs$start%%50L!=0L),
          different=sum(earlier[use]*50!=area[use]),
          historical_area=sum(earlier[use])*50,integrated_area=sum(area[use]))
    earlier[!use] <- area[!use] <- 0
    historical[[chr]] <- colSums(windows(earlier,20L))
    exact[[chr]] <- colSums(windows(area,20L))
  }
  original <- unlist(historical,use.names=FALSE)
  integrated <- unlist(exact,use.names=FALSE)
  stopifnot(length(original)==nrow(genome),length(integrated)==nrow(genome))
  genome[,(track):=original]
  genome[,(paste0(track,"_area")):=integrated]
  regions[,(track):=as.numeric(rowsum(original,key,reorder=FALSE))]
  regions[,(paste0(track,"_area")):=as.numeric(rowsum(integrated,key,reorder=FALSE))]
}
comparison <- rbindlist(changes)
print(comparison[,.(changed_bins=sum(different),original=sum(historical_area),corrected=sum(integrated_area)),
                 by=track])
saveRDS(list(kb=genome,kb100=regions),file.path(root,"igg_regions.rds"))
write_precise(comparison,file.path(root,"igg_integrals.tsv"))
cat("Saved IgG shape and differences in",root,"\n")

